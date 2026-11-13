using NCDatasets
using Enoch: RotatedFrame, rotated_lonlat_cgrid, write_nemo_mesh_mask, write_nemo_field, read_grid,
             read_vertical_scale_factors, NemoFluxVelocity, GriddedVelocity, ArrayRecords, ConstantRecords,
             ModelDiffusivity, RandomWalk, Particles, advect!, ensure_window!, grid_lonlat, noise_key,
             BoundaryConditions, SerialDevice, validate_parameters, run_advection, write_particle_file,
             column_block, ParameterError, ACTIVE
using Random
using Statistics: mean, var

# Device running the serial kernels and recording their arguments. A GPU
# kernel needs isbits arguments once the backend has converted their arrays
# (Adapt, through Enoch.map_arrays: ext/EnochKernelAbstractionsExt.jl); here
# the arrays are replaced by an isbits stand-in (no GPU in the tests).
struct RecordingDevice
    args :: Vector{Any}
end
Enoch.device_array(::RecordingDevice, a::AbstractArray) = copy(a)
Enoch.launch!(d::RecordingDevice, f, n, args...) =
    (push!(d.args, (f, args...)); Enoch.launch!(SerialDevice(), f, n, args...))
Enoch.synchronize(::RecordingDevice) = nothing
struct StandInDeviceArray{T, N} <: AbstractArray{T, N}
    dims :: NTuple{N, Int}
end
Base.size(a::StandInDeviceArray) = a.dims
as_device_arguments(x) = Enoch.map_arrays(a -> StandInDeviceArray{eltype(a), ndims(a)}(size(a)), x)

# Small NEMO-like grid (rotated, land border) with 30 levels of increasing
# thickness (1 m at the surface to ≈ 70 m; `uniform`: 33.3 m), bottom 1000 m;
# optional partial bottom cell in the centre column.
function kv_test_grid(dir; partial = false, uniform = false)
    g0 = rotated_lonlat_cgrid(RotatedFrame(0.0, 45.0, 30.0); lon_min_deg = -1.0, lon_max_deg = 1.0,
                              lat_min_deg = -1.0, lat_max_deg = 1.0, dlon_deg = 0.25, dlat_deg = 0.25,
                              nz = 30, depth_max_m = 1000.0, land_border = true)
    path = write_nemo_mesh_mask(joinpath(dir, "mesh_kv.nc"), g0)
    nz = g0.nz
    e3 = uniform ? ones(nz) : [1.0 * 1.16^(k - 1) for k in 1:nz]
    e3 .*= 1000 / sum(e3)
    zw = [0; cumsum(e3)[1:end-1]]
    NCDataset(path, "a") do ds
        for name in ("e3t_0", "e3u_0", "e3v_0")
            a = ds[name].var[:, :, :, 1]
            for k in 1:nz
                a[:, :, k] .= e3[k]
            end
            partial && (a[5, 5, nz] = 0.3 * e3[nz])
            ds[name].var[:, :, :, 1] = a
        end
        ds["e3t_1d"].var[:, 1] = e3
        ds["gdepw_1d"].var[:, 1] = zw
        ds["gdept_1d"].var[:, 1] = zw .+ e3 ./ 2
    end
    g = read_grid(path; grid_type = "curvilinear")
    e3t, e3u, e3v = read_vertical_scale_factors(path)
    return g, e3t, e3u, e3v, path
end

# Kv records (nx, ny, nz, nt) at W levels from a profile function K(z, record).
function kv_records(g, e3t, profile, nt)
    nx, ny, nz = g.nx, g.ny, g.nz
    K = zeros(nx, ny, nz, nt)
    for n in 1:nt, j in 1:ny, i in 1:nx
        z = 0.0
        for k in 1:nz
            K[i, j, k, n] = profile(z, n)
            z += e3t[i, j, k]
        end
    end
    return K
end

zero_velocity(g, e3t, e3u, e3v, times) =
    NemoFluxVelocity(g, (ConstantRecords(zeros(g.nx, g.ny, g.nz), times) for _ in 1:3)...; e3t, e3u, e3v)

# Particles uniform in depth in the centre column (5, 5) of a grid without
# flow, then only vertical diffusion: χ² of the counts per layer of the
# column (nbins equal-volume bins) after `nsteps`.
function well_mixed_chi2(g, e3t, e3u, e3v, Krec, times; n = 20000, nsteps = 96, dt = 1800.0, nbins = 20,
                         mixing_ratio = 1.0, start = nothing, seed = 7)
    d = ModelDiffusivity(g, ArrayRecords(Krec, times), e3t; mixing_ratio)
    vel = zero_velocity(g, e3t, e3u, e3v, times)
    H = g.column_bottom_m[5, 5]
    rng = Xoshiro(seed)
    lon, lat = grid_lonlat(g, 5.0, 5.0)
    dep = start === nothing ? H .* rand(rng, n) : fill(start, n)
    p = Particles(fill(lon, n), fill(lat, n), dep)
    rw = RandomWalk(d, noise_key(1, 1, "kv"))
    advect!(p, vel, g; timestep_s = dt, duration_s = nsteps * dt, diffusion = rw,
            boundaries = BoundaryConditions(; surface = "reflect", bottom = "reflect"))
    counts = zeros(Int, nbins)
    for z in p.depth
        counts[clamp(floor(Int, z / H * nbins) + 1, 1, nbins)] += 1
    end
    expected = n / nbins
    return sum((counts .- expected) .^ 2 ./ expected), counts, p
end

# χ² with 19 degrees of freedom: 99.9 % quantile 43.8.
const CHI2_19_999 = 43.8

@testset "vertical diffusivity from the model" begin
    mktempdir() do dir
        g, e3t, e3u, e3v, meshfile = kv_test_grid(dir)
        times = [0.0, 30 * 86400.0]

        @testset "constant Kv: variance 2 K t (jumps between cells)" begin
            # Uniform levels (33.3 m): jumps of one cell at the rate K / e3² each way, so
            # the variance of the cell displacement is 2 K t / e3².
            gu, e3tu, e3uu, e3vu, _ = kv_test_grid(mkpath(joinpath(dir, "u")); uniform = true)
            K0, T = 1e-2, 2 * 86400.0
            Krec = kv_records(gu, e3tu, (z, n) -> K0, 2)
            d = ModelDiffusivity(gu, ArrayRecords(Krec, times), e3tu)
            vel = zero_velocity(gu, e3tu, e3uu, e3vu, times)
            lon, lat = grid_lonlat(gu, 5.0, 5.0)
            n, e3 = 20000, 1000 / 30
            q = Particles(fill(lon, n), fill(lat, n), fill(15.5 * e3, n))          # middle of cell 16
            advect!(q, vel, gu; timestep_s = 1800.0, duration_s = T, diffusion = RandomWalk(d, noise_key(1, 1, "c")),
                    boundaries = BoundaryConditions(; surface = "reflect", bottom = "reflect"))
            dk = floor.(Int, q.depth ./ e3) .- 15
            @test abs(mean(dk)) < 3 * sqrt(2K0 * T / e3^2 / n)
            @test var(dk) ≈ 2K0 * T / e3^2 rtol = 0.05
            # One block per cell here: τ of two cells = 2e3 · e3/K = 2.2·10⁵ s > Δt.
            ensure_window!(d.kv, 0.0, 0.0); foreach(w -> ensure_window!(w, 0.0, 0.0), (d.zw, d.e3w, d.nwet))
            @test column_block(d, 5, 5, 30, 0.0, 1800.0, 16) == (16, 16)
        end

        profiles = [
            # mixed layer (0.05 m²/s over 20 m), thermocline to 1e-5 at 40 m, a spike of 1.5 at 8 m
            ("mixed layer + thermocline + spike",
             (z, n) -> (z < 20 ? 0.05 : z < 40 ? 0.05 * exp(log(2e-4) * (z - 20) / 20) : 1e-5) +
                       (abs(z - 8.0) < 1.5 ? 1.5 : 0.0)),
            # sharp alternation between levels
            ("alternating steps", (z, n) -> isodd(floor(Int, z / 7)) ? 1e-2 : 1e-4),
            # deep convection 0–600 m
            ("convection to 600 m", (z, n) -> z < 600 ? 10.0 : 1e-5),
            # moderate Kv everywhere (random walk with sub-steps, no mixed block below the surface)
            ("moderate Kv", (z, n) -> 2e-3 + 5e-3 * exp(-z / 100)),
            # mixed layer deepening between the two records (20 m → 300 m)
            ("deepening mixed layer", (z, n) -> z < (n == 1 ? 20.0 : 300.0) ? 0.5 : 1e-5),
        ]
        for (name, prof) in profiles
            @testset "well-mixed: $name" begin
                Krec = kv_records(g, e3t, prof, 2)
                chi2, counts, p = well_mixed_chi2(g, e3t, e3u, e3v, Krec, times)
                @test all(==(ACTIVE), p.status)
                @test chi2 < CHI2_19_999
                @info "well-mixed ($name): χ² = $(round(chi2; digits = 1)) (19 dof; 99.9 %: 43.8)"
            end
        end

        @testset "partial bottom cell" begin
            gp, e3tp, e3up, e3vp, _ = kv_test_grid(mkpath(joinpath(dir, "p")); partial = true)
            @test gp.column_bottom_m[5, 5] < g.column_bottom_m[5, 5]
            Krec = kv_records(gp, e3tp, (z, n) -> z > 900 ? 0.05 : 1e-3, 2)
            chi2, _, p = well_mixed_chi2(gp, e3tp, e3up, e3vp, Krec, times)
            @test chi2 < CHI2_19_999
            @test maximum(p.depth) <= gp.column_bottom_m[5, 5]
        end

        @testset "convective event: near-surface particles fill the mixed layer" begin
            Krec = kv_records(g, e3t, (z, n) -> z < 600 ? 10.0 : 1e-5, 2)
            zw = [0; cumsum(e3t[5, 5, :])]
            kb = searchsortedlast(zw, 600.0)                      # cell holding 600 m: mixed with the layer above
            Hml = zw[kb + 1]
            # Mixing time of the layer ≈ Hml²/10 = 4·10⁴ s: with c = 25 it is one block, filled in one step.
            _, _, p = well_mixed_chi2(g, e3t, e3u, e3v, Krec, times; nsteps = 1, start = 0.5, mixing_ratio = 25.0)
            @test all(p.depth .<= Hml)
            @test abs(mean(p.depth) - Hml / 2) < 0.01 * Hml && abs(var(p.depth) / (Hml^2 / 12) - 1) < 0.03
            # With c = 1 (blocks of 100–150 m), particles fill the layer within a few hours.
            _, _, p1 = well_mixed_chi2(g, e3t, e3u, e3v, Krec, times; nsteps = 1, start = 0.5)
            @test 100 < maximum(p1.depth) <= Hml
            _, _, p8 = well_mixed_chi2(g, e3t, e3u, e3v, Krec, times; nsteps = 8, start = 0.5)
            @test all(p8.depth .<= Hml) && abs(mean(p8.depth) - Hml / 2) < 0.02 * Hml
        end

        @testset "partition into blocks" begin
            Krec = kv_records(g, e3t, (z, n) -> z < 600 ? 10.0 : 1e-5, 2)
            d = ModelDiffusivity(g, ArrayRecords(Krec, times), e3t)
            foreach(w -> ensure_window!(w, 0.0, 0.0), Enoch.windows(d))
            zw = [0; cumsum(e3t[5, 5, :])]
            e3w = [e3t[5, 5, 1]; 0.5 .* (e3t[5, 5, 1:end-1] .+ e3t[5, 5, 2:end])]
            τ(a, b) = (zw[b + 1] - zw[a]) * sum(e3w[k] / Krec[5, 5, k, 1] for k in a+1:b; init = 0.0)
            # Greedy from the surface: each block is the longest run with τ ≤ c Δt.
            a = 1
            while a <= g.nz
                a2, b = column_block(d, 5, 5, g.nz, 0.0, 1800.0, a)
                @test a2 == a && τ(a, b) <= 1800 && (b == g.nz || τ(a, b + 1) > 1800)
                a = b + 1
            end
            @test column_block(d, 5, 5, g.nz, 0.0, 1800.0, 1)[2] > 10                     # thick top block
            @test column_block(d, 5, 5, g.nz, 0.0, 1800.0, g.nz) == (g.nz, g.nz)         # deep: single cells
        end

        @testset "reproducible: threads, serial device; forward only; files" begin
            Krec = kv_records(g, e3t, (z, n) -> z < 50 ? 0.1 : 1e-4, 2)
            d() = ModelDiffusivity(g, ArrayRecords(Krec, times), e3t; kh_m2_s = 5.0)
            vel = zero_velocity(g, e3t, e3u, e3v, times)
            rng = Xoshiro(5)
            m = 3000
            ll = [grid_lonlat(g, 2 + 6rand(rng), 2 + 6rand(rng)) for _ in 1:m]
            dep = 100 .* rand(rng, m)
            run(; kw...) = let q = Particles(first.(ll), last.(ll), dep)
                advect!(q, vel, g; timestep_s = 1800.0, duration_s = 86400.0,
                        diffusion = RandomWalk(d(), noise_key(3, 2, "K")), kw...)
                q
            end
            p, ps = run(), run(; device = SerialDevice())
            @test p.depth == ps.depth && p.x == ps.x
            # Kernel arguments convertible for a GPU (Jean Zay run of 2026-11-13:
            # the random walk with model Kv kept its CuArrays).
            rec = RecordingDevice(Any[])
            pr = run(; device = rec)
            @test pr.depth == p.depth && !isempty(rec.args)
            @test all(args -> all(a -> isbits(as_device_arguments(a)), args), rec.args)
            @test_throws ArgumentError run(; direction = "backward", start_time_s = 86400.0)
            @test_throws ArgumentError run(; mode = "2d")
            # The same from files with `enoch advect` (kv_source = "model").
            cd(dir) do
                z3 = zeros(g.nx, g.ny, g.nz, 2)
                for (name, point) in (("uo", :u), ("vo", :v), ("wo", :w))
                    write_nemo_field("kv_$name.nc", g, point, name, z3, times; units = "m/s", long_name = name,
                                     time_origin = "2000-01-01 00:00:00")
                end
                NCDataset("kv_wo.nc", "a") do ds
                    defVar(ds, "voavt", Krec, ("x", "y", "depthw", "time_counter"); attrib = ["units" => "m2/s"])
                end
                write_particle_file("particles_K.nc", (lon = first.(ll), lat = last.(ll), depth = dep,
                                                       release_time = zeros(m), source = zeros(Int, m));
                                    label = "K", time_origin = "2000-01-01 00:00:00")
                adv = Dict("input" => Dict("grid_file" => meshfile, "grid_type" => "curvilinear",
                                           "u_files" => "kv_uo.nc", "v_files" => "kv_vo.nc", "w_files" => "kv_wo.nc"),
                           "particles" => Dict("labels" => ["K"]),
                           "advection" => Dict("timestep_s" => 1800.0, "duration_s" => 86400.0,
                                               "interpolation" => "cgrid_flux"),
                           "diffusion" => Dict("kh_m2_s" => 5.0, "kv_source" => "model", "seed" => 3),
                           "ensemble" => Dict("members" => [2]),
                           "output" => Dict("output_interval_s" => 86400.0, "directory" => "out_kv"))
                run_advection(validate_parameters(adv, "advect"); verbose = false)
                NCDataset("out_kv/traj_K_m2.nc") do ds
                    @test ds["depth"].var[end, :] ≈ p.depth rtol = 1e-12
                end
                bad = deepcopy(adv); bad["diffusion"]["kv_m2_s"] = 1e-3
                @test_throws ParameterError validate_parameters(bad, "advect")
            end
        end
    end
end
