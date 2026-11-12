using NCDatasets
using Enoch: RotatedFrame, rotated_lonlat_cgrid, write_nemo_mesh_mask, write_nemo_field, read_grid,
             read_vertical_scale_factors, NemoFluxVelocity, GriddedVelocity, ArrayRecords, Particles,
             advect!, ensure_window!, velocity_at, nemo_depth, nemo_kappa, point_mask, grid_lonlat,
             BoundaryConditions, uniformity_stats, dispersion, validate_parameters, run_advection,
             SerialDevice, write_particle_file, ACTIVE
using Random

# NEMO-like test grid (rotated, 4 levels of 25 m, land border) with bathymetry
# steps, an island and partial bottom cells, written to and read from a
# mesh_mask file (e3t_0, e3u_0 = min of the neighbouring e3t_0, e3v_0).
function nemo_test_grid(dir)
    g0 = rotated_lonlat_cgrid(RotatedFrame(0.0, 45.0, 30.0); lon_min_deg = -3.0, lon_max_deg = 3.0,
                              lat_min_deg = -3.0, lat_max_deg = 3.0, dlon_deg = 0.25, dlat_deg = 0.25,
                              nz = 4, depth_max_m = 100.0, land_border = true)
    path = write_nemo_mesh_mask(joinpath(dir, "mesh.nc"), g0)
    nx, ny, nz = g0.nx, g0.ny, g0.nz
    NCDataset(path, "a") do ds
        tm = ds["tmask"].var[:, :, :, 1]
        e3t = ds["e3t_0"].var[:, :, :, 1]
        tm[8:12, 6:18, 3:4] .= 0                     # shelf: 2 wet levels
        tm[17, 13, :] .= 0                           # island
        tm[14:20, 4:9, 4] .= 0                       # 3 wet levels ...
        for i in 14:20, j in 4:9
            e3t[i, j, 3] = 0.4 * e3t[i, j, 3]        # ... the deepest one partial (10 m)
        end
        e3t[5, 20, 4] = 7.0                          # one partial cell at the bottom of a full column
        e3u, e3v = copy(e3t), copy(e3t)
        e3u[1:nx-1, :, :] .= min.(e3t[1:nx-1, :, :], e3t[2:nx, :, :])
        e3v[:, 1:ny-1, :] .= min.(e3t[:, 1:ny-1, :], e3t[:, 2:ny, :])
        ds["tmask"].var[:, :, :, 1] = tm
        ds["e3t_0"].var[:, :, :, 1] = e3t
        ds["e3u_0"].var[:, :, :, 1] = e3u
        ds["e3v_0"].var[:, :, :, 1] = e3v
    end
    return read_grid(path; grid_type = "curvilinear"), read_vertical_scale_factors(path)..., path
end

# Volume fluxes of an exactly divergence-free flow without flux through land,
# the sea floor or the surface: a horizontal streamfunction ψ at F points
# (per level) and an overturning streamfunction φ at (U face, W level).
function test_fluxes(g)
    nx, ny, nz = g.nx, g.ny, g.nz
    tm = g.tmask
    um, fm = point_mask(g, :u), point_mask(g, :f)
    ψ(i, j, k) = (1 <= i <= nx && 1 <= j <= ny && fm[i, j, k] == 1) ?
                 1.5e5 * (1 + 0.3k) * sin(0.37i + 0.2k) * cos(0.29j - 0.1k) : 0.0
    φ(i, j, k) = (2 <= k <= nz && 1 <= i <= nx && um[i, j, k-1] == 1 && um[i, j, k] == 1) ?
                 4e4 * sin(0.45i + 0.3j + k) : 0.0
    U = [ψ(i, j, k) - ψ(i, j - 1, k) + φ(i, j, k) - φ(i, j, k + 1) for i in 1:nx, j in 1:ny, k in 1:nz]
    V = [-(ψ(i, j, k) - ψ(i - 1, j, k)) for i in 1:nx, j in 1:ny, k in 1:nz]
    W = [-(φ(i, j, k) - φ(i - 1, j, k)) for i in 1:nx, j in 1:ny, k in 1:nz]
    return U .* um, V .* point_mask(g, :v), W .* tm
end

@testset "flux-preserving scheme on NEMO grids" begin
    mktempdir() do dir
        g, e3t, e3u, e3v, meshfile = nemo_test_grid(dir)
        nx, ny, nz = g.nx, g.ny, g.nz
        U, V, W = test_fluxes(g)
        # Discrete continuity of the test fluxes (W(k) top face, W(nz + 1) = 0).
        Wb(i, j, k) = k < nz ? W[i, j, k+1] : 0.0
        res = maximum(abs(U[i, j, k] - U[i-1, j, k] + V[i, j, k] - V[i, j-1, k] + W[i, j, k] - Wb(i, j, k))
                      for i in 2:nx, j in 2:ny, k in 1:nz)
        @test res < 1e-6 * maximum(abs, U)
        @test all(W[:, :, 1] .== 0)                                     # no surface flux
        # Velocities as written by NEMO (0 on land).
        um, vm = point_mask(g, :u), point_mask(g, :v)
        u = [um[i, j, k] == 1 ? U[i, j, k] / (g.e2.u[i, j] * e3u[i, j, k]) : 0.0 for i in 1:nx, j in 1:ny, k in 1:nz]
        v = [vm[i, j, k] == 1 ? V[i, j, k] / (g.e1.v[i, j] * e3v[i, j, k]) : 0.0 for i in 1:nx, j in 1:ny, k in 1:nz]
        w = [g.tmask[i, j, k] == 1 ? W[i, j, k] / (g.e1.t[i, j] * g.e2.t[i, j]) : 0.0 for i in 1:nx, j in 1:ny, k in 1:nz]
        times = [0.0, 10 * 86400.0]
        src(a) = ArrayRecords(cat(a, a; dims = 4), times)
        flux() = NemoFluxVelocity(g, src(u), src(v), src(w); e3t, e3u, e3v)
        vel = flux()
        ensure_window!(vel, 0.0, 1.0)

        @testset "records, volumes, formula" begin
            @test vel.u.data[10, 20, 2, 1] ≈ U[10, 20, 2] && vel.v.data[22, 15, 3, 1] ≈ V[22, 15, 3]
            @test vel.w.data[10, 20, 3, 1] ≈ W[10, 20, 3]
            @test vel.volume.data[16, 6, 3, 1] ≈ g.e1.t[16, 6] * g.e2.t[16, 6] * 10.0     # partial cell
            @test vel.volume.data[10, 10, 3, 1] == 0 && vel.nwet.data[10, 10, 1, 1] == 2   # shelf
            ξ, η, κ = 9.5 + 0.3, 19.5 + 0.6, 1.25                                          # cell (10, 20, 2)
            J = vel.volume.data[10, 20, 2, 1]
            dξ, dη, dκ = velocity_at(vel, ξ, η, κ, 0.0)
            @test dξ ≈ (0.7 * U[9, 20, 2] + 0.3 * U[10, 20, 2]) / J
            @test dη ≈ (0.4 * V[10, 19, 2] + 0.6 * V[10, 20, 2]) / J
            @test dκ ≈ -(0.75 * W[10, 20, 2] + 0.25 * W[10, 20, 3]) / J
            # Vertical velocity in m/s: depth rate = e3t dκ/dt = −w at the faces.
            @test e3t[10, 20, 2] * velocity_at(vel, 10.0, 20.0, 1.0, 0.0)[3] ≈ -w[10, 20, 2]
        end

        @testset "vertical coordinate with partial bottom cells" begin
            # Face depths: cumulated e3t_0; bottom face = column bottom of the grid.
            @test nemo_depth(vel, 16.0, 6.0, 2.0) ≈ 50.0 && nemo_depth(vel, 16.0, 6.0, 3.0) ≈ 60.0
            @test nemo_depth(vel, 16.0, 6.0, 3.0) ≈ g.column_bottom_m[16, 6]
            @test nemo_depth(vel, 5.0, 20.0, 4.0) ≈ g.column_bottom_m[5, 20] ≈ 82.0
            @test nemo_depth(vel, 16.0, 6.0, 2.5) ≈ 55.0                       # linear in the partial cell
            # Below the bottom and above the surface: extrapolated in the deepest / first cell.
            @test nemo_depth(vel, 16.0, 6.0, 3.5) ≈ 65.0 && nemo_depth(vel, 16.0, 6.0, -0.2) ≈ -5.0
            rng = Xoshiro(2)
            for _ in 1:2000
                ξ, η, κ = 1 + (nx - 1) * rand(rng), 1 + (ny - 1) * rand(rng), -0.5 + 5 * rand(rng)
                @test nemo_kappa(vel, ξ, η, nemo_depth(vel, ξ, η, κ)) ≈ κ atol = 1e-10
            end
        end

        @testset "divergence-free in index space, no flux through land" begin
            div(ξ, η, κ; h = 1e-5) =
                (velocity_at(vel, ξ + h, η, κ, 0.0)[1] - velocity_at(vel, ξ - h, η, κ, 0.0)[1] +
                 velocity_at(vel, ξ, η + h, κ, 0.0)[2] - velocity_at(vel, ξ, η - h, κ, 0.0)[2] +
                 velocity_at(vel, ξ, η, κ + h, 0.0)[3] - velocity_at(vel, ξ, η, κ - h, 0.0)[3]) / 2h
            sc(ξ, η, κ) = sum(abs, velocity_at(vel, ξ, η, κ, 0.0))
            rng = Xoshiro(1)
            worst = 0.0
            for _ in 1:2000
                i, j, k = rand(rng, 2:nx-1), rand(rng, 2:ny-1), rand(rng, 1:nz)
                g.tmask[i, j, k] == 1 || continue
                ξ, η, κ = i - 0.4 + 0.8rand(rng), j - 0.4 + 0.8rand(rng), k - 0.9 + 0.8rand(rng)
                s = sc(ξ, η, κ)
                s > 0 || continue                                              # cell without flow
                worst = max(worst, abs(div(ξ, η, κ)) / s)
            end
            @test worst < 1e-5
            # Land faces, sea floor (shelf, partial cell), surface.
            @test velocity_at(vel, 7.5, 10.0, 2.5, 0.0)[1] == 0                # shelf step: land east of (7, 10, 3)
            @test velocity_at(vel, 16.0, 6.0, 3.0, 0.0)[3] == 0                # bottom of the partial cell
            @test velocity_at(vel, 10.0, 10.0, 2.0, 0.0)[3] == 0               # bottom of the shelf
            @test velocity_at(vel, 20.0, 20.0, 0.0, 0.0)[3] == 0               # surface (no surface flux here)
        end

        # Uniform per unit volume (cell drawn ∝ J, uniform in the cell in index
        # space) stays uniform; no particle reaches land or the bottom.
        rngp = Xoshiro(3)
        n = 60000
        Jc = [2 <= i <= nx - 1 && 2 <= j <= ny - 1 ? vel.volume.data[i, j, k, 1] : 0.0 for i in 1:nx, j in 1:ny, k in 1:nz]
        cdf = cumsum(vec(Jc)) ./ sum(Jc)
        lon, lat, dep = zeros(n), zeros(n), zeros(n)
        for q in 1:n
            i, j, k = Tuple(CartesianIndices(Jc)[searchsortedfirst(cdf, rand(rngp))])
            ξ, η, κ = i - 0.5 + rand(rngp), j - 0.5 + rand(rngp), k - 1 + rand(rngp)
            lon[q], lat[q] = grid_lonlat(g, ξ, η)
            dep[q] = nemo_depth(vel, ξ, η, κ)
        end
        function counts(p)
            c = zeros(Int, nx, ny, nz)
            for q in eachindex(p.x)
                p.status[q] == ACTIVE || continue
                i, j = round(Int, p.x[q]), round(Int, p.y[q])
                c[i, j, clamp(floor(Int, p.zs[q]) + 1, 1, nz)] += 1
            end
            return c
        end
        interior = [Jc[i, j, k] > 0 ? 1 : 0 for i in 1:nx, j in 1:ny, k in 1:nz]
        rho0 = n / sum(Jc)
        disp(c) = dispersion(uniformity_stats(c, Jc, rho0, interior, 1; min_lambda = 1)[1])
        bc = BoundaryConditions(; coast = "lost", bottom = "lost")
        run(vel; kw...) = (p = Particles(lon, lat, dep);
                           advect!(p, vel, g; timestep_s = 1800.0, duration_s = 5 * 86400.0, boundaries = bc, kw...); p)

        @testset "uniformity and losses" begin
            p0 = Particles(lon, lat, dep)
            advect!(p0, flux(), g; timestep_s = 1800.0, duration_s = 0.0, boundaries = bc)
            p = run(flux())
            d0, d1 = disp(counts(p0)), disp(counts(p))
            @test count(!=(ACTIVE), p.status) == 0
            @test abs(d1 - d0) < 0.1
            # The particles moved (several cells), and vertically.
            @test maximum(abs.(p.x .- p0.x) .+ abs.(p.y .- p0.y)) > 2 && maximum(abs.(p.zs .- p0.zs)) > 0.5
            # Same velocities with the linear scheme: not uniform-preserving.
            pl = run(GriddedVelocity(g, src(u), src(v), src(w)))
            @info "NEMO test grid, 5 days: dispersion $(round(d0; digits = 3)) → $(round(d1; digits = 3)) (cgrid_flux), " *
                  "$(round(disp(counts(pl)); digits = 3)) (linear); lost: 0 (cgrid_flux), " *
                  "$(count(!=(ACTIVE), pl.status)) (linear)"
        end

        @testset "serial device, and the same run from files" begin
            p = run(flux())
            pd = run(flux(); device = SerialDevice())
            @test pd.x == p.x && pd.y == p.y && pd.zs == p.zs && pd.depth == p.depth
            cd(dir) do
                for (point, name, a) in ((:u, "uo", u), (:v, "vo", v), (:w, "wo", w))
                    write_nemo_field("grid_$name.nc", g, point, name, cat(a, a; dims = 4), times;
                                     units = "m/s", long_name = name, time_origin = "2000-01-01 00:00:00")
                end
                m = 1:50:n
                write_particle_file("particles_T.nc", (lon = lon[m], lat = lat[m], depth = dep[m],
                                                         release_time = zeros(length(m)), source = zeros(Int, length(m)));
                                    label = "T",
                                    time_origin = "2000-01-01 00:00:00")
                adv = Dict("input" => Dict("grid_file" => meshfile, "grid_type" => "curvilinear",
                                           "u_files" => "grid_uo.nc", "v_files" => "grid_vo.nc",
                                           "w_files" => "grid_wo.nc"),
                           "particles" => Dict("labels" => ["T"]),
                           "advection" => Dict("timestep_s" => 1800.0, "duration_s" => 5 * 86400.0,
                                               "interpolation" => "cgrid_flux"),
                           "boundaries" => Dict("coast" => "lost"),
                           "output" => Dict("output_interval_s" => 86400.0))
                run_advection(validate_parameters(adv, "advect"); verbose = false)
                NCDataset("output/traj_T_m1.nc") do ds
                    @test ds["lon"].var[end, :] ≈ p.lon[m] rtol = 1e-12
                    @test ds["depth"].var[end, :] ≈ p.depth[m] rtol = 1e-10
                end
            end
        end
    end
end
