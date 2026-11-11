using NCDatasets
using Enoch: CrocoGrid, CrocoVelocity, RotatedFrame, rotated_lonlat_cgrid, RegularLonLatCGrid,
             ConstantRecords, ArrayRecords, z_w, z_r, z_of_kappa, kappa_of_z, dz_dkappa_w,
             Particles, advect!, AxisymmetricVortex, GaussianVortex, vortex_field,
             analytic_position, rotation_period, great_circle_distance, classify_position,
             read_grid, validate_parameters, run_seeding, run_advection, read_particle_file,
             NetCDFRecords, BoundaryConditions, locate, ACTIVE, LOST_BOTTOM, LOST_COAST,
             FieldWindow, ensure_window!, cell_volumes, particle_cell, coast_distance, uniformity_stats,
             density_ratio, dispersion

h_max(g) = maximum(g.h)

# Independent restatement of the CROCO Vtransform = 2 formula for the tests.
z_croco(s, C, h, ζ, hc) = ζ + (ζ + h) * (hc * s + h * C) / (hc + h)

const N_TEST = 20
const S_W = collect(range(-1.0, 0.0; length = N_TEST + 1))
const S_R = 0.5 .* (S_W[1:end-1] .+ S_W[2:end])
stretch(s) = -(-s)^1.5                       # C(−1) = −1, C(0) = 0, monotonic
const CS_W, CS_R = stretch.(S_W), stretch.(S_R)

# CROCO grid on a rotated lon-lat grid (tilt 20°), bathymetry sloping along ξ.
function croco_test_grid(d; vtransform = 2)
    F = RotatedFrame(0.0, 45.0, 20.0)
    r = RegularLonLatCGrid(; lon_min_deg = -4.0, lon_max_deg = 4.0, lat_min_deg = -4.0,
                             lat_max_deg = 4.0, dlon_deg = d, dlat_deg = d, nz = 1, depth_max_m = 1.0)
    c = rotated_lonlat_cgrid(F; lon_min_deg = -4.0, lon_max_deg = 4.0, lat_min_deg = -4.0,
                             lat_max_deg = 4.0, dlon_deg = d, dlat_deg = d, nz = 1, depth_max_m = 1.0)
    h = [200.0 + 1000.0 * (i - 1) / (c.nx - 1) for i in 1:c.nx, j in 1:c.ny]
    g = CrocoGrid(; lon_rho = c.lon.t, lat_rho = c.lat.t, pm = 1 ./ c.e1.t, pn = 1 ./ c.e2.t,
                    mask_rho = c.tmask[:, :, 1], h, hc = 50.0, vtransform, s_w = S_W, cs_w = CS_W,
                    s_r = S_R, cs_r = CS_R)
    return g, c, (F, r)
end

zeros_src(g, nx, ny, nz, times) = ConstantRecords(zeros(nx, ny, nz), times)

@testset "CROCO grids" begin
    vortex = AxisymmetricVortex(; center_lon_deg = 0.0, center_lat_deg = 45.0,
                                  profile = GaussianVortex(1.0, 1.0))

    @testset "s-coordinate" begin
        g, = croco_test_grid(0.5)
        for (h, ζ) in ((200.0, 0.0), (1200.0, 0.7), (650.0, -0.3))
            @test z_w(g, 0, h, ζ) ≈ -h atol = 1e-9
            @test z_w(g, N_TEST, h, ζ) ≈ ζ atol = 1e-12
            for k in 0:N_TEST
                @test z_w(g, k, h, ζ) ≈ z_croco(S_W[k+1], CS_W[k+1], h, ζ, 50.0)
            end
            @test issorted([z_w(g, k, h, ζ) for k in 0:N_TEST])
            for κ in (-0.3, 0.0, 3.7, 10.0, 19.99, 20.0, 20.4)
                @test kappa_of_z(g, z_of_kappa(g, κ, h, ζ), h, ζ) ≈ κ atol = 1e-12
            end
            @test dz_dkappa_w(g, 5, h, ζ) ≈ z_r(g, 6, h, ζ) - z_r(g, 5, h, ζ)
        end
        g1, = croco_test_grid(0.5; vtransform = 1)
        @test z_w(g1, 0, 800.0, 0.2) ≈ -800.0 && z_w(g1, N_TEST, 800.0, 0.2) ≈ 0.2
        @test z_w(g1, 7, 800.0, 0.0) ≈ 50.0 * (S_W[8] - CS_W[8]) + 800.0 * CS_W[8]
    end

    function vortex_run(d; nsteps = 400)
        g, c, rot = croco_test_grid(d)
        times = [0.0]
        uf = vortex_field(vortex, c, :u, rot)[1:end-1, :, 1]        # CROCO u: nx − 1 points
        vf = vortex_field(vortex, c, :v, rot)[:, 1:end-1, 1]
        usrc = ConstantRecords(repeat(uf, 1, 1, N_TEST), times)
        vsrc = ConstantRecords(repeat(vf, 1, 1, N_TEST), times)
        vel = CrocoVelocity(g, usrc, vsrc, zeros_src(g, g.nx, g.ny, N_TEST + 1, times),
                            zeros_src(g, g.nx, g.ny, 1, times))
        lon0, lat0 = 0.0, 46.0
        T = rotation_period(vortex, lon0, lat0)
        p = Particles([lon0], [lat0], [100.0])
        advect!(p, vel, g; timestep_s = T / 2 / nsteps, duration_s = T / 2)
        ξ0, η0 = locate(g.horizontal, lon0, lat0)
        κ0 = kappa_of_z(g, -100.0, Enoch.bathymetry(g, ξ0, η0), 0.0)
        exact = analytic_position(vortex, lon0, lat0, T / 2)
        return great_circle_distance(g.earth_radius_m, p.lon[1], p.lat[1], exact...), p, κ0, g
    end

    @testset "horizontal advection: 2nd order, s-level conserved without omega" begin
        e1, = vortex_run(0.2)
        e2, = vortex_run(0.1)
        e3, p, κ0, g = vortex_run(0.05)
        @test 3.0 < e1 / e2 < 5.0 && 3.0 < e2 / e3 < 5.0
        @test p.status[1] == ACTIVE
        @test p.zs[1] ≈ κ0 atol = 1e-12                     # follows its s-surface
        # Depth changed with the bathymetry along the path, consistently with z(κ).
        h = Enoch.bathymetry(g, p.x[1], p.y[1])
        @test p.depth[1] ≈ -z_of_kappa(g, κ0, h, 0.0) rtol = 1e-12
        @test abs(p.depth[1] - 100.0) > 1.0
    end

    @testset "free surface moves the s-levels" begin
        g, = croco_test_grid(0.5)
        times = [0.0, 3600.0, 7200.0]
        ζ = zeros(g.nx, g.ny, 1, 3)
        ζ[:, :, :, 2] .= 0.5
        ζ[:, :, :, 3] .= 1.5
        z0src(nz) = zeros_src(g, g.nx, g.ny, nz, times)
        vel = CrocoVelocity(g, zeros_src(g, g.nx - 1, g.ny, N_TEST, times),
                            zeros_src(g, g.nx, g.ny - 1, N_TEST, times), z0src(N_TEST + 1),
                            ArrayRecords(ζ, times))
        ξ, η = 8.0, 9.0                                     # T point (8, 9): h exact there
        lon, lat = Enoch.grid_lonlat(g, ξ, η)
        h = g.h[8, 9]
        k = 12
        p = Particles([lon], [lat], [-z_croco(S_W[k+1], CS_W[k+1], h, 0.0, 50.0)])
        depths = Float64[]
        advect!(p, vel, g; timestep_s = 900.0, duration_s = 7200.0,
                callback = (q, t, n) -> push!(depths, q.depth[1]))
        @test p.zs[1] ≈ k atol = 1e-9
        ζt(t) = t <= 3600 ? 0.5 * t / 3600 : 0.5 + (t - 3600) / 3600
        for (n, d) in enumerate(depths)
            @test d ≈ -z_croco(S_W[k+1], CS_W[k+1], h, ζt((n - 1) * 900.0), 50.0) atol = 1e-6
        end
    end

    @testset "vertical motion from omega" begin
        g, = croco_test_grid(0.5)
        times = [0.0]
        c = 2e-5                                            # dκ/dt [s⁻¹]
        ω = zeros(g.nx, g.ny, N_TEST + 1)
        for j in 1:g.ny, i in 1:g.nx
            g.tmask[i, j, 1] == 1 || continue
            h = g.h[i, j]
            for k in 1:N_TEST-1                              # interior w levels; ω = 0 at ends
                ω[i, j, k+1] = c * (z_croco(S_R[k+1], CS_R[k+1], h, 0.0, 50.0) -
                                    z_croco(S_R[k], CS_R[k], h, 0.0, 50.0))
            end
        end
        vel = CrocoVelocity(g, zeros_src(g, g.nx - 1, g.ny, N_TEST, times),
                            zeros_src(g, g.nx, g.ny - 1, N_TEST, times), ConstantRecords(ω, times),
                            zeros_src(g, g.nx, g.ny, 1, times))
        lon, lat = Enoch.grid_lonlat(g, 10.0, 10.0)
        h = g.h[10, 10]
        p = Particles([lon], [lat], [-z_croco(S_W[6], CS_W[6], h, 0.0, 50.0)])   # κ = 5
        advect!(p, vel, g; timestep_s = 1800.0, duration_s = 1800.0 * 100)
        @test p.zs[1] ≈ 5 + c * 1800 * 100 atol = 1e-9            # κ = 8.6
        d0 = -z_croco(S_W[6], CS_W[6], h, 0.0, 50.0)
        q = Particles([lon], [lat], [d0])
        advect!(q, vel, g; timestep_s = 1800.0, duration_s = 1800.0 * 100, mode = "2d")
        @test q.depth[1] == d0                                    # 2d: constant depth
        @test q.zs[1] ≈ 5 atol = 1e-9
    end

    @testset "bottom and coast" begin
        g, = croco_test_grid(0.5)
        lon, lat = Enoch.grid_lonlat(g, 8.0, 9.0)
        h = g.h[8, 9]
        @test classify_position(g, lon, lat, h - 1) == ACTIVE
        @test classify_position(g, lon, lat, h + 1) == LOST_BOTTOM
        @test classify_position(g, Enoch.grid_lonlat(g, 1.2, 9.0)..., 10.0) == LOST_COAST
        bc = BoundaryConditions(; bottom = "reflect")
        @test Enoch.apply_bottom(bc, g, 8.0, 9.0, h + 3) ≈ h - 3
    end

    @testset "seed and advect with CROCO files" begin
        mktempdir() do dir
            cd(dir) do
                g, c, rot = croco_test_grid(0.1)
                nx, ny, N = g.nx, g.ny, N_TEST
                NCDataset("grid.nc", "c") do ds
                    defDim(ds, "xi_rho", nx); defDim(ds, "eta_rho", ny)
                    for (name, a) in (("lon_rho", c.lon.t), ("lat_rho", c.lat.t), ("pm", 1 ./ c.e1.t),
                                      ("pn", 1 ./ c.e2.t), ("mask_rho", Float64.(c.tmask[:, :, 1])), ("h", g.h))
                        defVar(ds, name, a, ("xi_rho", "eta_rho"))
                    end
                end
                times = [0.0, 86400.0, 172800.0]
                uf = repeat(vortex_field(vortex, c, :u, rot)[1:end-1, :, 1], 1, 1, N, 3)
                vf = repeat(vortex_field(vortex, c, :v, rot)[:, 1:end-1, 1], 1, 1, N, 3)
                temp = repeat(reshape(collect(1.0:N), 1, 1, N), nx, ny, 1, 3)   # = level index
                NCDataset("avg.nc", "c") do ds
                    for (d, n) in (("xi_rho", nx), ("xi_u", nx - 1), ("eta_rho", ny), ("eta_v", ny - 1),
                                   ("s_rho", N), ("s_w", N + 1), ("time", 3))
                        defDim(ds, d, n)
                    end
                    defVar(ds, "s_rho", S_R, ("s_rho",)); defVar(ds, "Cs_rho", CS_R, ("s_rho",))
                    defVar(ds, "s_w", S_W, ("s_w",)); defVar(ds, "Cs_w", CS_W, ("s_w",))
                    ds.attrib["Vtransform"] = 2
                    defVar(ds, "hc", 50.0, ())
                    defVar(ds, "time", times, ("time",); attrib = ["units" => "seconds since 2017-01-01 00:00:00"])
                    defVar(ds, "u", uf, ("xi_u", "eta_rho", "s_rho", "time"))
                    defVar(ds, "v", vf, ("xi_rho", "eta_v", "s_rho", "time"))
                    defVar(ds, "omega", zeros(nx, ny, N + 1, 3), ("xi_rho", "eta_rho", "s_w", "time"))
                    defVar(ds, "zeta", zeros(nx, ny, 3), ("xi_rho", "eta_rho", "time"))
                    defVar(ds, "temp", temp, ("xi_rho", "eta_rho", "s_rho", "time");
                           attrib = ["units" => "Celsius"])
                end
                h = read_grid("grid.nc"; grid_type = "croco", vertical_file = "avg.nc")
                @test h.h == g.h && h.vtransform == 2 && h.hc == 50.0 && h.cs_w ≈ CS_W
                seed = Dict("seeding" => Dict("method" => "gaussian", "label" => "C", "grid_file" => "grid.nc",
                                              "grid_type" => "croco", "vertical_file" => "avg.nc",
                                              "time_origin" => "2017-01-01 00:00:00"),
                            "gaussian" => Dict("center_lat_deg" => [45.6], "sigma_deg" => 0.2,
                                               "particles_per_center" => 100, "depth_m" => 50.0))
                run_seeding(validate_parameters(seed, "seed"); verbose = false)
                adv = Dict("input" => Dict("grid_file" => "grid.nc", "grid_type" => "croco",
                                           "u_files" => "avg.nc", "v_files" => "avg.nc", "w_files" => "avg.nc",
                                           "u_var" => "u", "v_var" => "v", "w_var" => "omega",
                                           "time_var" => "time"),
                           "particles" => Dict("labels" => ["C"]),
                           "tracers" => Dict("names" => ["temp"], "files" => ["avg.nc"]),
                           "advection" => Dict("timestep_s" => 1800.0, "duration_s" => 172800.0),
                           "output" => Dict("output_interval_s" => 21600.0))
                run_advection(validate_parameters(adv, "advect"); verbose = false)

                # Bit-identical to an in-memory run with the same grid and records.
                src(v) = NetCDFRecords(["avg.nc"], v; time_var = "time")
                vel = CrocoVelocity(h, src("u"), src("v"), src("omega"), src("zeta"))
                s = read_particle_file("particles_C.nc")
                p = Particles(s.lon, s.lat, s.depth; release_time = s.release_time)
                advect!(p, vel, h; timestep_s = 1800.0, duration_s = 172800.0)
                NCDataset("output/traj_C_m1.nc") do ds
                    active = p.status .== ACTIVE
                    @test any(active)
                    @test isequal(ds["lon"].var[end, :], ifelse.(active, p.lon, NaN))
                    @test isequal(ds["depth"].var[end, :], ifelse.(active, p.depth, NaN))
                    # temp = ρ level index: sampled value = κ + ½ (κ conserved, ω = 0).
                    tt = ds["temp"].var[:, :]
                    for i in findall(active)
                        @test tt[end, i] ≈ p.zs[i] + 0.5 atol = 1e-9
                        @test tt[1, i] ≈ tt[end, i] atol = 1e-9
                    end
                end
            end
        end
    end
    @testset "uniform seeding relative to the free surface; uniformity diagnostic" begin
        mktempdir() do dir
            cd(dir) do
                g, c, _ = croco_test_grid(0.5)
                nx, ny, N = g.nx, g.ny, N_TEST
                NCDataset("grid.nc", "c") do ds
                    defDim(ds, "xi_rho", nx); defDim(ds, "eta_rho", ny)
                    for (name, a) in (("lon_rho", c.lon.t), ("lat_rho", c.lat.t), ("pm", 1 ./ c.e1.t),
                                      ("pn", 1 ./ c.e2.t), ("mask_rho", Float64.(c.tmask[:, :, 1])), ("h", g.h))
                        defVar(ds, name, a, ("xi_rho", "eta_rho"))
                    end
                end
                # ζ > 0, varying in space and time (1.5 m to 3.5 m: top layers are 2.5–10 m thick).
                times = [0.0, 86400.0]
                zeta = cat((2.5 .+ s .* [sin(0.4i + 0.3j) for i in 1:nx, j in 1:ny] for s in (1.0, -1.0))...; dims = 3)
                NCDataset("avg.nc", "c") do ds
                    for (d, n) in (("xi_rho", nx), ("eta_rho", ny), ("s_rho", N), ("s_w", N + 1), ("time", 2))
                        defDim(ds, d, n)
                    end
                    defVar(ds, "s_rho", S_R, ("s_rho",)); defVar(ds, "Cs_rho", CS_R, ("s_rho",))
                    defVar(ds, "s_w", S_W, ("s_w",)); defVar(ds, "Cs_w", CS_W, ("s_w",))
                    ds.attrib["Vtransform"] = 2
                    defVar(ds, "hc", 50.0, ())
                    defVar(ds, "time", times, ("time",); attrib = ["units" => "seconds since 2017-01-01 00:00:00"])
                    defVar(ds, "zeta", zeta, ("xi_rho", "eta_rho", "time"))
                end
                h = read_grid("grid.nc"; grid_type = "croco", vertical_file = "avg.nc")
                trelease = 21600.0                                        # between the records: ζ interpolated
                seed(reference, n) = Dict(
                    "seeding" => Dict("method" => "uniform", "label" => reference, "grid_file" => "grid.nc",
                                      "grid_type" => "croco", "vertical_file" => "avg.nc", "rng_seed" => 3,
                                      "time_origin" => "2017-01-01 00:00:00"),
                    "uniform" => Dict("center_lon_deg" => [0.0], "center_lat_deg" => [45.0], "radius_km" => [1000.0],
                                      "particles_per_center" => n, "depth_reference" => reference,
                                      "release_times_s" => [trelease]))
                run_seeding(validate_parameters(seed("free_surface", 200_000), "seed"); verbose = false)
                s = read_particle_file("particles_free_surface.nc")
                @test length(s.lon) == 200_000 && all(==(trelease), s.release_time)
                # Uniformity per unit water volume, measured with the diagnostic functions.
                zw = FieldWindow(NetCDFRecords(["avg.nc"], "zeta"; time_var = "time"); nslots = 2)
                ensure_window!(zw, trelease, trelease)
                ζt = 0.75 .* zeta[:, :, 1] .+ 0.25 .* zeta[:, :, 2]
                V = cell_volumes(h, ζt)
                e1, e2 = h.horizontal.e1.t, h.horizontal.e2.t
                @test sum(V[5, 6, :]) ≈ e1[5, 6] * e2[5, 6] * (h.h[5, 6] + ζt[5, 6])      # column = h + ζ
                function counts(s)
                    n = zeros(Int, nx, ny, N)
                    for p in eachindex(s.lon)
                        i, j, k, κ = particle_cell(h, zw, s.lon[p], s.lat[p], s.depth[p], trelease)
                        i > 0 && (n[i, j, k] += 1)
                    end
                    return n
                end
                n = counts(s)
                @test sum(n) == 200_000 && all(d -> d < h_max(h), s.depth)
                interior = [2 <= i <= nx - 1 && 2 <= j <= ny - 1 for i in 1:nx, j in 1:ny]
                classes = [interior[i, j] ? (k == N ? 3 : k == 1 ? 1 : 2) : 0 for i in 1:nx, j in 1:ny, k in 1:N]
                rho0 = sum(n[interior, :]) / sum(V[interior, :])
                st = uniformity_stats(n, V, rho0, classes, 3)
                for c in 1:3
                    r, e = density_ratio(st[c])
                    @test abs(r - 1) < 4e + 1e-12                   # bottom, interior, top layers
                end
                all3 = Enoch.UniformityStats(sum(x.n for x in st), sum(x.expected for x in st),
                                             sum(x.sq for x in st), sum(x.lambda_disp for x in st), 0)
                @test 0.85 < dispersion(all3) < 1.15                # Poisson
                # Relative to mean sea level: the water above z = 0 gets no particle (top layer depleted).
                run_seeding(validate_parameters(seed("mean_sea_level", 200_000), "seed"); verbose = false)
                m = counts(read_particle_file("particles_mean_sea_level.nc"))
                rm0 = sum(m[interior, :]) / sum(V[interior, :])
                rtop, etop = density_ratio(uniformity_stats(m, V, rm0, classes, 3)[3])
                @test rtop < 1 - 5etop
                # Errors: free_surface without CROCO grid, or release outside the ζ records.
                bad = seed("free_surface", 10); bad["uniform"]["release_times_s"] = [3 * 86400.0]
                @test_throws ArgumentError run_seeding(validate_parameters(bad, "seed"); verbose = false)
            end
        end
    end

    @testset "uniformity helpers" begin
        mask = ones(Int, 6, 5); mask[1, :] .= 0; mask[4, 3] = 0
        d = coast_distance(mask)
        @test d[1, 2] == 0 && d[2, 2] == 1 && d[3, 3] == 1 && d[6, 1] == 2 && d[6, 5] == 2 && d[5, 3] == 1
        @test coast_distance(ones(Int, 3, 3)) == fill(typemax(Int), 3, 3)
        counts = reshape([10, 0, 20, 5], 2, 2, 1)
        vols = reshape([1.0, 1.0, 2.0, 0.0], 2, 2, 1)
        st = uniformity_stats(counts, vols, 10.0, reshape([1, 1, 2, 1], 2, 2, 1), 2)
        @test density_ratio(st[1])[1] == 10 / 20 && st[1].cells == 2      # zero volume skipped
        @test density_ratio(st[2]) == (1.0, sqrt(20) / 20) && dispersion(st[2]) == 0.0
        @test dispersion(st[1]) == (0 + 100) / 20
    end
    @testset "flux-preserving scheme cgrid_flux" begin
        g, = croco_test_grid(0.5)
        nx, ny, N = g.nx, g.ny, N_TEST
        Hz = Enoch.layer_thickness(g, zeros(nx, ny))
        pm, pn = 1 ./ g.horizontal.e1.t, 1 ./ g.horizontal.e2.t
        # Volume fluxes from a discrete streamfunction ψ at cell corners
        # (0 on the land border): exactly divergence-free, no flux through land.
        ψ(I, J) = (1 <= I <= nx - 1 && 1 <= J <= ny - 1) ?
                  sin(π * (I - 1) / (nx - 2)) * sin(π * (J - 1) / (ny - 2)) : 0.0
        layer(k) = 0.5 + k / N
        Uf(i, j, k) = 2e6 * layer(k) * (ψ(i, j) - ψ(i, j - 1))
        Vf(i, j, k) = -2e6 * layer(k) * (ψ(i, j) - ψ(i - 1, j))
        ocean = g.tmask[:, :, 1] .== 1
        u = [ocean[i, j] && ocean[i+1, j] ? Uf(i, j, k) * (pn[i, j] + pn[i+1, j]) / (Hz[i, j, k] + Hz[i+1, j, k]) : 0.0
             for i in 1:nx-1, j in 1:ny, k in 1:N]
        v = [ocean[i, j] && ocean[i, j+1] ? Vf(i, j, k) * (pm[i, j] + pm[i, j+1]) / (Hz[i, j, k] + Hz[i, j+1, k]) : 0.0
             for i in 1:nx, j in 1:ny-1, k in 1:N]
        times = [0.0, 864000.0]
        src(a) = ArrayRecords(cat(a, a; dims = 4), times)
        sources() = (src(u), src(v), ConstantRecords(zeros(nx, ny, N + 1), times), ConstantRecords(zeros(nx, ny, 1), times))
        flux = Enoch.croco_velocity(g, sources()...; interpolation = "cgrid_flux")
        lin = Enoch.croco_velocity(g, sources()...; interpolation = "linear")
        @test flux isa Enoch.CrocoFluxVelocity && lin isa CrocoVelocity
        ensure_window!(flux, 0.0, 1.0); ensure_window!(lin, 0.0, 1.0)
        # Records: fluxes as constructed, volumes Hz/(pm pn).
        @test flux.u.data[5, 6, 3, 1] ≈ Uf(5, 6, 3) && flux.v.data[7, 4, 2, 1] ≈ Vf(7, 4, 2)
        @test flux.volume.data[5, 6, 3, 1] ≈ Hz[5, 6, 3] / (pm[5, 6] * pn[5, 6])
        @test flux.u.data[1, 6, 3, 1] == 0 && all(==(0), flux.w.data[:, :, 1, 1])     # land face, bottom
        # Formula of the cell (a = 0.3, b = 0.6, c = 0.25 in cell (5, 6, 3)).
        ξ, η, κ = 4.5 + 0.3, 5.5 + 0.6, 2.25
        J = Hz[5, 6, 3] / (pm[5, 6] * pn[5, 6])
        dξ, dη, dκ = Enoch.velocity_at(flux, ξ, η, κ, 0.0)
        @test dξ ≈ (0.7 * Uf(4, 6, 3) + 0.3 * Uf(5, 6, 3)) / J
        @test dη ≈ (0.4 * Vf(5, 5, 3) + 0.6 * Vf(5, 6, 3)) / J && dκ == 0
        # Divergence-free in index space inside cells (finite differences), unlike "linear".
        div(vel, ξ, η, κ; h = 1e-4) =
            (Enoch.velocity_at(vel, ξ + h, η, κ, 0.0)[1] - Enoch.velocity_at(vel, ξ - h, η, κ, 0.0)[1] +
             Enoch.velocity_at(vel, ξ, η + h, κ, 0.0)[2] - Enoch.velocity_at(vel, ξ, η - h, κ, 0.0)[2]) / 2h
        scale(vel, ξ, η, κ) = abs(Enoch.velocity_at(vel, ξ, η, κ, 0.0)[1]) + abs(Enoch.velocity_at(vel, ξ, η, κ, 0.0)[2])
        rng = Enoch.Random.Xoshiro(1)
        dflux, dlin = Float64[], Float64[]
        for _ in 1:200
            i, j = rand(rng, 3:nx-2), rand(rng, 3:ny-2)
            ξ, η, κ = i - 0.5 + 0.1 + 0.8rand(rng), j - 0.5 + 0.1 + 0.8rand(rng), 0.5 + (N - 1) * rand(rng)
            push!(dflux, abs(div(flux, ξ, η, κ)) / scale(flux, ξ, η, κ))
            push!(dlin, abs(div(lin, ξ, η, κ)) / scale(lin, ξ, η, κ))
        end
        @test maximum(dflux) < 1e-6 && maximum(dlin) > 1e-3
        # No flux through land faces: velocity toward land vanishes at the face.
        @test Enoch.velocity_at(flux, 1.5, 6.0, 3.5, 0.0)[1] == 0
        # Uniform per unit volume stays uniform; no particle reaches land (coast lost).
        # Seeding: cell drawn with probability ∝ its volume J, position uniform
        # in the cell in index space (the invariant density of the scheme).
        rngp = Enoch.Random.Xoshiro(3)
        n = 40000
        Jc = [2 <= i <= nx - 1 && 2 <= j <= ny - 1 ? flux.volume.data[i, j, k, 1] : 0.0 for i in 1:nx, j in 1:ny, k in 1:N]
        cdf = cumsum(vec(Jc)) ./ sum(Jc)
        lon, lat, dep = zeros(n), zeros(n), zeros(n)
        for q in 1:n
            c = CartesianIndices(Jc)[searchsortedfirst(cdf, rand(rngp))]
            i, j, k = Tuple(c)
            ξ, η, κ = i - 0.5 + rand(rngp), j - 0.5 + rand(rngp), k - 1 + rand(rngp)
            lon[q], lat[q] = Enoch.grid_lonlat(g, ξ, η)
            dep[q] = -z_of_kappa(g, κ, Enoch.bathymetry(g, ξ, η), 0.0)
        end
        function dispersion_after(vel)
            p = Particles(lon, lat, dep)
            advect!(p, vel, g; timestep_s = 3600.0, duration_s = 5 * 86400.0,
                    boundaries = BoundaryConditions(; coast = "lost"))
            V = cell_volumes(g, zeros(nx, ny))
            cnt0, cnt = zeros(Int, nx, ny, N), zeros(Int, nx, ny, N)
            zw = FieldWindow(ConstantRecords(zeros(nx, ny, 1), times)); ensure_window!(zw, 0.0, 0.0)
            for q in 1:n
                i, j, k, _ = particle_cell(g, zw, lon[q], lat[q], dep[q], 0.0); i > 0 && (cnt0[i, j, k] += 1)
                i, j, k, _ = particle_cell(g, zw, p.lon[q], p.lat[q], p.depth[q], 0.0); i > 0 && (cnt[i, j, k] += 1)
            end
            interior = [2 <= i <= nx - 1 && 2 <= j <= ny - 1 ? 1 : 0 for i in 1:nx, j in 1:ny, k in 1:N]
            rho0 = sum(cnt0) / sum(V[interior .== 1])
            d0 = dispersion(uniformity_stats(cnt0, V, rho0, interior, 1; min_lambda = 1)[1])
            d1 = dispersion(uniformity_stats(cnt, V, rho0, interior, 1; min_lambda = 1)[1])
            return d0, d1, count(!=(ACTIVE), p.status)
        end
        d0, d1, lost = dispersion_after(Enoch.croco_velocity(g, sources()...; interpolation = "cgrid_flux"))
        @test lost == 0 && abs(d1 - d0) < 0.1
        # Errors: other grids.
        r = RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 2.0, lat_min_deg = 0.0, lat_max_deg = 2.0,
                                 dlon_deg = 0.5, dlat_deg = 0.5, nz = 1, depth_max_m = 10.0)
        @test_throws ArgumentError Enoch.GriddedVelocity(r, (ConstantRecords(zeros(5, 5, 1), [0.0]) for _ in 1:3)...;
                                                          interpolation = "cgrid_flux")
    end
end
