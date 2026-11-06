using NCDatasets
using Enoch: RotatedFrame, rotated_lonlat_cgrid, rotated_to_geographic, CurvilinearCGrid,
             RegularLonLatCGrid, grid_lonlat, locate, classify_position, classify_state,
             write_nemo_mesh_mask, read_grid, point_lons, point_lats, ConstantRecords,
             GriddedVelocity, AnalyticVelocity, Particles, advect!, AxisymmetricVortex,
             GaussianVortex, vortex_field, analytic_position, rotation_period,
             great_circle_distance, NetCDFRecords, load_record!, RandomWalk, BoundaryConditions,
             validate_parameters, generate_vortex, vortex_geometry, make_vortex, run_seeding,
             run_advection, read_particle_file, ACTIVE, LOST_COAST, LOST_BOTTOM,
             LOST_OPEN_BOUNDARY
using Random
using Statistics: mean, var

rotated(d; tilt = 30.0, land_border = true, nz = 1) =
    rotated_lonlat_cgrid(RotatedFrame(0.0, 45.0, tilt); lon_min_deg = -4.0, lon_max_deg = 4.0,
                         lat_min_deg = -4.0, lat_max_deg = 4.0, dlon_deg = d, dlat_deg = d, nz,
                         depth_max_m = 100.0, land_border)

@testset "curvilinear grids" begin
    @testset "rotated frame and grid geometry" begin
        F = RotatedFrame(0.0, 0.0, 0.0)                       # identity
        @test all(isapprox.(rotated_to_geographic(F, 12.0, -7.0), (12.0, -7.0); atol = 1e-12))
        F = RotatedFrame(20.0, 45.0, 30.0)
        @test all(isapprox.(rotated_to_geographic(F, 0.0, 0.0; lon_reference = 20.0), (20.0, 45.0); atol = 1e-12))
        g = rotated(0.2)
        @test g isa CurvilinearCGrid && (g.nx, g.ny) == (41, 41)
        # Grid lines are tilted: longitude varies along j, latitude along i.
        @test maximum(abs, diff(g.lon.t; dims = 2)) > 0.05 && maximum(abs, diff(g.lat.t; dims = 1)) > 0.05
        # Scale factors: e1t ≈ distance between neighbouring T points.
        R = g.earth_radius_m
        d = great_circle_distance(R, g.lon.t[10, 20], g.lat.t[10, 20], g.lon.t[11, 20], g.lat.t[11, 20])
        @test d ≈ 0.5 * (g.e1.t[10, 20] + g.e1.t[11, 20]) rtol = 1e-4
    end

    @testset "position mapping" begin
        g = rotated(0.2)
        rng = Xoshiro(3)
        for _ in 1:2000
            ξ, η = 1 + 40rand(rng), 1 + 40rand(rng)
            a, b = locate(g, grid_lonlat(g, ξ, η)...)
            @test abs(a - ξ) < 1e-9 && abs(b - η) < 1e-9
        end
        @test all(isapprox.(grid_lonlat(g, 7.0, 9.0), (g.lon.t[7, 9], g.lat.t[7, 9]); atol = 1e-12))
        # Outside: extrapolated indices, classified as open boundary.
        ξ, _ = locate(g, grid_lonlat(g, -3.0, 20.0)...)
        @test ξ ≈ -3.0 atol = 1e-6
        @test classify_position(g, grid_lonlat(g, -3.0, 20.0)..., 10.0) == LOST_OPEN_BOUNDARY
        @test classify_position(g, grid_lonlat(g, 1.2, 20.0)..., 10.0) == LOST_COAST   # land border
        @test classify_position(g, grid_lonlat(g, 20.0, 20.0)..., 10.0) == ACTIVE
        @test classify_position(g, grid_lonlat(g, 20.0, 20.0)..., 100.0) == LOST_BOTTOM
    end

    @testset "mesh_mask round trip and partial steps" begin
        mktempdir() do dir
            g = rotated(0.5; nz = 3)
            path = write_nemo_mesh_mask(joinpath(dir, "mesh.nc"), g)
            # Partial bottom cell in column (5, 6): last level 10 m thick instead of 33.3 m.
            NCDataset(path, "a") do ds
                ds["e3t_0"].var[5, 6, 3, 1] = 10.0
            end
            h = read_grid(path; grid_type = "curvilinear")
            @test h.lon.u ≈ g.lon.u && h.lat.f ≈ g.lat.f && h.e1.u ≈ g.e1.u && h.e2.v ≈ g.e2.v
            @test h.tmask == g.tmask && h.depth_w_m ≈ g.depth_w_m
            @test h.column_bottom_m[5, 6] ≈ 200 / 3 + 10 && h.column_bottom_m[6, 6] ≈ 100.0
            @test h.column_bottom_m[1, 6] == 0.0                     # land column
            x, y = 5.0, 6.0
            @test classify_state(h, x, y, 75.0) == ACTIVE
            @test classify_state(h, x, y, 78.0) == LOST_BOTTOM       # below the partial cell
            @test classify_state(h, 6.0, 6.0, 78.0) == ACTIVE
            bc = BoundaryConditions(; bottom = "reflect")
            @test Enoch.apply_bottom(bc, h, x, y, 80.0) ≈ 2 * (200 / 3 + 10) - 80
        end
    end

    @testset "non-finite values in files are read as 0" begin
        mktempdir() do dir
            path = joinpath(dir, "u.nc")
            NCDataset(path, "c") do ds
                defDim(ds, "x", 2); defDim(ds, "y", 2); defDim(ds, "z", 1); defDim(ds, "time_counter", 1)
                t = defVar(ds, "time_counter", Float64, ("time_counter",);
                           attrib = ["units" => "seconds since 2000-01-01"])
                t.var[:] = [0.0]
                defVar(ds, "u", Float32[1 NaN; 2 1f20][:, :, :, :], ("x", "y", "z", "time_counter");
                       fillvalue = 1f20)
            end
            dest = zeros(2, 2, 1)
            load_record!(dest, NetCDFRecords([path], "u"), 1)
            @test dest[:, :, 1] == [1.0 0.0; 2.0 0.0]
        end
    end

    vortex = AxisymmetricVortex(; center_lon_deg = 0.0, center_lat_deg = 45.0,
                                  profile = GaussianVortex(1.0, 1.0))
    function rotated_vortex_error(d; tilt = 30.0, nsteps = 400)
        F = RotatedFrame(0.0, 45.0, tilt)
        r = RegularLonLatCGrid(; lon_min_deg = -4.0, lon_max_deg = 4.0, lat_min_deg = -4.0,
                                 lat_max_deg = 4.0, dlon_deg = d, dlat_deg = d, nz = 1,
                                 depth_max_m = 100.0)
        g = rotated(d; tilt)
        src(v) = ConstantRecords(vortex_field(vortex, g, v, (F, r)), [0.0])
        vel = GriddedVelocity(g, src(:u), src(:v), src(:w))
        lon0, lat0 = 0.0, 46.0
        T = rotation_period(vortex, lon0, lat0)
        p = Particles([lon0], [lat0], [5.0])
        advect!(p, vel, g; timestep_s = T / 2 / nsteps, duration_s = T / 2)
        exact = analytic_position(vortex, lon0, lat0, T / 2)
        return great_circle_distance(g.earth_radius_m, p.lon[1], p.lat[1], exact...), p, g, vel
    end

    @testset "advection on a rotated grid: 2nd-order convergence" begin
        e1, = rotated_vortex_error(0.2)
        e2, = rotated_vortex_error(0.1)
        e3, p = rotated_vortex_error(0.05)
        @test 3.0 < e1 / e2 < 5.0 && 3.0 < e2 / e3 < 5.0
        @test p.status[1] == ACTIVE
        @test e2 < 1000                                     # metres, over a 1100 km path
        _, _, g, vel = rotated_vortex_error(0.2; nsteps = 10)
        @test_throws ArgumentError advect!(Particles([0.0], [46.0], [5.0]),
                                           AnalyticVelocity((a, b, c, t) -> (0.0, 0.0, 0.0)), g;
                                           timestep_s = 60.0, duration_s = 60.0)
    end

    @testset "diffusion on a curvilinear grid: variance 2 Kh T in metres" begin
        g = rotated(0.25; land_border = false)
        still = GriddedVelocity(g, ConstantRecords(zeros(g.nx, g.ny, 1), [0.0]),
                                ConstantRecords(zeros(g.nx, g.ny, 1), [0.0]),
                                ConstantRecords(zeros(g.nx, g.ny, 1), [0.0]))
        n, kh, T = 20000, 100.0, 86400.0
        p = Particles(fill(0.0, n), fill(45.0, n), fill(10.0, n))
        advect!(p, still, g; timestep_s = 3600.0, duration_s = T,
                diffusion = RandomWalk(; kh_m2_s = kh, seed = 8))
        r2 = [great_circle_distance(g.earth_radius_m, 0.0, 45.0, λ, φ)^2 for (λ, φ) in zip(p.lon, p.lat)]
        @test mean(r2) ≈ 4kh * T rtol = 0.03                 # two components of variance 2 Kh T
    end

    @testset "seed and advect with curvilinear files" begin
        mktempdir() do dir
            cd(dir) do
                raw = Dict("vortex" => Dict("radius_max_deg" => 1.0),
                           "grid" => Dict("type" => "rotated", "rotation_center_lat_deg" => 45.0,
                                          "rotation_tilt_deg" => 25.0, "lon_min_deg" => -3.0,
                                          "lon_max_deg" => 3.0, "lat_min_deg" => -3.0,
                                          "lat_max_deg" => 3.0, "nz" => 2, "depth_max_m" => 100.0),
                           "time" => Dict("nt" => 3, "dt_s" => 86400.0),
                           "output" => Dict("directory" => "rot", "records_per_file" => 2))
                vparams = validate_parameters(raw, "vortex")
                generate_vortex(vparams; verbose = false)
                seed = Dict("seeding" => Dict("method" => "gaussian", "label" => "R",
                                              "grid_file" => "rot/vortex_mesh_mask.nc",
                                              "grid_type" => "curvilinear"),
                            "gaussian" => Dict("center_lat_deg" => [45.7], "sigma_deg" => 0.3,
                                               "particles_per_center" => 200))
                run_seeding(validate_parameters(seed, "seed"); verbose = false)
                adv = Dict("input" => Dict("grid_file" => "rot/vortex_mesh_mask.nc",
                                           "grid_type" => "curvilinear",
                                           "u_files" => "rot/vortex_grid_U_*.nc",
                                           "v_files" => "rot/vortex_grid_V_*.nc",
                                           "w_files" => "rot/vortex_grid_W_*.nc"),
                           "particles" => Dict("labels" => ["R"]),
                           "tracers" => Dict("names" => ["angdist"], "files" => ["rot/vortex_grid_T_*.nc"]),
                           "advection" => Dict("timestep_s" => 1800.0, "duration_s" => 172800.0),
                           "output" => Dict("output_interval_s" => 21600.0))
                run_advection(validate_parameters(adv, "advect"); verbose = false)

                # Same as an in-memory run on the grid read from the file.
                g = read_grid("rot/vortex_mesh_mask.nc"; grid_type = "curvilinear")
                _, rotation = vortex_geometry(vparams)
                vortex2 = make_vortex(vparams, g)
                times = [0.0, 86400.0, 172800.0]
                src(v) = ConstantRecords(vortex_field(vortex2, g, v, rotation), times)
                s = read_particle_file("particles_R.nc")
                @test all(classify_position(g, λ, φ, 10.0) == ACTIVE for (λ, φ) in zip(s.lon, s.lat))
                p = Particles(s.lon, s.lat, s.depth; release_time = s.release_time)
                advect!(p, GriddedVelocity(g, src(:u), src(:v), src(:w)), g;
                        timestep_s = 1800.0, duration_s = 172800.0)
                NCDataset("output/traj_R_m1.nc") do ds
                    active = p.status .== ACTIVE
                    @test isequal(ds["lon"].var[end, :], ifelse.(active, p.lon, NaN))
                    @test isequal(ds["lat"].var[end, :], ifelse.(active, p.lat, NaN))
                    # Conserved tracer along trajectories.
                    a = ds["angdist"].var[:, :]
                    ok = findall(active)
                    @test maximum(maximum(abs, a[:, i] .- a[1, i]) for i in ok) < 0.01
                end
            end
        end
    end
end
