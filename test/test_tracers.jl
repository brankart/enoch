using NCDatasets
using Enoch: RegularLonLatCGrid, ConstantRecords, ArrayRecords, FieldWindow, ensure_window!,
             interpolate_tracer, interpolate_component, TracerSampler, sample!, Particles,
             point_lons, point_lats, depth_t, depth_w, validate_parameters, run_seeding, run_advection,
             angular_distance, build_vortex, ACTIVE
using Random

@testset "tracers" begin
    g = RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 4.0, lat_min_deg = 40.0,
                             lat_max_deg = 44.0, dlon_deg = 0.5, dlat_deg = 0.5, nz = 3,
                             depth_max_m = 300.0, land_border = false)
    tsample(f) = [f(λ, φ, z) for λ in point_lons(g, :t), φ in point_lats(g, :t), z in depth_t(g)]

    @testset "masked interpolation" begin
        f(λ, φ, z) = 10 + 0.5λ - 0.2φ + 0.01λ * φ + 0.003z
        w = FieldWindow(ConstantRecords(tsample(f), [0.0]))
        ensure_window!(w, 0.0, 0.0)
        rng = Xoshiro(4)
        for _ in 1:200
            λ, φ, z = 4rand(rng), 40 + 4rand(rng), 50 + 200rand(rng)
            @test interpolate_tracer(w, g, λ, φ, z, 0.0) ≈ f(λ, φ, z) atol = 1e-12
        end

        # Constant tracer 15 with land (stored as 0) east of 2.25°E.
        coast = RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 4.0, lat_min_deg = 40.0,
                                     lat_max_deg = 44.0, dlon_deg = 0.5, dlat_deg = 0.5, nz = 3,
                                     depth_max_m = 300.0, land_border = false)
        coast.tmask[6:end, :, :] .= 0
        data = 15.0 .* coast.tmask
        wc = FieldWindow(ConstantRecords(Float64.(data), [0.0]))
        ensure_window!(wc, 0.0, 0.0)
        @test interpolate_tracer(wc, coast, 2.2, 42.1, 120.0, 0.0) == 15.0
        # The unmasked linear scheme would mix in the land zeros:
        @test interpolate_component(wc, coast, (0.0, 0.0), depth_t(coast), false, 2.2, 42.1, 120.0, 0.0) < 15.0
        @test isnan(interpolate_tracer(wc, coast, 3.2, 42.1, 120.0, 0.0))     # only land around

        # Linear in time.
        data4 = zeros(g.nx, g.ny, g.nz, 2)
        data4[:, :, :, 1] .= 1.0
        data4[:, :, :, 2] .= 3.0
        wt = FieldWindow(ArrayRecords(data4, [0.0, 100.0]))
        ensure_window!(wt, 25.0, 25.0)
        @test interpolate_tracer(wt, g, 1.0, 42.0, 100.0, 25.0) ≈ 1.5
    end

    @testset "sampler" begin
        s = TracerSampler(g, ["temp"], [ConstantRecords(fill(7.0, g.nx, g.ny, g.nz), [0.0])])
        p = Particles([1.0, 2.0], [42.0, 42.0], [10.0, 10.0])
        p.status[1] = ACTIVE                       # particle 2 not released
        p.x[1], p.y[1], p.zs[1] = 1.0, 42.0, 10.0   # state set at release (here by hand)
        v = sample!(s, p, 0.0)
        @test v[1][1] == 7.0 && isnan(v[1][2])
        @test_throws DimensionMismatch TracerSampler(g, ["temp"], [ConstantRecords(zeros(2, 2, 2), [0.0])])
        @test_throws ArgumentError TracerSampler(g, ["temp"], [ConstantRecords(fill(7.0, g.nx, g.ny, g.nz), [0.0])];
                                                 locations = [:u])
    end

    @testset "W levels; sampled at the physical depth" begin
        # Field linear in depth, stored on W levels (top faces) or on T levels.
        f(z) = 1e-5 + 2e-4z
        wdata = [f(z) for _ in 1:g.nx, _ in 1:g.ny, z in depth_w(g)]
        tdata = [f(z) for _ in 1:g.nx, _ in 1:g.ny, z in depth_t(g)]
        ww = FieldWindow(ConstantRecords(wdata, [0.0]))
        ensure_window!(ww, 0.0, 0.0)
        for z in range(depth_w(g)[1], depth_w(g)[end]; length = 17)
            @test interpolate_tracer(ww, g, 1.3, 41.7, z, 0.0, depth_w(g)) ≈ f(z) atol = 1e-14
        end
        # W data read as T data would be shifted by half a cell:
        @test !(interpolate_tracer(ww, g, 1.3, 41.7, 150.0, 0.0) ≈ f(150.0))

        s = TracerSampler(g, ["kv", "temp"], [ConstantRecords(wdata, [0.0]), ConstantRecords(tdata, [0.0])];
                          locations = [:w, :t])
        p = Particles([1.3, 2.1], [41.7, 42.2], [60.0, 140.0])
        p.status .= ACTIVE
        p.x .= p.lon
        p.y .= p.lat
        p.zs .= [0.7, 1.9]        # a vertical state that is not a depth (as κ with cgrid_flux on NEMO)
        v = sample!(s, p, 0.0)
        @test v[1] ≈ f.(p.depth) atol = 1e-14
        @test v[2] ≈ f.(p.depth) atol = 1e-14
    end

    @testset "tagging along vortex trajectories" begin
        mktempdir() do dir
            cd(dir) do
                vparams = write_test_vortex("m1")          # defined in test_advect_run.jl
                _, vortex = build_vortex(vparams)
                seed = Dict("seeding" => Dict("method" => "points", "label" => "T"),
                            "points" => Dict("lon_deg" => [0.5, 1.0, 0.0, -1.5],
                                             "lat_deg" => [45.0, 45.0, 46.0, 45.5],
                                             "depth_m" => [10.0, 10.0, 60.0, 90.0],
                                             "release_time_s" => [0.0, 0.0, 0.0, 0.0]))
                run_seeding(validate_parameters(seed, "seed"); verbose = false)
                raw = Dict("input" => Dict("grid_file" => "m1/vortex_mesh_mask.nc",
                                           "u_files" => "m{member}/vortex_grid_U_*.nc",
                                           "v_files" => "m{member}/vortex_grid_V_*.nc",
                                           "w_files" => "m{member}/vortex_grid_W_*.nc"),
                           "particles" => Dict("labels" => ["T"]),
                           "tracers" => Dict("names" => ["angdist"],
                                             "files" => ["m{member}/vortex_grid_T_*.nc"]),
                           "advection" => Dict("timestep_s" => 1800.0, "duration_s" => 172800.0),
                           "output" => Dict("output_interval_s" => 10800.0))
                run_advection(validate_parameters(raw, "advect"); verbose = false)
                NCDataset("output/traj_T_m1.nc") do ds
                    @test dimnames(ds["angdist"]) == ("obs", "trajectory")
                    @test ds["angdist"].attrib["units"] == "degree"
                    a = ds["angdist"].var[:, :]
                    @test all(isfinite, a)
                    # Initial value = angular distance of the seed position, and
                    # conserved along each trajectory, up to interpolation error.
                    for i in 1:4
                        exact = rad2deg(angular_distance(vortex, ds["lon"].var[1, i], ds["lat"].var[1, i]))
                        @test abs(a[1, i] - exact) < 2e-3
                        @test maximum(abs, a[:, i] .- a[1, i]) < 5e-3
                    end
                end
                # Staggered releases: several groups of particles (same output
                # phase, different observation index) are written at the same
                # step and sampled together; each particle must keep its own
                # values (angular distance of its own seed position, conserved).
                rel = [0.0, 1800.0, 10800.0, 12600.0, 21600.0, 32400.0, 43200.0, 54000.0]
                lons = [0.5, 1.0, 0.0, -1.5, 2.0, -0.5, 1.5, -1.0]
                lats = [45.0, 45.0, 46.0, 45.5, 44.5, 46.5, 45.8, 44.8]
                seed["seeding"]["label"] = "S"
                seed["points"] = Dict("lon_deg" => lons, "lat_deg" => lats, "depth_m" => fill(10.0, 8),
                                      "release_time_s" => rel)
                run_seeding(validate_parameters(seed, "seed"); verbose = false)
                raw_s = deepcopy(raw)
                raw_s["particles"]["labels"] = ["S"]
                raw_s["advection"]["tracking_duration_s"] = 86400.0
                run_advection(validate_parameters(raw_s, "advect"); verbose = false)
                NCDataset("output/traj_S_m1.nc") do ds
                    a = ds["angdist"].var[:, :]
                    for i in 1:8
                        exact = rad2deg(angular_distance(vortex, lons[i], lats[i]))
                        @test abs(a[1, i] - exact) < 2e-3
                        @test all(isfinite, a[:, i])
                        @test maximum(abs, a[:, i] .- a[1, i]) < 5e-3
                    end
                    @test length(unique(round.(a[1, :]; digits = 2))) >= 6   # distinct values: a mix-up would show
                end
                # [tracers] locations: length, values, and the vertical dimension of NEMO files.
                raw["tracers"]["locations"] = ["t", "w"]
                @test_throws Enoch.ParameterError validate_parameters(raw, "advect")
                raw["tracers"]["locations"] = ["u"]
                @test_throws Enoch.ParameterError validate_parameters(raw, "advect")
                delete!(raw["tracers"], "locations")
                NCDataset("kvw.nc", "c") do ds
                    defDim(ds, "x", 2); defDim(ds, "y", 2); defDim(ds, "depthw", 3); defDim(ds, "time_counter", 1)
                    defVar(ds, "voavt", zeros(2, 2, 3, 1), ("x", "y", "depthw", "time_counter"))
                end
                @test_throws ArgumentError Enoch.check_tracer_location("kvw.nc", "voavt", "t")
                @test Enoch.check_tracer_location("kvw.nc", "voavt", "w") === nothing
                raw["tracers"]["files"] = String[]
                @test_throws Enoch.ParameterError validate_parameters(raw, "advect")
            end
        end
    end
end
