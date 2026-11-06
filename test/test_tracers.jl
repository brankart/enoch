using NCDatasets
using Enoch: RegularLonLatCGrid, ConstantRecords, ArrayRecords, FieldWindow, ensure_window!,
             interpolate_tracer, interpolate_component, TracerSampler, sample!, Particles,
             point_lons, point_lats, depth_t, validate_parameters, run_seeding, run_advection,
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
                raw["tracers"]["files"] = String[]
                @test_throws Enoch.ParameterError validate_parameters(raw, "advect")
            end
        end
    end
end
