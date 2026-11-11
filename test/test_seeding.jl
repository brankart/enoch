using Enoch: tangent_to_sphere, sphere_to_tangent, great_circle_distance, seed_particles,
             validate_parameters, run_seeding, read_particle_file, RegularLonLatCGrid,
             write_nemo_mesh_mask, classify_position, ACTIVE, ParameterError
using Random
using Statistics: mean, std, var, cor

@testset "seeding" begin
    @testset "tangent-plane maps" begin
        for (λ0, φ0, ξ, η) in ((0.0, 0.0, 0.01, 0.0), (10.0, 60.0, -0.02, 0.03), (170.0, -45.0, 0.1, -0.05))
            λ, φ = tangent_to_sphere(λ0, φ0, ξ, η)
            @test great_circle_distance(1.0, λ0, φ0, λ, φ) ≈ hypot(ξ, η) rtol = 1e-12
            ξ2, η2 = sphere_to_tangent(λ0, φ0, λ, φ)
            @test ξ2 ≈ ξ atol = 1e-14
            @test η2 ≈ η atol = 1e-14
        end
        # Due east / due north directions.
        λ, φ = tangent_to_sphere(0.0, 0.0, deg2rad(1.0), 0.0)
        @test λ ≈ 1.0 && abs(φ) < 1e-12
        λ, φ = tangent_to_sphere(20.0, 50.0, 0.0, deg2rad(2.0))
        @test λ ≈ 20.0 && φ ≈ 52.0
        @test tangent_to_sphere(5.0, 5.0, 0.0, 0.0) == (5.0, 5.0)
    end

    # Ocean grid without land border (only the outermost row is excluded).
    ocean = RegularLonLatCGrid(; lon_min_deg = -10.0, lon_max_deg = 30.0, lat_min_deg = 30.0,
                                 lat_max_deg = 80.0, dlon_deg = 0.5, dlat_deg = 0.5, nz = 2,
                                 depth_max_m = 100.0, land_border = false)

    gauss(; kw...) = validate_parameters(Dict("seeding" => Dict("method" => "gaussian"),
                                              "gaussian" => Dict{String, Any}(string(k) => v for (k, v) in kw)),
                                         "seed")

    @testset "gaussian statistics" begin
        σ, n = 0.5, 20000
        p = gauss(center_lon_deg = [10.0], center_lat_deg = [60.0], sigma_deg = σ,
                  particles_per_center = n)
        s = seed_particles("gaussian", p, Xoshiro(7); grid = ocean)
        tangent = [sphere_to_tangent(10.0, 60.0, λ, φ) for (λ, φ) in zip(s.lon, s.lat)]
        ξ, η = rad2deg.(first.(tangent)), rad2deg.(last.(tangent))
        @test abs(mean(ξ)) < 4σ / sqrt(n) && abs(mean(η)) < 4σ / sqrt(n)
        @test std(ξ) ≈ σ rtol = 0.03
        @test std(η) ≈ σ rtol = 0.03
        @test abs(cor(ξ, η)) < 4 / sqrt(n)
        @test all(s.depth .== 10.0) && all(s.source .== 1) && all(s.release_time .== 0.0)
    end

    @testset "gaussian layout and reproducibility" begin
        p = gauss(center_lon_deg = [0.0, 5.0], center_lat_deg = [40.0, 41.0],
                  particles_per_center = 3, release_times_s = [0.0, 3600.0])
        s = seed_particles("gaussian", p, Xoshiro(1); grid = ocean)
        @test length(s.lon) == 12
        @test s.source == [1, 1, 1, 2, 2, 2, 1, 1, 1, 2, 2, 2]
        @test s.release_time == [fill(0.0, 6); fill(3600.0, 6)]
        @test s.lon[1:6] != s.lon[7:12]                           # new sample per release
        @test seed_particles("gaussian", p, Xoshiro(1); grid = ocean).lon == s.lon
        @test seed_particles("gaussian", p, Xoshiro(2); grid = ocean).lon != s.lon
        @test_throws ArgumentError seed_particles("gaussian",
            gauss(center_lon_deg = [0.0, 1.0], center_lat_deg = [40.0]), Xoshiro(1); grid = ocean)
        @test_throws ArgumentError seed_particles("gaussian", p, Xoshiro(1))     # no grid
    end

    @testset "gaussian uniform release over windows" begin
        n, step = 3000, 1800.0
        p = gauss(center_lon_deg = [0.0, 5.0], center_lat_deg = [40.0, 41.0], sigma_deg = 0.5,
                  particles_per_center = n, release = "uniform", release_step_s = step,
                  release_times_s = [3600.0, 3600.0 + 86400.0, 3600.0 + 3 * 86400.0])
        s = seed_particles("gaussian", p, Xoshiro(5); grid = ocean)
        r = s.release_time
        @test length(r) == 2 * 2n && issorted(r)
        # Discrete times on the release clock; each window has n per centre.
        @test all(t -> isinteger((t - 3600.0) / step), r)
        w1 = r .< 3600.0 + 86400.0
        @test all(3600.0 .<= r .< 3600.0 + 3 * 86400.0)
        @test count(w1 .& (s.source .== 1)) == n && count(w1 .& (s.source .== 2)) == n
        @test count(.!w1 .& (s.source .== 2)) == n
        # Uniform on the 48 (window 1) and 96 (window 2) release times: every
        # time used, mean and variance of the discrete uniform law.
        k1 = (r[w1] .- 3600.0) ./ step
        @test sort!(unique(k1)) == 0:47
        @test abs(mean(k1) - 23.5) < 4 * sqrt((48^2 - 1) / 12 / 2n)
        @test var(k1) ≈ (48^2 - 1) / 12 rtol = 0.05
        k2 = (r[.!w1] .- (3600.0 + 86400.0)) ./ step
        @test sort!(unique(k2)) == 0:95 && abs(mean(k2) - 47.5) < 4 * sqrt((96^2 - 1) / 12 / 2n)
        # Positions: still Gaussian around each centre.
        tangent = [sphere_to_tangent(5.0, 41.0, λ, φ) for (λ, φ) in zip(s.lon[s.source .== 2], s.lat[s.source .== 2])]
        @test std(rad2deg.(first.(tangent))) ≈ 0.5 rtol = 0.03
        # Reproducible; the instant mode is unchanged (same order, no sorting).
        @test seed_particles("gaussian", p, Xoshiro(5); grid = ocean) == s
        inst = gauss(center_lon_deg = [0.0, 5.0], center_lat_deg = [40.0, 41.0], sigma_deg = 0.5,
                     particles_per_center = 2, release_times_s = [7200.0, 3600.0])
        si = seed_particles("gaussian", inst, Xoshiro(5); grid = ocean)
        @test si.release_time == [fill(7200.0, 4); fill(3600.0, 4)] && si.source == [1, 1, 2, 2, 1, 1, 2, 2]
        # Errors: one boundary, decreasing boundaries, window not a multiple of the step.
        for times in ([0.0], [0.0, -3600.0], [0.0, 4000.0])
            bad = gauss(release = "uniform", release_step_s = step, release_times_s = times)
            @test_throws ArgumentError seed_particles("gaussian", bad, Xoshiro(1); grid = ocean)
        end
        @test_throws ParameterError gauss(release = "random")
    end

    @testset "uniform over a volume" begin
        unif(; kw...) = validate_parameters(Dict("seeding" => Dict("method" => "uniform"),
                                                 "uniform" => Dict{String, Any}(string(k) => v for (k, v) in kw)),
                                            "seed")
        R = ocean.earth_radius_m
        n, r = 40000, 200.0
        p = unif(center_lon_deg = [10.0], center_lat_deg = [60.0], radius_km = [r], depth_min_m = 20.0,
                 depth_max_m = 80.0, particles_per_center = n)
        s = seed_particles("uniform", p, Xoshiro(2); grid = ocean)
        d = [great_circle_distance(R, 10.0, 60.0, λ, φ) / 1e3 for (λ, φ) in zip(s.lon, s.lat)]
        @test maximum(d) <= r && length(d) == n
        # Uniform in area: fraction within r/2 = area ratio of the caps (≈ 1/4).
        a = 1e3 * r / R
        frac = (1 - cos(a / 2)) / (1 - cos(a))
        @test abs(count(<=(r / 2), d) / n - frac) < 4 * sqrt(frac * (1 - frac) / n)
        # Isotropic: mean east and north offsets ≈ 0.
        tangent = [sphere_to_tangent(10.0, 60.0, λ, φ) for (λ, φ) in zip(s.lon, s.lat)]
        @test abs(mean(first.(tangent))) < 4 * a / 2 / sqrt(n) && abs(mean(last.(tangent))) < 4 * a / 2 / sqrt(n)
        # Uniform in depth over [20, 80] m.
        @test all(20 .<= s.depth .<= 80) && abs(mean(s.depth) - 50) < 4 * 60 / sqrt(12n)
        @test var(s.depth) ≈ 60^2 / 12 rtol = 0.05
        @test all(s.source .== 1) && all(==(0.0), s.release_time)
        # Water volume: deeper columns get proportionally more particles. Second
        # level (50–100 m) is land in the eastern half: those columns hold half the water.
        shallow = deepcopy(ocean); shallow.tmask[41:end, :, 2] .= 0
        q = unif(center_lon_deg = [9.75], center_lat_deg = [60.0], radius_km = [150.0], depth_min_m = 0.0,
                 depth_max_m = 1e4, particles_per_center = n)
        t = seed_particles("uniform", q, Xoshiro(4); grid = shallow)
        east = [Enoch.tcell_index(shallow, λ, φ, 0.0)[1] >= 41 for (λ, φ) in zip(t.lon, t.lat)]
        @test all(t.depth[east] .< 50) && maximum(t.depth[.!east]) > 90
        # Equal areas east and west of 9.75° (edge of cell 41): ratio of particles = ratio of water volumes = 1/2.
        aeast = count(east) / count(.!east)
        @test abs(aeast - 0.5) < 0.03
        # Several centres and release windows; sorted by release time.
        w = unif(center_lon_deg = [0.0, 5.0], center_lat_deg = [40.0, 41.0], radius_km = [50.0, 20.0],
                 particles_per_center = 100, release = "uniform", release_step_s = 1800.0,
                 release_times_s = [0.0, 86400.0])
        u = seed_particles("uniform", w, Xoshiro(1); grid = ocean)
        @test length(u.lon) == 200 && issorted(u.release_time) && count(==(2), u.source) == 100
        @test maximum(great_circle_distance(R, 5.0, 41.0, λ, φ) for (λ, φ, c) in zip(u.lon, u.lat, u.source) if c == 2) <= 20e3
        @test seed_particles("uniform", w, Xoshiro(1); grid = ocean) == u
        # Errors.
        @test_throws ArgumentError seed_particles("uniform", unif(radius_km = [1.0, 2.0]), Xoshiro(1); grid = ocean)
        @test_throws ArgumentError seed_particles("uniform", unif(depth_min_m = 10.0, depth_max_m = 5.0), Xoshiro(1); grid = ocean)
        @test_throws ArgumentError seed_particles("uniform", unif(depth_reference = "free_surface"), Xoshiro(1); grid = ocean)
        @test_throws ArgumentError seed_particles("uniform", p, Xoshiro(1))                     # no grid
    end

    @testset "gaussian truncated by the mask" begin
        # Coast along the meridian 10.25°E: T cells with λ ≥ 10.5° are land.
        coast = RegularLonLatCGrid(; lon_min_deg = -10.0, lon_max_deg = 30.0, lat_min_deg = 30.0,
                                     lat_max_deg = 80.0, dlon_deg = 0.5, dlat_deg = 0.5, nz = 2,
                                     depth_max_m = 100.0, land_border = false)
        coast.tmask[42:end, :, :] .= 0
        σ, n = 0.5, 20000
        p = gauss(center_lon_deg = [10.25], center_lat_deg = [60.0], sigma_deg = σ,
                  particles_per_center = n)
        s = seed_particles("gaussian", p, Xoshiro(3); grid = coast)
        @test length(s.lon) == n
        @test all(classify_position(coast, λ, φ, 10.0) == ACTIVE for (λ, φ) in zip(s.lon, s.lat))
        tangent = [sphere_to_tangent(10.25, 60.0, λ, φ) for (λ, φ) in zip(s.lon, s.lat)]
        ξ, η = rad2deg.(first.(tangent)), rad2deg.(last.(tangent))
        # East component: half-normal on ξ < 0 (mean −σ√(2/π), second moment σ²);
        # north component unaffected.
        @test all(ξ .< 0)
        @test abs(mean(ξ) + σ * sqrt(2 / π)) < 4σ / sqrt(n)
        @test mean(ξ .^ 2) ≈ σ^2 rtol = 0.04
        @test std(η) ≈ σ rtol = 0.03

        land = gauss(center_lon_deg = [25.0], center_lat_deg = [60.0], sigma_deg = 0.1)
        @test_throws ArgumentError seed_particles("gaussian", land, Xoshiro(1); grid = coast)
        deep = gauss(depth_m = 100.0)
        @test_throws ArgumentError seed_particles("gaussian", deep, Xoshiro(1); grid = ocean)
    end

    @testset "points and csv" begin
        p = validate_parameters(Dict("seeding" => Dict("method" => "points"),
                                     "points" => Dict("lon_deg" => [1.0, 2.0], "lat_deg" => [3.0, 4.0],
                                                      "depth_m" => [0.0, 5.0], "release_time_s" => [0, 60])),
                                "seed")
        s = seed_particles("points", p, Xoshiro(1))
        @test s.lon == [1.0, 2.0] && s.depth == [0.0, 5.0] && s.release_time == [0.0, 60.0]
        p["points"]["lat_deg"] = [3.0]
        @test_throws ArgumentError seed_particles("points", p, Xoshiro(1))

        mktempdir() do dir
            path = joinpath(dir, "p.csv")
            write(path, "# my particles\nlon,lat,depth,release_time\n1.5, 40.0, 10, 0\n2.5 41 20 3600\n\n")
            q = validate_parameters(Dict("seeding" => Dict("method" => "csv"),
                                         "csv" => Dict("file" => path)), "seed")
            s = seed_particles("csv", q, Xoshiro(1))
            @test s.lon == [1.5, 2.5] && s.lat == [40.0, 41.0] && s.release_time == [0.0, 3600.0]
            write(path, "1, 2, 3\n")
            @test_throws ArgumentError seed_particles("csv", q, Xoshiro(1))
            write(path, "1, 2, 3, 4\n1, x, 3, 4\n")
            @test_throws ArgumentError seed_particles("csv", q, Xoshiro(1))
        end
    end

    @testset "particle file" begin
        mktempdir() do dir
            mesh = write_nemo_mesh_mask(joinpath(dir, "mesh.nc"), ocean)
            raw = Dict("seeding" => Dict("method" => "gaussian", "label" => "site1", "rng_seed" => 3,
                                         "grid_file" => mesh,
                                         "output_file" => joinpath(dir, "p_{label}.nc"),
                                         "time_origin" => "1990-01-01 00:00:00"),
                       "gaussian" => Dict("particles_per_center" => 5, "release_times_s" => [0.0, 7200.0]))
            params = validate_parameters(raw, "seed")
            path = redirect_stdout(() -> run_seeding(params), devnull)
            @test path == joinpath(dir, "p_site1.nc")
            f = read_particle_file(path)
            expected = seed_particles("gaussian", params, Xoshiro(3); grid = ocean)
            @test f.id == 1:10 && f.lon == expected.lon && f.lat == expected.lat
            @test f.release_time == expected.release_time && f.source == expected.source
            @test f.label == "site1" && f.time_units == "seconds since 1990-01-01 00:00:00"
            @test_throws ArgumentError run_seeding(params; verbose = false)     # exists
        end
    end
end
