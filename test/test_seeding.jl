using Enoch: tangent_to_sphere, sphere_to_tangent, great_circle_distance, seed_particles,
             validate_parameters, run_seeding, read_particle_file
using Random
using Statistics: mean, std, cor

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

    gauss(; kw...) = validate_parameters(Dict("seeding" => Dict("method" => "gaussian"),
                                              "gaussian" => Dict{String, Any}(string(k) => v for (k, v) in kw)),
                                         "seed")

    @testset "gaussian statistics" begin
        σ, n = 0.5, 20000
        p = gauss(center_lon_deg = [10.0], center_lat_deg = [60.0], sigma_deg = σ,
                  particles_per_center = n)
        s = seed_particles("gaussian", p, Xoshiro(7))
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
        s = seed_particles("gaussian", p, Xoshiro(1))
        @test length(s.lon) == 12
        @test s.source == [1, 1, 1, 2, 2, 2, 1, 1, 1, 2, 2, 2]
        @test s.release_time == [fill(0.0, 6); fill(3600.0, 6)]
        @test s.lon[1:6] != s.lon[7:12]                           # new sample per release
        @test seed_particles("gaussian", p, Xoshiro(1)).lon == s.lon
        @test seed_particles("gaussian", p, Xoshiro(2)).lon != s.lon
        @test_throws ArgumentError seed_particles("gaussian",
            gauss(center_lon_deg = [0.0, 1.0], center_lat_deg = [40.0]), Xoshiro(1))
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
            raw = Dict("seeding" => Dict("method" => "gaussian", "label" => "site1", "rng_seed" => 3,
                                         "output_file" => joinpath(dir, "p_{label}.nc"),
                                         "time_origin" => "1990-01-01 00:00:00"),
                       "gaussian" => Dict("particles_per_center" => 5, "release_times_s" => [0.0, 7200.0]))
            params = validate_parameters(raw, "seed")
            path = redirect_stdout(() -> run_seeding(params), devnull)
            @test path == joinpath(dir, "p_site1.nc")
            f = read_particle_file(path)
            expected = seed_particles("gaussian", params, Xoshiro(3))
            @test f.id == 1:10 && f.lon == expected.lon && f.lat == expected.lat
            @test f.release_time == expected.release_time && f.source == expected.source
            @test f.label == "site1" && f.time_units == "seconds since 1990-01-01 00:00:00"
            @test_throws ArgumentError run_seeding(params; verbose = false)     # exists
        end
    end
end
