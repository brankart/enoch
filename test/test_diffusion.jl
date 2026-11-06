using Enoch: splitmix64, fnv1a64, noise_key, normal_pair, RandomWalk, Particles, advect!,
             AnalyticVelocity, RegularLonLatCGrid, BoundaryConditions, sphere_to_tangent,
             random_walk, ACTIVE, LOST_BOTTOM
using Statistics: mean, var, cor

@testset "diffusion" begin
    @testset "counter-based normal numbers" begin
        @test splitmix64(UInt64(0)) == splitmix64(UInt64(0)) && splitmix64(UInt64(1)) != splitmix64(UInt64(2))
        @test fnv1a64("") == 0xcbf29ce484222325         # FNV-1a offset basis
        @test fnv1a64("a") == 0xaf63dc4c8601ec8c         # published FNV-1a 64 test vector
        key = noise_key(1, 0, "A")
        @test key == noise_key(1, 0, "A") && key != noise_key(2, 0, "A") &&
              key != noise_key(1, 1, "A") && key != noise_key(1, 0, "B")
        n = 200_000
        z = [normal_pair(key, id, 7, 0)[1] for id in 1:n]
        z2 = [normal_pair(key, id, 7, 0)[2] for id in 1:n]
        zs = [normal_pair(key, id, 8, 0)[1] for id in 1:n]           # next step
        @test abs(mean(z)) < 4 / sqrt(n)
        @test var(z) ≈ 1 rtol = 0.01
        @test mean(z .^ 4) ≈ 3 rtol = 0.03                            # Gaussian kurtosis
        @test abs(cor(z, z2)) < 4 / sqrt(n) && abs(cor(z, zs)) < 4 / sqrt(n)
        @test abs(cor(z[1:end-1], z[2:end])) < 4 / sqrt(n)           # neighbouring ids
        @test count(abs.(z) .> 1.959964) / n ≈ 0.05 rtol = 0.05       # two-sided 5 % tail
    end

    # Large ocean grid without land border, deep enough for the tests.
    g = RegularLonLatCGrid(; lon_min_deg = -10.0, lon_max_deg = 10.0, lat_min_deg = 35.0,
                             lat_max_deg = 55.0, dlon_deg = 0.5, dlat_deg = 0.5, nz = 2,
                             depth_max_m = 4000.0, land_border = false)
    still = AnalyticVelocity((λ, φ, z, t) -> (0.0, 0.0, 0.0))
    R = g.earth_radius_m
    n = 20000

    @testset "horizontal variance 2 Kh T" begin
        kh, T = 100.0, 86400.0
        p = Particles(fill(0.0, n), fill(45.0, n), fill(10.0, n))
        advect!(p, still, g; timestep_s = 3600.0, duration_s = T,
                diffusion = RandomWalk(; kh_m2_s = kh, seed = 3))
        d = [sphere_to_tangent(0.0, 45.0, λ, φ) for (λ, φ) in zip(p.lon, p.lat)]
        east, north = R .* first.(d), R .* last.(d)
        σ2 = 2kh * T
        @test abs(mean(east)) < 4 * sqrt(σ2 / n) && abs(mean(north)) < 4 * sqrt(σ2 / n)
        @test var(east) ≈ σ2 rtol = 0.03
        @test var(north) ≈ σ2 rtol = 0.03
        @test abs(cor(east, north)) < 4 / sqrt(n)
        @test all(p.depth .== 10.0)                                # Kv = 0
    end

    @testset "vertical: reflecting surface" begin
        kv, T, z0 = 1e-3, 99000.0, 10.0
        p = Particles(fill(0.0, n), fill(45.0, n), fill(z0, n))
        advect!(p, still, g; timestep_s = 600.0, duration_s = T,
                boundaries = BoundaryConditions(; surface = "reflect"),
                diffusion = RandomWalk(; kv_m2_s = kv, seed = 4))
        # Reflected Gaussian walk: z = |z0 + N(0, 2 Kv T)| in law, E[z²] = z0² + 2 Kv T.
        @test all(p.depth .>= 0) && all(p.status .== ACTIVE)
        @test mean(p.depth .^ 2) ≈ z0^2 + 2kv * T rtol = 0.03
        # Clamping instead accumulates particles exactly at the surface.
        q = Particles(fill(0.0, n), fill(45.0, n), fill(z0, n))
        advect!(q, still, g; timestep_s = 600.0, duration_s = T,
                diffusion = RandomWalk(; kv_m2_s = kv, seed = 4))
        @test count(q.depth .== 0) > 0.01n && count(p.depth .== 0) == 0
    end

    @testset "particles touching the bottom are lost" begin
        p = Particles(fill(0.0, 1000), fill(45.0, 1000), fill(3990.0, 1000))
        advect!(p, still, g; timestep_s = 600.0, duration_s = 6000.0,
                diffusion = RandomWalk(; kv_m2_s = 0.01, seed = 5))
        @test count(p.status .== LOST_BOTTOM) > 100
    end

    @testset "reproducible whatever the particle order or subset" begin
        rw = RandomWalk(; kh_m2_s = 50.0, kv_m2_s = 1e-4, seed = 9, member = 2, label = "A")
        lon, lat, z = collect(range(-1, 1; length = 100)), fill(45.0, 100), fill(20.0, 100)
        p = Particles(lon, lat, z)
        advect!(p, still, g; timestep_s = 900.0, duration_s = 9000.0, diffusion = rw)
        sub = 61:80
        q = Particles(reverse(lon[sub]), lat[sub], z[sub]; id = reverse(collect(sub)))
        advect!(q, still, g; timestep_s = 900.0, duration_s = 9000.0, diffusion = rw)
        @test reverse(q.lon) == p.lon[sub] && reverse(q.depth) == p.depth[sub]
        # Members and labels: independent streams, or the same if requested.
        section = Dict("kh_m2_s" => 50.0, "kv_m2_s" => 0.0, "seed" => 9,
                       "same_noise_for_all_members" => false)
        @test random_walk(section, 1, "A").key != random_walk(section, 2, "A").key
        @test random_walk(section, 1, "A").key != random_walk(section, 1, "B").key
        section["same_noise_for_all_members"] = true
        @test random_walk(section, 1, "A").key == random_walk(section, 2, "A").key
        section["kh_m2_s"] = 0.0
        @test random_walk(section, 1, "A") === nothing
    end

    @testset "argument checks" begin
        p = Particles([0.0], [45.0], [10.0])
        @test_throws ArgumentError advect!(p, still, g; timestep_s = 60.0, duration_s = 60.0,
                                           mode = "2d", diffusion = RandomWalk(; kv_m2_s = 1e-4))
        @test_throws ArgumentError RandomWalk(; kh_m2_s = -1.0)
    end
end
