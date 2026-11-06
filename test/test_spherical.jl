using Enoch: lonlat_to_xyz, xyz_to_lonlat, east_north_basis, angular_distance,
             rotate_about_axis, dot3, cross3, norm3

@testset "spherical geometry" begin
    @testset "lon/lat round trip" begin
        for lon in (-179.5, -30.0, 0.0, 45.0, 179.0), lat in (-89.0, -10.0, 0.0, 60.0, 89.9)
            λ, φ = xyz_to_lonlat(lonlat_to_xyz(lon, lat))
            @test λ ≈ lon atol = 1e-12
            @test φ ≈ lat atol = 1e-12
        end
        λ, _ = xyz_to_lonlat(lonlat_to_xyz(-170.0, 0.0); lon_reference = 180.0)
        @test λ ≈ 190.0 atol = 1e-12
    end

    @testset "local basis is orthonormal and tangent" begin
        for lon in (-120.0, 0.0, 33.0), lat in (-70.0, 0.0, 45.0)
            p = lonlat_to_xyz(lon, lat)
            e, n = east_north_basis(lon, lat)
            @test norm3(e) ≈ 1 && norm3(n) ≈ 1
            @test abs(dot3(e, n)) < 1e-15 && abs(dot3(e, p)) < 1e-15 && abs(dot3(n, p)) < 1e-15
            # right-handed: east × north = outward normal
            @test all(isapprox.(cross3(e, n), p; atol = 1e-15))
        end
    end

    @testset "angular distance" begin
        @test angular_distance(lonlat_to_xyz(0, 0), lonlat_to_xyz(90, 0)) ≈ π / 2
        @test angular_distance(lonlat_to_xyz(10, 0), lonlat_to_xyz(10, 1e-7)) ≈ deg2rad(1e-7) rtol = 1e-9
        @test angular_distance(lonlat_to_xyz(0, 90), lonlat_to_xyz(0, -90)) ≈ π
    end

    @testset "rotation about an axis" begin
        r = rotate_about_axis((1.0, 0.0, 0.0), (0.0, 0.0, 1.0), π / 2)
        @test all(isapprox.(r, (0.0, 1.0, 0.0); atol = 1e-15))
        axis = lonlat_to_xyz(20, 50)
        p = lonlat_to_xyz(25, 48)
        q = rotate_about_axis(p, axis, 1.234)
        @test norm3(q) ≈ 1
        @test dot3(q, axis) ≈ dot3(p, axis)     # stays on the same small circle
        @test all(isapprox.(rotate_about_axis(q, axis, -1.234), p; atol = 1e-15))
    end
end
