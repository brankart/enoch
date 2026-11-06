using Enoch: AxisymmetricVortex, SolidBodyRotation, GaussianVortex, velocity, speed,
             rotation_period, analytic_position, angular_distance, lonlat_to_xyz,
             east_north_basis, dot3, add3, scale3, norm3, RegularLonLatCGrid,
             vortex_field, e1, e2

const R_TEST = Enoch.DEFAULT_EARTH_RADIUS_M

# Independent reference: integrate dλ/dt = u / (R cos φ), dφ/dt = v / R with
# classical RK4 in (λ, φ) [rad], using only `velocity`.
function integrate_lonlat(vortex, lon, lat, duration, nsteps)
    R = vortex.earth_radius_m
    rhs(λ, φ) = begin
        u, v = velocity(vortex, rad2deg(λ), rad2deg(φ))
        (u / (R * cos(φ)), v / R)
    end
    λ, φ = deg2rad(lon), deg2rad(lat)
    h = duration / nsteps
    for _ in 1:nsteps
        k1 = rhs(λ, φ)
        k2 = rhs(λ + h / 2 * k1[1], φ + h / 2 * k1[2])
        k3 = rhs(λ + h / 2 * k2[1], φ + h / 2 * k2[2])
        k4 = rhs(λ + h * k3[1], φ + h * k3[2])
        λ += h / 6 * (k1[1] + 2k2[1] + 2k3[1] + k4[1])
        φ += h / 6 * (k1[2] + 2k2[2] + 2k3[2] + k4[2])
    end
    return rad2deg(λ), rad2deg(φ)
end

# Great-circle distance [m] between two points given in degrees.
distance_m(a, b) = R_TEST * angular_distance(lonlat_to_xyz(a...), lonlat_to_xyz(b...))

@testset "axisymmetric vortex" begin
    gauss = AxisymmetricVortex(; center_lon_deg = 10.0, center_lat_deg = 45.0,
                                 profile = GaussianVortex(1.0, 2.0))
    solid = AxisymmetricVortex(; center_lon_deg = -30.0, center_lat_deg = -20.0,
                                 profile = SolidBodyRotation(86400.0))
    # Test points defined relative to (10°E, 45°N), shifted to each vortex centre.
    points = [(10.5, 45.3), (12.0, 44.0), (9.0, 47.5), (7.0, 43.0)]
    shifted(vortex) = [(λ - 10 + vortex.center_lon_deg, φ - 45 + vortex.center_lat_deg)
                       for (λ, φ) in points]

    @testset "speed, zero radial velocity" for vortex in (gauss, solid)
        c = vortex.center
        for (λ, φ) in shifted(vortex)
            u, v = velocity(vortex, λ, φ)
            @test hypot(u, v) ≈ speed(vortex, λ, φ) rtol = 1e-12
            # Unit tangent vector pointing away from the centre.
            p = lonlat_to_xyz(λ, φ)
            radial = add3(scale3(dot3(c, p), p), scale3(-1, c))
            radial = scale3(1 / norm3(radial), radial)
            e, n = east_north_basis(λ, φ)
            @test abs(u * dot3(e, radial) + v * dot3(n, radial)) < 1e-12 * hypot(u, v)
        end
    end

    @testset "profiles" begin
        # Gaussian: maximum speed Vmax at αm (point due north of the centre).
        @test speed(gauss, 10.0, 47.0) ≈ 1.0 rtol = 1e-12
        @test speed(gauss, 10.0, 46.9) < 1.0 && speed(gauss, 10.0, 47.1) < 1.0
        @test speed(gauss, 10.0, 45.0) == 0.0
        @test isfinite(rotation_period(gauss, 10.0, 45.0))
        # Solid body: the same period everywhere.
        for (λ, φ) in ((-29.0, -20.0), (-35.0, -15.0))
            @test rotation_period(solid, λ, φ) ≈ 86400.0
        end
    end

    @testset "sense of rotation" begin
        # North of the centre a counterclockwise vortex flows westward.
        @test velocity(gauss, 10.0, 46.0)[1] < 0
        cw = AxisymmetricVortex(; center_lon_deg = 10.0, center_lat_deg = 45.0,
                                  profile = GaussianVortex(1.0, 2.0), rotation = "clockwise")
        @test all(velocity(cw, 11.0, 46.0) .≈ .-velocity(gauss, 11.0, 46.0))
        @test_throws ArgumentError AxisymmetricVortex(; center_lon_deg = 0.0, center_lat_deg = 0.0,
                                                        profile = SolidBodyRotation(1.0),
                                                        rotation = "up")
    end

    @testset "analytic trajectory: closed circle after one period" for vortex in (gauss, solid)
        for p0 in shifted(vortex)
            T = rotation_period(vortex, p0...)
            @test distance_m(analytic_position(vortex, p0..., T), p0) < 1e-6
            @test distance_m(analytic_position(vortex, p0..., -T), p0) < 1e-6
            half = analytic_position(vortex, p0..., T / 2)
            @test distance_m(half, p0) > 1e3     # it did move
            # Angular distance to the centre is conserved.
            @test angular_distance(vortex, half...) ≈ angular_distance(vortex, p0...) rtol = 1e-12
        end
    end

    @testset "analytic trajectory agrees with integration of the velocity field" for vortex in (gauss, solid)
        for p0 in shifted(vortex)[1:2]
            T = rotation_period(vortex, p0...)
            for fraction in (0.25, 1.0)
                numeric = integrate_lonlat(vortex, p0..., fraction * T, 4000)
                exact = analytic_position(vortex, p0..., fraction * T)
                @test distance_m(numeric, exact) < 1e-3       # metres
            end
        end
    end

    @testset "discrete C-grid divergence converges to zero (2nd order)" begin
        function max_divergence(d)
            g = RegularLonLatCGrid(; lon_min_deg = 6.0, lon_max_deg = 14.0, lat_min_deg = 41.0,
                                     lat_max_deg = 49.0, dlon_deg = d, dlat_deg = d,
                                     nz = 1, depth_max_m = 1.0)
            u = vortex_field(gauss, g, :u)[:, :, 1]
            v = vortex_field(gauss, g, :v)[:, :, 1]
            e1t, e2t, e2u, e1v = e1(g, :t), e2(g, :t), e2(g, :u), e1(g, :v)
            # Interior cells not touching the land border.
            D = [(u[i, j] * e2u[i, j] - u[i-1, j] * e2u[i-1, j] +
                  v[i, j] * e1v[i, j] - v[i, j-1] * e1v[i, j-1]) / (e1t[i, j] * e2t[i, j])
                 for i in 3:g.nx-2, j in 3:g.ny-2]
            return maximum(abs, D)
        end
        D1, D2 = max_divergence(0.2), max_divergence(0.1)
        scale = 1.0 / (R_TEST * deg2rad(2.0))      # Vmax / (R αm) [s-1]
        @test D2 < 1e-3 * scale
        @test 3.5 < D1 / D2 < 4.5
    end
end
