using Enoch: RegularLonLatCGrid, ConstantRecords, ArrayRecords, GriddedVelocity, AnalyticVelocity,
             Particles, advect!, BoundaryConditions, AxisymmetricVortex, GaussianVortex,
             analytic_position, rotation_period, velocity, vortex_field, great_circle_distance,
             classify_position, ACTIVE, NOT_RELEASED, LOST_COAST, LOST_BOTTOM,
             LOST_OPEN_BOUNDARY, validate_parameters, run_vortex_check, depth_w

const R_ADV = Enoch.DEFAULT_EARTH_RADIUS_M

vortex_grid(d; land_border = true) =
    RegularLonLatCGrid(; lon_min_deg = -4.0, lon_max_deg = 4.0, lat_min_deg = 41.0,
                         lat_max_deg = 49.0, dlon_deg = d, dlat_deg = d, nz = 1,
                         depth_max_m = 100.0, land_border)

function gridded_vortex(vortex, g)
    src(v) = ConstantRecords(vortex_field(vortex, g, v), [0.0])
    return GriddedVelocity(g, src(:u), src(:v), src(:w))
end

# Final position error [m] of one particle advected during `duration`.
function vortex_error(vortex, vel, g, lon0, lat0, duration, nsteps; timestepper = "rk4",
                      direction = "forward")
    p = Particles([lon0], [lat0], [5.0])
    advect!(p, vel, g; timestep_s = duration / nsteps, duration_s = duration, timestepper, direction)
    sign = direction == "forward" ? 1 : -1
    exact = analytic_position(vortex, lon0, lat0, sign * duration)
    return great_circle_distance(R_ADV, p.lon[1], p.lat[1], exact...), p
end

@testset "advection" begin
    vortex = AxisymmetricVortex(; center_lon_deg = 0.0, center_lat_deg = 45.0,
                                  profile = GaussianVortex(1.0, 1.0))
    exact_vel = AnalyticVelocity((λ, φ, z, t) -> (velocity(vortex, λ, φ)..., 0.0))
    g = vortex_grid(0.1)
    lon0, lat0 = 0.0, 46.0
    T = rotation_period(vortex, lon0, lat0)

    @testset "time-stepping order (exact velocity)" begin
        for (stepper, n, order) in (("euler", 400, 1), ("rk2", 100, 2), ("rk4", 20, 4))
            e1, _ = vortex_error(vortex, exact_vel, g, lon0, lat0, T / 2, n; timestepper = stepper)
            e2, _ = vortex_error(vortex, exact_vel, g, lon0, lat0, T / 2, 2n; timestepper = stepper)
            @test 0.8 * 2^order < e1 / e2 < 1.25 * 2^order
        end
    end

    @testset "backward in time" begin
        e, p = vortex_error(vortex, exact_vel, g, lon0, lat0, T / 3, 200; direction = "backward")
        @test e < 0.01                               # metres, vs exact p(−T/3)
        # Forward then backward returns to the start.
        advect!(p, exact_vel, g; timestep_s = T / 600, duration_s = T / 3, start_time_s = -T / 3)
        @test great_circle_distance(R_ADV, p.lon[1], p.lat[1], lon0, lat0) < 0.01
    end

    @testset "interpolation error converges at 2nd order" begin
        errs = map((0.2, 0.1, 0.05)) do d
            gd = vortex_grid(d)
            first(vortex_error(vortex, gridded_vortex(vortex, gd), gd, lon0, lat0, T / 2, 400))
        end
        @test 3.0 < errs[1] / errs[2] < 5.0
        @test 3.0 < errs[2] / errs[3] < 5.0
    end

    # Grid for vertical and boundary tests: 3 levels of 100 m.
    bg(; land_border = true) =
        RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 2.0, lat_min_deg = -1.0,
                             lat_max_deg = 1.0, dlon_deg = 0.1, dlat_deg = 0.1, nz = 3,
                             depth_max_m = 300.0, land_border)
    fields(g, u, w) = GriddedVelocity(g, ConstantRecords(fill(u, g.nx, g.ny, g.nz), [0.0]),
                                      ConstantRecords(zeros(g.nx, g.ny, g.nz), [0.0]),
                                      ConstantRecords(w, [0.0]))

    @testset "vertical advection and surface" begin
        g3 = bg()
        H, a = g3.depth_bottom_m, 1e-6
        # w = a (H − z) upward, exactly linear: H − z(t) = (H − z0) exp(a t).
        w = [a * (H - z) for _ in 1:g3.nx, _ in 1:g3.ny, z in depth_w(g3)]
        vel = fields(g3, 0.0, w)
        p = Particles([1.0], [0.0], [250.0])
        advect!(p, vel, g3; timestep_s = 3600.0, duration_s = 3600.0 * 300)
        @test p.depth[1] ≈ H - 50 * exp(a * 3600 * 300) rtol = 1e-9
        @test p.lon[1] == 1.0 && p.lat[1] == 0.0

        for (surface, check) in (("clamp", d -> d == 0.0), ("reflect", d -> 0 <= d < a * H * 3600))
            q = Particles([1.0], [0.0], [250.0])
            advect!(q, vel, g3; timestep_s = 3600.0, duration_s = 3600.0 * 600,
                    boundaries = BoundaryConditions(; surface))
            @test check(q.depth[1]) && q.status[1] == ACTIVE
        end

        q = Particles([1.0], [0.0], [250.0])
        advect!(q, vel, g3; timestep_s = 3600.0, duration_s = 3600.0 * 300, mode = "2d")
        @test q.depth[1] == 250.0
    end

    @testset "coast reflection" begin
        # 10 × 8 cells of 1° (no land border), land column at i = 5 (λ = 4°: face at 3.5°).
        g = RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 9.0, lat_min_deg = 0.0,
                                 lat_max_deg = 7.0, dlon_deg = 1.0, dlat_deg = 1.0, nz = 1,
                                 depth_max_m = 10.0, land_border = false)
        g.tmask[5, :, 1] .= 0
        # Cell coordinates u = λ + 1: crossing the face u = 4.5 by 0.6 is mirrored to 3.9.
        @test all(Enoch.reflect_coast(g, 3.2, 2.0, 4.1, 2.0) .≈ (2.9, 2.0))
        @test Enoch.reflect_coast(g, 3.2, 2.0, 3.4, 2.5) == (3.4, 2.5)          # no land crossed
        @test all(Enoch.reflect_coast(g, 5.2, 2.0, 4.2, 2.0) .≈ (4.8, 2.0))     # from the east: face u = 5.5
        # Corner: land at cell (5, 5) only; the path crosses the face v = 4.5, then u = 4.5 into land.
        c = deepcopy(g); c.tmask[5, :, 1] .= 1; c.tmask[5, 5, 1] = 0
        x, y = Enoch.reflect_coast(c, 3.2, 3.2, 4.1, 4.3)
        @test x ≈ 2.9 && y ≈ 4.3 && c.tmask[floor(Int, x + 1.5), floor(Int, y + 1.5), 1] == 1
        # Random land masks and steps: never ends on land; unchanged when no land is crossed.
        rng = Enoch.Random.Xoshiro(2)
        m = deepcopy(g)
        for trial in 1:2000
            m.tmask[:, :, 1] .= rand(rng, 10, 8) .> 0.3
            x0, y0 = 1 + 7 * rand(rng), 1 + 5 * rand(rng)
            m.tmask[floor(Int, x0 + 1.5), floor(Int, y0 + 1.5), 1] = 1           # start in the ocean
            x1, y1 = x0 + 3 * (rand(rng) - 0.5), y0 + 3 * (rand(rng) - 0.5)
            xr, yr = Enoch.reflect_coast(m, x0, y0, x1, y1)
            i, j = floor(Int, xr + 1.5), floor(Int, yr + 1.5)
            @test !(1 <= i <= 10 && 1 <= j <= 8 && m.tmask[i, j, 1] == 0)
            Enoch.first_land_face(m, Enoch.state_to_cell(m, x0, y0)..., Enoch.state_to_cell(m, x1, y1)...)[1] == 0 &&
                @test (xr, yr) == (x1, y1)
        end
        # Advection against the coast: the particle stays in the water, active (default "reflect").
        u0, dt = 1.0, 3600.0
        g3 = bg(; land_border = true)
        p = Particles([1.0], [0.0], [50.0])
        advect!(p, fields(g3, u0, zeros(g3.nx, g3.ny, g3.nz)), g3; timestep_s = dt, duration_s = 100dt)
        @test p.status[1] == ACTIVE && p.lon[1] < 1.95 && p.depth[1] == 50.0
        @test BoundaryConditions().coast_reflect && !BoundaryConditions(; coast = "lost").coast_reflect
    end

    @testset "losses at coast, bottom and open boundary" begin
        u0, dt = 1.0, 3600.0
        crossing_time(λ_face, λ0) = deg2rad(λ_face - λ0) * R_ADV / u0     # at the equator
        lost = BoundaryConditions(; coast = "lost")
        for (land_border, status) in ((true, LOST_COAST), (false, LOST_OPEN_BOUNDARY))
            g3 = bg(; land_border)
            p = Particles([1.0], [0.0], [50.0])
            advect!(p, fields(g3, u0, zeros(g3.nx, g3.ny, g3.nz)), g3; timestep_s = dt,
                    duration_s = 56dt, boundaries = lost)
            @test p.status[1] == status
            # Entered the outermost T cell (face at 1.95°) during the last step.
            @test 0 < p.time_lost[1] - crossing_time(1.95, 1.0) <= dt
        end

        # Bathymetry step: columns i ≥ 15 (λ ≥ 1.35°) are land below 100 m.
        g3 = bg()
        g3.tmask[15:end, :, 2:end] .= 0
        p = Particles([1.0, 1.0], [0.0, 0.0], [150.0, 50.0])
        advect!(p, fields(g3, u0, zeros(g3.nx, g3.ny, g3.nz)), g3; timestep_s = dt, duration_s = 56dt,
                boundaries = lost)
        @test p.status == [LOST_BOTTOM, LOST_COAST]
        @test 0 < p.time_lost[1] - crossing_time(1.35, 1.0) <= dt

        # Direct classification.
        @test classify_position(g3, 0.5, 0.0, 300.0) == LOST_BOTTOM      # bottom face
        @test classify_position(g3, 0.5, 0.0, 299.0) == ACTIVE
        @test classify_position(g3, -0.06, 0.0, 10.0) == LOST_OPEN_BOUNDARY   # outside
        @test classify_position(g3, NaN, 0.0, 10.0) == LOST_OPEN_BOUNDARY
        @test classify_position(g3, 1e300, 0.0, 10.0) == LOST_OPEN_BOUNDARY
        @test classify_position(bg(; land_border = false), 0.02, 0.0, 10.0) == LOST_OPEN_BOUNDARY
    end

    @testset "release times" begin
        g3 = bg()
        vel = fields(g3, 1.0, zeros(g3.nx, g3.ny, g3.nz))
        dt = 600.0
        p = Particles([0.5, 0.5, 0.5, 0.02], [0.0, 0.0, 0.0, 0.0], [10.0, 10.0, 10.0, 10.0];
                      release_time = [0.0, 2dt, 100dt, dt])
        positions = Float64[]
        advect!(p, vel, g3; timestep_s = dt, duration_s = 10dt,
                callback = (q, t, n) -> push!(positions, q.lon[2]))
        @test length(positions) == 11                         # n = 0..10
        @test all(positions[1:3] .== 0.5) && positions[4] > 0.5
        # Uniform steady flow: displacement proportional to time since release.
        @test (p.lon[2] - 0.5) ≈ (p.lon[1] - 0.5) * 8 / 10 rtol = 1e-12
        @test p.status[3] == NOT_RELEASED                     # release after the end
        @test p.status[4] == LOST_COAST && p.time_lost[4] == dt   # released on land
        @test_throws ArgumentError advect!(Particles([0.5], [0.0], [10.0]; release_time = 100.0),
                                           vel, g3; timestep_s = dt, duration_s = 10dt)
        @test_throws ArgumentError advect!(Particles([0.5], [0.0], [10.0]; release_time = -dt),
                                           vel, g3; timestep_s = dt, duration_s = 10dt)
    end

    @testset "argument checks" begin
        g3 = bg()
        z = zeros(g3.nx, g3.ny, g3.nz, 2)
        tvel = GriddedVelocity(g3, ArrayRecords(z, [0.0, 1000.0]), ArrayRecords(z, [0.0, 1000.0]),
                               ArrayRecords(z, [0.0, 1000.0]))
        p() = Particles([0.5], [0.0], [10.0])
        @test_throws ArgumentError advect!(p(), tvel, g3; timestep_s = 100.0, duration_s = 2000.0)
        @test advect!(p(), tvel, g3; timestep_s = 100.0, duration_s = 1000.0).status[1] == ACTIVE
        @test_throws ArgumentError advect!(p(), tvel, g3; timestep_s = 300.0, duration_s = 1000.0)
        @test_throws ArgumentError advect!(p(), tvel, g3; timestep_s = 100.0, duration_s = 100.0,
                                           timestepper = "leapfrog")
        @test_throws ArgumentError advect!(p(), tvel, g3; timestep_s = 100.0, duration_s = 100.0,
                                           mode = "1d")
        @test_throws ArgumentError BoundaryConditions(; coast = "sticky")
    end

    @testset "vortex-check tool" begin
        raw = Dict("check" => Dict("velocity" => "analytic", "start_alpha_deg" => [1.0]),
                   "advection" => Dict("timestep_s" => 1800.0))
        r = run_vortex_check(validate_parameters(raw, "vortex_check"); io = devnull)
        @test r[1].status == "active" && r[1].position_error_m < 0.01 && r[1].max_radial_error_m < 1e-3
        raw["check"]["velocity"] = "gridded"
        r = run_vortex_check(validate_parameters(raw, "vortex_check"); io = devnull)
        @test r[1].position_error_m / r[1].path_length_m < 1e-3
    end
end
