using Enoch: RegularLonLatCGrid, ArrayRecords, ConstantRecords, GriddedVelocity,
             ensure_window!, velocity_at, point_lons, point_lats, depth_t, depth_w,
             linear_index, vertical_index, tcell_index, AxisymmetricVortex, GaussianVortex,
             vortex_field, velocity, interpolation_scheme
using Random

# Grid without land border so that stored values are not masked.
interp_grid(; d = 0.5, nz = 4) =
    RegularLonLatCGrid(; lon_min_deg = -3.0, lon_max_deg = 3.0, lat_min_deg = 40.0,
                         lat_max_deg = 44.0, dlon_deg = d, dlat_deg = d, nz,
                         depth_max_m = 200.0, land_border = false)

# Sample f(λ, φ, z) at the points of a component.
function sample(g, point, f)
    lons = point_lons(g, point === :w ? :t : point)
    lats = point_lats(g, point === :w ? :t : point)
    levels = point === :w ? depth_w(g) : depth_t(g)
    return [f(λ, φ, z) for λ in lons, φ in lats, z in levels]
end

@testset "interpolation" begin
    @testset "index helpers" begin
        @test linear_index(0.3, 5) == (1, 0.0)
        @test linear_index(2.25, 5) == (2, 0.25)
        @test linear_index(7.0, 5) == (4, 1.0)
        @test vertical_index([10.0, 20.0, 40.0], 30.0) == (2, 0.5)
        @test vertical_index([10.0, 20.0, 40.0], 5.0) == (1, 0.0)
        @test vertical_index([10.0], 99.0) == (1, 0.0)
        g = interp_grid()
        @test tcell_index(g, -3.0, 40.0, 0.0) == (1, 1, 1)
        @test tcell_index(g, -2.76, 40.24, 49.9) == (1, 1, 1)
        @test tcell_index(g, -2.74, 40.26, 50.0) == (2, 2, 2)
        @test tcell_index(g, -3.3, 40.0, 200.0) == (0, 1, 5)
        @test_throws ArgumentError interpolation_scheme("cubic")
    end

    g = interp_grid()
    fu(λ, φ, z) = 0.3 + 0.1λ - 0.05φ + 0.02λ * φ + 1e-3z    # bilinear in (λ, φ), linear in z
    fv(λ, φ, z) = -0.2 + 0.04λ + 0.07φ - 2e-3z
    H = g.depth_bottom_m
    fw(λ, φ, z) = 1e-4 * (1 + 0.1λ) * (H - z)                  # w = 0 at the bottom

    vel = GriddedVelocity(g, ConstantRecords(sample(g, :u, fu), [0.0]),
                          ConstantRecords(sample(g, :v, fv), [0.0]),
                          ConstantRecords(sample(g, :w, fw), [0.0]))
    ensure_window!(vel, 0.0, 0.0)

    @testset "exact for fields linear in each direction" begin
        rng = Xoshiro(1)
        for _ in 1:200
            # Inside the range covered by all component points.
            λ = -2.75 + 5.25 * rand(rng)
            φ = 40.25 + 3.25 * rand(rng)
            zu = depth_t(g)[1] + (depth_t(g)[end] - depth_t(g)[1]) * rand(rng)
            zw = H * rand(rng)                                   # includes last W level -> bottom
            u, v, _ = velocity_at(vel, λ, φ, zu, 0.0)
            _, _, w = velocity_at(vel, λ, φ, zw, 0.0)
            @test u ≈ fu(λ, φ, zu) atol = 1e-13
            @test v ≈ fv(λ, φ, zu) atol = 1e-13
            @test w ≈ fw(λ, φ, zw) atol = 1e-15
        end
        @test velocity_at(vel, 0.0, 42.0, H, 0.0)[3] == 0.0
        @test velocity_at(vel, 0.0, 42.0, H + 10, 0.0)[3] == 0.0
    end

    @testset "constant extrapolation outside the points" begin
        # Above the first T level and beyond the last U column.
        u_top = velocity_at(vel, 1.0, 42.0, depth_t(g)[1], 0.0)[1]
        @test velocity_at(vel, 1.0, 42.0, 0.0, 0.0)[1] == u_top
        u_edge = velocity_at(vel, 3.25, 42.0, 50.0, 0.0)[1]
        @test velocity_at(vel, 4.0, 42.0, 50.0, 0.0)[1] == u_edge
    end

    @testset "linear in time" begin
        times = [0.0, 100.0, 200.0, 300.0]
        nx, ny, nz = g.nx, g.ny, g.nz
        udata = zeros(nx, ny, nz, 4)
        for n in 1:4
            udata[:, :, :, n] .= 0.1 + 0.002 * times[n]
        end
        zero_src = ConstantRecords(zeros(nx, ny, nz), times)
        tvel = GriddedVelocity(g, ArrayRecords(udata, times), zero_src, zero_src)
        for t in (0.0, 37.0, 150.0, 299.0, 300.0)
            ensure_window!(tvel, t, t)
            @test velocity_at(tvel, 0.3, 41.7, 33.0, t)[1] ≈ 0.1 + 0.002t rtol = 1e-14
        end
    end

    @testset "2nd-order convergence on the Gaussian vortex" begin
        vortex = AxisymmetricVortex(; center_lon_deg = 0.0, center_lat_deg = 42.0,
                                      profile = GaussianVortex(1.0, 1.0))
        function max_error(d)
            gv = interp_grid(; d, nz = 1)
            z = zeros(gv.nx, gv.ny, 1)
            vv = GriddedVelocity(gv, ConstantRecords(vortex_field(vortex, gv, :u), [0.0]),
                                 ConstantRecords(vortex_field(vortex, gv, :v), [0.0]),
                                 ConstantRecords(z, [0.0]))
            ensure_window!(vv, 0.0, 0.0)
            rng = Xoshiro(2)
            err = 0.0
            for _ in 1:2000
                λ, φ = -2.0 + 4rand(rng), 40.5 + 3rand(rng)
                u, v, _ = velocity_at(vv, λ, φ, 0.0, 0.0)
                ue, ve = velocity(vortex, λ, φ)
                err = max(err, hypot(u - ue, v - ve))
            end
            return err
        end
        e1, e2, e3 = max_error(0.2), max_error(0.1), max_error(0.05)
        @test 3.5 < e1 / e2 < 4.5
        @test 3.5 < e2 / e3 < 4.5
        @test e3 < 2e-3      # m/s, for Vmax = 1 m/s and αm = 1° at Δ = 0.05°
    end
end
