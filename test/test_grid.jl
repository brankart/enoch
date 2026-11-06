using Enoch: RegularLonLatCGrid, point_lons, point_lats, glam, gphi, e1, e2,
             depth_t, depth_w, tmask, point_mask

@testset "regular lon-lat C-grid" begin
    R = 6.4e6
    g = RegularLonLatCGrid(; lon_min_deg = -2.0, lon_max_deg = 3.0, lat_min_deg = 40.0,
                             lat_max_deg = 44.0, dlon_deg = 0.5, dlat_deg = 0.25,
                             nz = 4, depth_max_m = 100.0, earth_radius_m = R)

    @testset "sizes and staggering" begin
        @test (g.nx, g.ny, g.nz) == (11, 17, 4)
        @test point_lons(g, :t)[[1, end]] == [-2.0, 3.0]
        @test point_lons(g, :u)[1] ≈ -1.75
        @test point_lats(g, :v)[1] ≈ 40.125
        @test point_lons(g, :f)[2] ≈ -1.25 && point_lats(g, :f)[2] ≈ 40.375
        @test size(glam(g, :u)) == (11, 17) && size(gphi(g, :v)) == (11, 17)
        @test all(glam(g, :t)[:, 5] .== point_lons(g, :t))
        @test all(gphi(g, :t)[3, :] .== point_lats(g, :t))
        @test depth_w(g) == [0.0, 25.0, 50.0, 75.0]
        @test depth_t(g) == [12.5, 37.5, 62.5, 87.5]
        @test_throws ArgumentError point_lons(g, :x)
    end

    @testset "scale factors" begin
        @test e1(g, :t)[1, 1] ≈ R * cosd(40.0) * deg2rad(0.5)
        @test e1(g, :v)[1, 1] ≈ R * cosd(40.125) * deg2rad(0.5)
        @test all(e2(g, :u) .≈ R * deg2rad(0.25))
        # Total T-cell area vs exact area of the lon-lat box bounded by the
        # outer cell faces: R² Δλ (sin φN − sin φS). Midpoint rule: O(Δφ²).
        area = sum(e1(g, :t) .* e2(g, :t))
        exact = R^2 * deg2rad(5.5) * (sind(44.125) - sind(39.875))
        @test area ≈ exact rtol = 1e-5
    end

    @testset "masks" begin
        t = tmask(g)
        @test all(t[1, :, :] .== 0) && all(t[end, :, :] .== 0)
        @test all(t[:, 1, :] .== 0) && all(t[:, end, :] .== 0)
        @test all(t[2:end-1, 2:end-1, :] .== 1)
        u, v, f = point_mask(g, :u), point_mask(g, :v), point_mask(g, :f)
        @test u[1, 5, 1] == 0 && u[2, 5, 1] == 1 && u[end-1, 5, 1] == 0 && u[end, 5, 1] == 0
        @test v[5, 1, 1] == 0 && v[5, 2, 1] == 1 && v[5, end-1, 1] == 0
        @test f[2, 2, 1] == 1 && f[1, 2, 1] == 0 && f[end-1, 2, 1] == 0
        open_g = RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 1.0, lat_min_deg = 0.0,
                                      lat_max_deg = 1.0, dlon_deg = 0.5, dlat_deg = 0.5,
                                      nz = 1, depth_max_m = 1.0, land_border = false)
        @test all(tmask(open_g) .== 1)
        @test all(point_mask(open_g, :u)[1:end-1, :, :] .== 1) && all(point_mask(open_g, :u)[end, :, :] .== 0)
    end

    @testset "invalid grids" begin
        kw = (lon_min_deg = 0.0, lon_max_deg = 1.0, lat_min_deg = 0.0, lat_max_deg = 1.0,
              dlon_deg = 0.1, dlat_deg = 0.1, nz = 1, depth_max_m = 1.0)
        @test_throws ArgumentError RegularLonLatCGrid(; kw..., dlon_deg = 0.3)   # not a multiple
        @test_throws ArgumentError RegularLonLatCGrid(; kw..., lat_min_deg = 89.5, lat_max_deg = 90.0)  # V points beyond the pole
        @test_throws ArgumentError RegularLonLatCGrid(; kw..., nz = 0)
        @test_throws ArgumentError RegularLonLatCGrid(; kw..., lon_max_deg = 400.0)
    end
end
