using Enoch: Particles, status_counts, NOT_RELEASED, ArrayRecords, ConstantRecords,
             FieldWindow, ensure_window!, time_weights, covers_time, required_slots,
             GriddedVelocity, RegularLonLatCGrid, depth_t, depth_w, layer_thicknesses

@testset "particles" begin
    p = Particles([1.0, 2.0], [40.0, 41.0], [0.0, 10.0]; release_time = [0.0, 3600.0])
    @test length(p) == 2 && p.id == [1, 2]
    @test all(p.status .== NOT_RELEASED) && all(isnan, p.time_lost)
    @test p.release_time == [0.0, 3600.0]
    @test status_counts(p)["not_released"] == 2
    @test_throws DimensionMismatch Particles([1.0], [1.0, 2.0], [0.0])
    @test_throws ArgumentError Particles([1.0], [1.0], [-1.0])
    @test_throws ArgumentError Particles([NaN], [1.0], [0.0])
end

@testset "grid vertical levels" begin
    g = RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 1.0, lat_min_deg = 0.0,
                             lat_max_deg = 1.0, dlon_deg = 0.5, dlat_deg = 0.5,
                             nz = 4, depth_max_m = 100.0)
    @test depth_t(g) == [12.5, 37.5, 62.5, 87.5] && depth_w(g) == [0.0, 25.0, 50.0, 75.0]
    @test g.depth_bottom_m == 100.0 && layer_thicknesses(g) == fill(25.0, 4)
end

@testset "field time window" begin
    nx, ny, nz = 2, 3, 1
    times = [0.0, 10.0, 20.0, 30.0, 40.0]
    data = zeros(nx, ny, nz, 5)
    for n in 1:5
        data[:, :, :, n] .= 100n
    end
    w = FieldWindow(ArrayRecords(data, times); nslots = 3)

    # Interpolation weights and slot contents follow the requested interval.
    ensure_window!(w, 0.0, 5.0)
    s0, s1, a = time_weights(w, 5.0)
    @test w.data[1, 1, 1, s0] == 100 && w.data[1, 1, 1, s1] == 200 && a ≈ 0.5
    ensure_window!(w, 8.0, 12.0)                  # spans 3 records
    s0, s1, a = time_weights(w, 12.0)
    @test w.data[1, 1, 1, s0] == 200 && w.data[1, 1, 1, s1] == 300 && a ≈ 0.2
    loads = w.loads
    ensure_window!(w, 12.0, 18.0)                 # already loaded
    @test w.loads == loads
    ensure_window!(w, 30.0, 40.0)                 # slide forward
    ensure_window!(w, 15.0, 5.0)                  # slide backward (reversed bounds)
    s0, s1, a = time_weights(w, 7.5)
    @test w.data[1, 1, 1, s0] == 100 && w.data[1, 1, 1, s1] == 200 && a ≈ 0.75
    @test_throws ArgumentError time_weights(w, 35.0)        # not loaded
    @test_throws ArgumentError ensure_window!(w, 35.0, 41.0)   # outside records
    @test_throws ArgumentError ensure_window!(w, 0.0, 25.0)    # 4 records > 3 slots
    @test covers_time(w, 40.0) && !covers_time(w, 40.1)

    # Steady field: one record, defined at all times.
    c = FieldWindow(ConstantRecords(ones(nx, ny, nz), [0.0]))
    ensure_window!(c, -1e9, 1e9)
    @test time_weights(c, 123.0) == (1, 1, 0.0) && covers_time(c, -5.0)

    @test required_slots(times, 10.0) == 3 && required_slots(times, 25.0) == 5
    @test required_slots([0.0], 1e6) == 1
    @test_throws ArgumentError ArrayRecords(data, [0.0, 10.0, 10.0, 30.0, 40.0])
    @test_throws DimensionMismatch ArrayRecords(data, [0.0, 1.0])
end

@testset "gridded velocity construction" begin
    g = RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 1.0, lat_min_deg = 0.0,
                             lat_max_deg = 1.0, dlon_deg = 0.5, dlat_deg = 0.5,
                             nz = 2, depth_max_m = 10.0)
    ok = ConstantRecords(zeros(3, 3, 2), [0.0])
    bad = ConstantRecords(zeros(3, 3, 1), [0.0])
    @test GriddedVelocity(g, ok, ok, ok) isa GriddedVelocity
    @test_throws DimensionMismatch GriddedVelocity(g, ok, bad, ok)
end
