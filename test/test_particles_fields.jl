using Enoch: Particles, status_counts, NOT_RELEASED, ArrayRecords, ConstantRecords,
             FieldWindow, ensure_window!, time_weights, covers_time, required_slots,
             GriddedVelocity, RegularLonLatCGrid, depth_t, depth_w, layer_thicknesses,
             prefetch!, finish_prefetch!, AbstractRecordSource, load_seconds, wait_seconds
import Enoch: record_times, record_size, load_record!

# Source whose record 3 cannot be read (error in a background load).
struct FailingRecords <: AbstractRecordSource
    inner :: ArrayRecords{Float64}
end
record_times(s::FailingRecords) = record_times(s.inner)
record_size(s::FailingRecords) = record_size(s.inner)
load_record!(dest, s::FailingRecords, n) =
    n == 3 ? throw(ArgumentError("record 3 is unreadable")) : load_record!(dest, s.inner, n)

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

@testset "field window: Float32 storage and background reading" begin
    nx, ny, nz = 2, 3, 1
    times = collect(0.0:10.0:60.0)
    data = reshape(collect(1.0:nx*ny*nz*7) .+ 0.1, nx, ny, nz, 7)     # 0.1: not exact in Float32
    # Float32 storage: values rounded to Float32 (exact for Float32 input);
    # weights and time interpolation in Float64.
    w64 = FieldWindow(ArrayRecords(data, times))
    w32 = FieldWindow(ArrayRecords(data, times); eltype = Float32)
    @test eltype(w32.data) == Float32
    ensure_window!(w64, 3.0, 7.0); ensure_window!(w32, 3.0, 7.0)
    @test w32.data[:, :, :, 1:2] == Float32.(w64.data[:, :, :, 1:2])
    @test time_weights(w32, 4.0) == time_weights(w64, 4.0)
    @test eltype(ArrayRecords(Float32.(data), times).data) == Float32
    @test_throws ArgumentError FieldWindow(ArrayRecords(data, times); eltype = Float16)

    # Background reading: same records in the slots, same values, as the
    # foreground loads, forward and backward; the next ensure_window! waits.
    for direction in (1, -1)
        plain = FieldWindow(ArrayRecords(data, times); nslots = 3)
        bg = FieldWindow(ArrayRecords(data, times); nslots = 4, prefetch = true)
        ts = direction == 1 ? (0.0:5.0:55.0) : (60.0:-5.0:5.0)
        for t in ts
            ensure_window!(plain, t, t + 5direction)
            ensure_window!(bg, t, t + 5direction)
            for τ in (t, t + 2.5direction, t + 5direction)
                s0, s1, a = time_weights(plain, τ)
                b0, b1, b = time_weights(bg, τ)
                @test plain.data[:, :, :, s0] == bg.data[:, :, :, b0] &&
                      plain.data[:, :, :, s1] == bg.data[:, :, :, b1] && a == b
            end
            prefetch!(bg, t + 5direction, t + 10direction)
        end
        @test bg.pending === nothing || (finish_prefetch!(bg); true)
        @test bg.loads == plain.loads           # every record read once in both
        @test load_seconds(bg) >= 0 && wait_seconds(bg) >= 0
    end
    # Nothing to do: no prefetch flag, interval loaded, outside the records.
    off = FieldWindow(ArrayRecords(data, times); nslots = 4)
    ensure_window!(off, 0.0, 5.0); prefetch!(off, 10.0, 15.0)
    @test off.pending === nothing
    bg = FieldWindow(ArrayRecords(data, times); nslots = 4, prefetch = true)
    ensure_window!(bg, 0.0, 5.0)
    prefetch!(bg, 5.0, 8.0)                     # records 1, 2 already there
    @test bg.pending === nothing
    prefetch!(bg, 70.0, 80.0)
    @test bg.pending === nothing
    prefetch!(bg, 10.0, 15.0)                   # record 3 in the background
    @test bg.pending !== nothing && bg.pending[3] == 3 && bg.slot_record[bg.pending[2]] == 0
    ensure_window!(bg, 10.0, 15.0)
    @test bg.pending === nothing && 3 in bg.slot_record
    # A failed background load reports the error of the load itself.
    failing = FieldWindow(FailingRecords(ArrayRecords(data, times)); nslots = 4, prefetch = true)
    ensure_window!(failing, 0.0, 5.0)
    prefetch!(failing, 10.0, 15.0)
    @test_throws ArgumentError ensure_window!(failing, 10.0, 15.0)
    close(FieldWindow(ArrayRecords(data, times); prefetch = true))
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
