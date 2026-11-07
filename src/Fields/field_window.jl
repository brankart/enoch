# Time window of a gridded field: holds the few records that bracket the
# current time step, loaded progressively from a record source.
#
# Time interpolation (linear between consecutive records n and n+1):
#   f(t) = (1 - a) f_n + a f_{n+1},   a = (t - t_n) / (t_{n+1} - t_n).
# A field with a single record is steady (f(t) = f_1 for all t).
# Outside [t_1, t_N] (N > 1) the field is undefined: requesting it is an error
# (no extrapolation in time).
#
# Records are stored in slots in any order; `slot_record[s]` tells which
# record is in slot s (0 = empty). Sliding the window forward or backward in
# time only loads the missing records.

mutable struct FieldWindow{S <: AbstractRecordSource}
    source :: S
    times :: Vector{Float64}          # all record times of the source [s]
    data :: Array{Float64, 4}         # (nx, ny, nz, nslots)
    slot_record :: Vector{Int}        # record index held by each slot
    loads :: Int                      # number of records loaded so far (diagnostic)
    load_seconds :: Float64           # wall-clock time spent loading records [s] (diagnostic)
end

"""
    FieldWindow(source; nslots = 3)

Time window over `source` holding at most `nslots` records (≥ 2 unless the
field is steady).
"""
function FieldWindow(source::AbstractRecordSource; nslots = 3)
    times = record_times(source)
    nslots = length(times) == 1 ? 1 : nslots
    nslots >= 1 && (length(times) == 1 || nslots >= 2) ||
        throw(ArgumentError("a time-dependent field needs nslots ≥ 2"))
    data = zeros(record_size(source)..., nslots)
    return FieldWindow(source, times, data, zeros(Int, nslots), 0, 0.0)
end

is_steady(w::FieldWindow) = length(w.times) == 1

# Tolerance [s] on the time range, absorbing round-off of the clock.
time_tolerance(w::FieldWindow) = 1e-9 * max(1.0, abs(w.times[end]), abs(w.times[1]))

"""
    covers_time(w, t) -> Bool

Whether the field is defined at time `t` [s] (always true if steady).
"""
covers_time(w::FieldWindow, t) =
    is_steady(w) || w.times[1] - time_tolerance(w) <= t <= w.times[end] + time_tolerance(w)

# Record interval index n such that times[n] ≤ t ≤ times[n+1].
@inline function record_interval(times, t)
    n = searchsortedlast(times, t)
    return clamp(n, 1, length(times) - 1)
end

"""
    ensure_window!(w, ta, tb)

Load the records needed to interpolate in time anywhere in [ta, tb].
"""
function ensure_window!(w::FieldWindow, ta, tb)
    if is_steady(w)
        w.slot_record[1] == 1 || load_into_slot!(w, 1, 1)
        return w
    end
    tmin, tmax = minmax(ta, tb)
    covers_time(w, tmin) && covers_time(w, tmax) ||
        throw(ArgumentError("time interval [$tmin, $tmax] s outside field records " *
                            "[$(w.times[1]), $(w.times[end])] s"))
    needed = record_interval(w.times, tmin):(record_interval(w.times, tmax) + 1)
    length(needed) <= length(w.slot_record) ||
        throw(ArgumentError("time step spans $(length(needed)) records, window holds " *
                            "$(length(w.slot_record)): reduce the time step or enlarge the window"))
    for n in needed
        n in w.slot_record && continue
        free = findfirst(r -> !(r in needed), w.slot_record)
        load_into_slot!(w, free, n)
    end
    return w
end

function load_into_slot!(w::FieldWindow, slot, n)
    w.load_seconds += @elapsed load_record!(view(w.data, :, :, :, slot), w.source, n)
    w.slot_record[slot] = n
    w.loads += 1
    return w
end

"""
    close(w::FieldWindow)

Close the files of the record source (they are reopened if needed).
"""
Base.close(w::FieldWindow) = close(w.source)

# Diagnostics and file handling of objects holding windows (velocities,
# tracer samplers), through their `windows(x)` method.
"""Wall-clock time [s] spent loading records (window, or all windows of a velocity or tracer sampler)."""
load_seconds(w::FieldWindow) = w.load_seconds
load_seconds(x) = sum(load_seconds, windows(x); init = 0.0)

"""Close the files read by all windows of a velocity or tracer sampler."""
close_files(x) = foreach(close, windows(x))

"""
    time_weights(w, t) -> (slot0, slot1, a)

Slots of the records bracketing `t` and weight `a` of the later one.
The records must have been loaded by `ensure_window!`.
"""
@inline function time_weights(w::FieldWindow, t)
    is_steady(w) && return 1, 1, 0.0
    n = record_interval(w.times, t)
    s0 = findfirst(==(n), w.slot_record)
    s1 = findfirst(==(n + 1), w.slot_record)
    (s0 === nothing || s1 === nothing) &&
        throw(ArgumentError("records for t = $t s not loaded (call ensure_window!)"))
    a = (t - w.times[n]) / (w.times[n+1] - w.times[n])
    return s0, s1, clamp(a, 0.0, 1.0)
end

"""
Number of slots needed for time steps of size |dt| [s] with records of
`times`: 2 + the number of record intervals one step can overlap beyond one.
"""
function required_slots(times, dt)
    length(times) == 1 && return 1
    return 2 + ceil(Int, abs(dt) / minimum(diff(times)))
end
