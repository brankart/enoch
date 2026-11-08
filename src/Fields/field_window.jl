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
#
# Storage type (`eltype`): Float64 (default) or Float32. Model output files
# usually store Float32, which Float32 storage holds exactly; fields
# converted when loaded (scaled velocities, CROCO ω/(∂z/∂κ)) are then
# rounded to Float32 (relative error ≤ 6e-8). Interpolation always computes
# in Float64.
#
# Background reading (`prefetch = true`): after the window has been
# prepared for an interval, `prefetch!` starts loading the next missing
# record (up to the end of the run) into a free slot, in a separate task (on
# an interactive thread when Julia has one: `julia -t N,1`), while the
# particles are advected. The `ensure_window!` that needs it waits for it. The
# loaded values are the same, so results are unchanged. File reading is
# serialised by NETCDF_LOCK (the NetCDF/HDF5 libraries are not
# thread-safe).

mutable struct FieldWindow{S <: AbstractRecordSource, T}
    source :: S
    times :: Vector{Float64}          # all record times of the source [s]
    data :: Array{T, 4}               # (nx, ny, nz, nslots)
    slot_record :: Vector{Int}        # record index held by each slot (0 = none)
    loads :: Int                      # number of records loaded so far (diagnostic)
    load_seconds :: Float64           # wall-clock time spent loading records [s] (diagnostic)
    wait_seconds :: Float64           # time the caller waited for records [s] (≤ load_seconds with prefetch)
    prefetch :: Bool                  # load the next record in the background
    pending :: Union{Nothing, Tuple{Task, Int, Int}}   # background load: (task, slot, record)
    in_use :: UnitRange{Int}          # records needed by the last ensure_window! interval
    mirror :: Any                     # nothing, or copy of the window on a device (see attach_device!)
end

"""
    FieldWindow(source; nslots = 3, eltype = Float64, prefetch = false)

Time window over `source` holding at most `nslots` records (≥ 2 unless the
field is steady), stored as `eltype` (Float64 or Float32). With `prefetch`,
`prefetch!` loads the next record in the background (needs one slot more
than the records of one interval).
"""
function FieldWindow(source::AbstractRecordSource; nslots = 3, eltype = Float64, prefetch = false)
    eltype in (Float64, Float32) || throw(ArgumentError("storage type must be Float64 or Float32"))
    times = record_times(source)
    nslots = length(times) == 1 ? 1 : nslots
    nslots >= 1 && (length(times) == 1 || nslots >= 2) ||
        throw(ArgumentError("a time-dependent field needs nslots ≥ 2"))
    data = zeros(eltype, record_size(source)..., nslots)
    return FieldWindow(source, times, data, zeros(Int, nslots), 0, 0.0, 0.0,
                       prefetch && length(times) > 1, nothing, 0:-1, nothing)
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

# Records needed to interpolate in time anywhere in [ta, tb].
function needed_records(w::FieldWindow, ta, tb)
    tmin, tmax = minmax(ta, tb)
    return record_interval(w.times, tmin):(record_interval(w.times, tmax) + 1)
end

"""
    ensure_window!(w, ta, tb)

Load the records needed to interpolate in time anywhere in [ta, tb]
(waiting for a background load if it holds one of them).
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
    needed = needed_records(w, ta, tb)
    length(needed) <= length(w.slot_record) ||
        throw(ArgumentError("time step spans $(length(needed)) records, window holds " *
                            "$(length(w.slot_record)): reduce the time step or enlarge the window"))
    # Wait for a background load only when its record is needed now.
    w.pending !== nothing && w.pending[3] in needed && finish_prefetch!(w)
    for n in needed
        n in w.slot_record && continue
        load_into_slot!(w, free_slot(w, needed), n)
    end
    w.in_use = needed
    return w
end

# Slot holding no record of `needed` and not being filled in the background
# (if that is the only one, wait for the background load first).
function free_slot(w::FieldWindow, needed)
    busy = w.pending === nothing ? 0 : w.pending[2]
    slot = findfirst(s -> s != busy && !(w.slot_record[s] in needed), eachindex(w.slot_record))
    slot === nothing || return slot
    finish_prefetch!(w)
    return findfirst(s -> !(w.slot_record[s] in needed), eachindex(w.slot_record))
end

function load_into_slot!(w::FieldWindow, slot, n)
    seconds = @elapsed load_record!(view(w.data, :, :, :, slot), w.source, n)
    w.load_seconds += seconds
    w.wait_seconds += seconds
    w.slot_record[slot] = n
    w.loads += 1
    update_mirror!(w, slot)
    return w
end

"""
    prefetch!(w, t, t_end)

Start loading, in the background, the first record missing for the coming
interval from `t` to `t_end` (in the direction of time from `t` to
`t_end`; typically `t_end` is the end of the run), into a slot that holds
neither a record of the current interval nor an earlier record of the
coming one. Does nothing without `prefetch`, while another load is pending,
outside the records, or without a free slot.
"""
function prefetch!(w::FieldWindow, t, t_end)
    (w.prefetch && w.pending === nothing) || return w
    covers_time(w, t) && covers_time(w, t_end) || return w
    coming = needed_records(w, t, t_end)
    coming = t_end >= t ? coming : reverse(coming)
    k = findfirst(r -> !(r in w.slot_record), coming)
    k === nothing && return w
    keep = view(coming, 1:k-1)
    free = findfirst(r -> !(r in w.in_use) && !(r in keep), w.slot_record)
    free === nothing && return w
    n = coming[k]
    w.slot_record[free] = 0                     # the slot is being overwritten
    dest, source = view(w.data, :, :, :, free), w.source
    task = spawn_reader(() -> @elapsed load_record!(dest, source, n))
    w.pending = (task, free, n)
    return w
end

"""Wait for the background load of `w`, if any, and register its record."""
function finish_prefetch!(w::FieldWindow)
    w.pending === nothing && return w
    task, slot, n = w.pending
    w.pending = nothing
    seconds = 0.0
    w.wait_seconds += @elapsed try
        seconds = fetch(task)
    catch e
        # Report the error of the load itself (e.g. ArgumentError), not the task wrapper.
        e isa TaskFailedException ? throw(e.task.exception) : rethrow()
    end
    w.load_seconds += seconds
    w.slot_record[slot] = n
    w.loads += 1
    update_mirror!(w, slot)
    return w
end

# Background loads run on an interactive thread if Julia has one (they then
# do not take a thread from the particle loop), otherwise on the default pool.
spawn_reader(f) = Threads.nthreads(:interactive) > 0 ? Threads.@spawn(:interactive, f()) :
                  Threads.@spawn(f())

"""
    close(w::FieldWindow)

Close the files of the record source (they are reopened if needed).
"""
function Base.close(w::FieldWindow)
    w.pending === nothing || try finish_prefetch!(w) catch end   # never close under a pending load
    close(w.source)
end

# Diagnostics and file handling of objects holding windows (velocities,
# tracer samplers), through their `windows(x)` method.
"""Wall-clock time [s] spent loading records (window, or all windows of a velocity or tracer sampler)."""
load_seconds(w::FieldWindow) = w.load_seconds
load_seconds(x) = sum(load_seconds, windows(x); init = 0.0)

"""Wall-clock time [s] the caller waited for records (excludes background loading hidden by the run)."""
wait_seconds(w::FieldWindow) = w.wait_seconds
wait_seconds(x) = sum(wait_seconds, windows(x); init = 0.0)

"""Start background loads in all windows of `x` (see `prefetch!(w, t, t_end)`)."""
prefetch!(x, t, t_end) = (foreach(w -> prefetch!(w, t, t_end), windows(x)); x)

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
