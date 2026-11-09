# Release schedule of a particle set on the clock of a run,
# t_n = t_start + n dt (dt signed): release step n_i of every particle, and
# the index ranges of the particles concerned by a step.
#
# A particle released at step n_i is active (unless lost) from n_i until
# n_i + A, where A is the tracking duration in steps (A = typemax(Int): no
# limit). When the particles are ordered by release step in the run
# direction (as written by the "uniform" Gaussian seeding), the particles
# released and not yet completed at step n form a contiguous index range,
# found by binary search, and the loops of a step visit only that range.
# Otherwise every range is the whole set: same results, more work.

struct ReleaseSchedule
    step :: Vector{Int}       # release step n_i of each particle
    ordered :: Bool           # step sorted (ranges usable)
    max_age_steps :: Int      # tracking duration A in steps; typemax(Int) = no limit
end

"""
    ReleaseSchedule(particles, t_start, dt; max_age_s = Inf)

Release steps of `particles` on the clock `t_start + n dt`. Ranges are used
only if all particles are still unreleased and their release steps are
sorted.
"""
function ReleaseSchedule(p::Particles, t_start, dt; max_age_s = Inf)
    step = [round(Int, clamp((r - t_start) / dt, -1e15, 1e15)) for r in p.release_time]
    ordered = all(==(NOT_RELEASED), p.status) && issorted(step)
    return ReleaseSchedule(step, ordered, age_steps(max_age_s, dt))
end

function age_steps(max_age_s, dt)
    isfinite(max_age_s) || return typemax(Int)
    a = round(Int, max_age_s / abs(dt))
    abs(a * abs(dt) - max_age_s) <= 1e-9 * max(max_age_s, abs(dt)) ||
        throw(ArgumentError("tracking duration $max_age_s s is not a multiple of the time step $(abs(dt)) s"))
    return a
end

# Steps n - a, saturated (a may be typemax(Int)).
steps_before(n, a) = a == typemax(Int) ? typemin(Int) : n - a

# Range of the particles whose release step is in [lo, hi].
function step_range(s::ReleaseSchedule, lo, hi)
    s.ordered || return eachindex(s.step)
    return searchsortedfirst(s.step, lo):searchsortedlast(s.step, hi)
end

"""Particles that may be active during the step from t_n to t_(n+1)."""
stepping_range(s::ReleaseSchedule, n) = step_range(s, steps_before(n, s.max_age_steps) + 1, n)

"""Particles that may be released at t_n."""
release_range(s::ReleaseSchedule, n) = step_range(s, n, n)

"""Particles that may be active, or have just been lost or completed, at t_n."""
recent_range(s::ReleaseSchedule, n) = step_range(s, steps_before(n, s.max_age_steps), n)

"""
    output_groups(s, n, every, nobs) -> Vector{Pair{Vector{Int}, Int}}

Particles with an observation at step n, grouped by observation index k
(1-based): a particle released at step n_i has its observation k at step
n_i + (k - 1) every, k = 1..nobs. Returns `indices => k` pairs.
"""
function output_groups(s::ReleaseSchedule, n, every, nobs)
    groups = Pair{Vector{Int}, Int}[]
    if s.ordered
        for k in 1:nobs
            r = release_range(s, n - (k - 1) * every)
            isempty(r) || push!(groups, collect(r) => k)
        end
    else
        byobs = Dict{Int, Vector{Int}}()
        for (i, ni) in enumerate(s.step)
            age = n - ni
            0 <= age <= (nobs - 1) * every && age % every == 0 || continue
            push!(get!(byobs, age ÷ every + 1, Int[]), i)
        end
        for k in sort!(collect(keys(byobs)))
            push!(groups, byobs[k] => k)
        end
    end
    return groups
end
