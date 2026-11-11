# Release times of the seeding methods "gaussian" and "uniform" (parameters
# release_times_s, release, release_step_s of their sections):
# - "instant": particles_per_center particles per centre at each time of
#   release_times_s (a new sample of positions for each time);
# - "uniform": release_times_s are the boundaries t_0 < t_1 < ... < t_m of
#   consecutive release windows [t_(j-1), t_j). In each window, each centre
#   releases particles_per_center particles, each at a time drawn
#   independently from the discrete uniform distribution on
#   t_(j-1) + k release_step_s, k = 0 .. (t_j - t_(j-1)) / release_step_s - 1
#   (the window length must be a multiple of release_step_s, normally the
#   time step of the advection, on whose clock the times must lie). The
#   particles are then sorted by release time (stable), which lets
#   `enoch advect` visit only the particles in flight at each step.

const RELEASE_SPECS = [
    ParameterSpec("release_times_s", Vector{Float64}, [0.0]; units = "s",
                  description = "release times (instant), or boundaries of consecutive release windows (uniform), " *
                                "in seconds since time_origin"),
    ParameterSpec("release", String, "instant"; allowed = ["instant", "uniform"],
                  description = "instant: all particles at each release time; uniform: release times drawn " *
                                "uniformly in each window, on the release_step_s clock"),
    ParameterSpec("release_step_s", Float64, 3600.0; units = "s", bounds = (1e-6, 1e10),
                  description = "uniform: resolution of the release times (the advection time step)"),
]

"""
    ReleasePlan(section, method)

Release times of a seeding section: `times` (one sample of positions per
entry: the release times, or the window starts), and for "uniform" the
windows (start, number of release times).
"""
struct ReleasePlan
    times :: Vector{Float64}
    uniform :: Bool
    windows :: Vector{Tuple{Float64, Int}}
    step :: Float64
end

function ReleasePlan(section, method)
    times = section["release_times_s"]
    isempty(times) && throw(ArgumentError("[$method] release_times_s is empty"))
    if section["release"] == "uniform"
        windows = release_windows(times, section["release_step_s"]; method)
        return ReleasePlan(first.(windows), true, windows, section["release_step_s"])
    end
    return ReleasePlan(collect(Float64, times), false, Tuple{Float64, Int}[], 0.0)
end

"""Release time of a particle of sample w (window w for "uniform": one random draw)."""
function draw_release_time(rng, plan::ReleasePlan, w)
    plan.uniform || return plan.times[w]
    start, nslots = plan.windows[w]
    return start + rand(rng, 0:(nslots - 1)) * plan.step
end

"""Order of the seeded particles: by release time (stable) for "uniform", as drawn otherwise."""
release_order(plan::ReleasePlan, release) = plan.uniform ? sortperm(release) : eachindex(release)

"""
    release_windows(boundaries, step; method = "gaussian") -> [(start, nslots), ...]

Release windows [t_(j-1), t_j) of the "uniform" release: start time and
number of release times `start + k step`, k = 0..nslots-1.
"""
function release_windows(boundaries, step; method = "gaussian")
    length(boundaries) >= 2 ||
        throw(ArgumentError("[$method] release = \"uniform\" needs at least two release_times_s " *
                            "(boundaries of the release windows)"))
    step > 0 || throw(ArgumentError("[$method] release_step_s must be positive"))
    map(2:length(boundaries)) do j
        a, b = boundaries[j - 1], boundaries[j]
        b > a || throw(ArgumentError("[$method] release_times_s must increase strictly with release = \"uniform\""))
        n = round(Int, (b - a) / step)
        abs(n * step - (b - a)) <= 1e-9 * (b - a) ||
            throw(ArgumentError("[$method] release window [$a, $b) s is not a multiple of release_step_s = $step s"))
        (Float64(a), n)
    end
end
