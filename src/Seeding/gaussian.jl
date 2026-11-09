# Seeding method "gaussian": isotropic Gaussian clouds on the sphere.
#
# For each release time and each centre c = (λc, φc), n particles are placed at
#     p = Exp_c(ξ e_east + η e_north),   ξ, η ~ N(0, σ²) independent,
# where σ = sigma_deg (converted to radians) and Exp_c is the exponential map
# (move along the great circle in the direction of the tangent vector by the
# angle √(ξ² + η²)). The angular distance to the centre therefore follows a
# Rayleigh distribution of parameter σ (mean σ √(π/2)): σ is the standard
# deviation of each tangent-plane component, in degrees of arc.
# Release times (`release`):
# - "instant": for each time of release_times_s, particles_per_center
#   particles per centre are released at that time; a new independent
#   sample is drawn for every release time;
# - "uniform": release_times_s are the boundaries t_0 < t_1 < ... < t_m of
#   consecutive release windows [t_(j-1), t_j). In each window, each centre
#   releases particles_per_center particles, each at a time drawn
#   independently from the discrete uniform distribution on
#   t_(j-1) + k release_step_s, k = 0 .. (t_j - t_(j-1)) / release_step_s - 1
#   (the window length must be a multiple of release_step_s, normally the
#   time step of the advection, on whose clock the times must lie). The
#   particles are then sorted by release time (stable), which lets
#   `enoch advect` visit only the particles in flight at each step.
# All particles of the cloud are at depth depth_m.
# Truncation by the mask: a draw is rejected and redrawn when the particle
# would not be active at release (land cell, below the bottom, outermost row
# or outside the grid; see classify_position). The resulting distribution is
# the Gaussian restricted to the ocean domain and renormalised. A centre for
# which more than MAX_DRAWS_PER_PARTICLE draws are needed per particle on
# average (mostly land) is an error.
# `source` = index of the centre (1-based), used to identify release sites.

const MAX_DRAWS_PER_PARTICLE = 1000

function seed_particles(::Val{:gaussian}, params, rng; grid = nothing)
    grid === nothing &&
        throw(ArgumentError("gaussian seeding needs the model grid ([seeding] grid_file) to resample on land"))
    g = params["gaussian"]
    lons, lats = g["center_lon_deg"], g["center_lat_deg"]
    length(lons) == length(lats) && !isempty(lons) ||
        throw(ArgumentError("[gaussian] center_lon_deg and center_lat_deg must have the same, non-zero length"))
    n, σ = g["particles_per_center"], deg2rad(g["sigma_deg"])
    times = g["release_times_s"]
    isempty(times) && throw(ArgumentError("[gaussian] release_times_s is empty"))
    uniform = g["release"] == "uniform"
    if uniform
        windows = release_windows(times, g["release_step_s"])
        times = first.(windows)           # one sample per window, as per release time
    end

    depth = g["depth_m"]
    depth < maximum_depth(grid) ||
        throw(ArgumentError("[gaussian] depth_m = $depth is below the bottom of the grid"))
    total = length(times) * length(lons) * n
    lon, lat = zeros(total), zeros(total)
    release, source = zeros(total), zeros(Int, total)
    m = 0
    for (w, t) in enumerate(times), (c, (λc, φc)) in enumerate(zip(lons, lats))
        draws = 0
        for _ in 1:n
            m += 1
            while true
                draws += 1
                draws <= MAX_DRAWS_PER_PARTICLE * n ||
                    throw(ArgumentError("gaussian centre $c ($(λc)°, $(φc)°): almost all draws fall " *
                                        "outside the ocean domain at depth $depth m"))
                ξ, η = σ * randn(rng), σ * randn(rng)
                lon[m], lat[m] = tangent_to_sphere(λc, φc, ξ, η)
                classify_position(grid, lon[m], lat[m], depth) == ACTIVE && break
            end
            release[m], source[m] = t, c
            if uniform
                start, nslots = windows[w]
                release[m] = start + rand(rng, 0:(nslots - 1)) * g["release_step_s"]
            end
        end
    end
    order = uniform ? sortperm(release) : eachindex(release)      # sortperm is stable
    return (lon = lon[order], lat = lat[order], depth = fill(depth, total),
            release_time = release[order], source = source[order])
end

"""
    release_windows(boundaries, step) -> [(start, nslots), ...]

Release windows [t_(j-1), t_j) of the "uniform" release: start time and
number of release times `start + k step`, k = 0..nslots-1.
"""
function release_windows(boundaries, step)
    length(boundaries) >= 2 ||
        throw(ArgumentError("[gaussian] release = \"uniform\" needs at least two release_times_s " *
                            "(boundaries of the release windows)"))
    step > 0 || throw(ArgumentError("[gaussian] release_step_s must be positive"))
    map(2:length(boundaries)) do j
        a, b = boundaries[j - 1], boundaries[j]
        b > a || throw(ArgumentError("[gaussian] release_times_s must increase strictly with release = \"uniform\""))
        n = round(Int, (b - a) / step)
        abs(n * step - (b - a)) <= 1e-9 * (b - a) ||
            throw(ArgumentError("[gaussian] release window [$a, $b) s is not a multiple of release_step_s = $step s"))
        (Float64(a), n)
    end
end

const GAUSSIAN_SPECS = [
    ParameterSpec("center_lon_deg", Vector{Float64}, [0.0]; units = "deg",
                  description = "longitudes of the cloud centres"),
    ParameterSpec("center_lat_deg", Vector{Float64}, [45.0]; units = "deg", bounds = (-90, 90),
                  description = "latitudes of the cloud centres"),
    ParameterSpec("sigma_deg", Float64, 0.1; units = "deg", bounds = (0, 30),
                  description = "standard deviation of each tangent-plane component (degrees of arc)"),
    ParameterSpec("particles_per_center", Int, 100; bounds = (1, 10^9),
                  description = "particles per centre and per release time (instant) or window (uniform)"),
    ParameterSpec("depth_m", Float64, 10.0; units = "m", bounds = (0, 1e5),
                  description = "depth of the particles (positive downward)"),
    ParameterSpec("release_times_s", Vector{Float64}, [0.0]; units = "s",
                  description = "release times (instant), or boundaries of consecutive release windows (uniform), " *
                                "in seconds since time_origin"),
    ParameterSpec("release", String, "instant"; allowed = ["instant", "uniform"],
                  description = "instant: all particles at each release time; uniform: release times drawn " *
                                "uniformly in each window, on the release_step_s clock"),
    ParameterSpec("release_step_s", Float64, 3600.0; units = "s", bounds = (1e-6, 1e10),
                  description = "uniform: resolution of the release times (the advection time step)"),
]
