# Seeding method "gaussian": isotropic Gaussian clouds on the sphere.
#
# For each release time and each centre c = (λc, φc), n particles are placed at
#     p = Exp_c(ξ e_east + η e_north),   ξ, η ~ N(0, σ²) independent,
# where σ = sigma_deg (converted to radians) and Exp_c is the exponential map
# (move along the great circle in the direction of the tangent vector by the
# angle √(ξ² + η²)). The angular distance to the centre therefore follows a
# Rayleigh distribution of parameter σ (mean σ √(π/2)): σ is the standard
# deviation of each tangent-plane component, in degrees of arc.
# Release times (`release`, "instant" or "uniform"): src/Seeding/release_times.jl.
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
    plan = ReleasePlan(g, "gaussian")
    times = plan.times                    # one sample of positions per release time or window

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
            release[m], source[m] = draw_release_time(rng, plan, w), c
        end
    end
    order = release_order(plan, release)
    return (lon = lon[order], lat = lat[order], depth = fill(depth, total),
            release_time = release[order], source = source[order])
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
    RELEASE_SPECS...,
]
