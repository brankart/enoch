# Seeding method "uniform": particles uniformly distributed over a water
# volume: a circular area (spherical cap of radius r around each centre)
# between two depths.
#
# Horizontal: uniform in area on the sphere. The angular distance θ to the
# centre has cos θ uniform in [cos α, 1] (α = r/R, R the radius of the
# sphere of the grid) and the direction is uniform in [0, 2π): the point is
# Exp_c(θ (cos β e_east + sin β e_north)) (as for the Gaussian clouds).
# Vertical: depth d uniform in [depth_min_m, depth_max_m]. The volume
# element R² dΩ dz neglects the curvature of depth layers (relative error
# depth/R < 10⁻³).
# Water only: a draw is rejected and redrawn when the particle would not be
# active at release (land cell, below the bottom, outermost row or outside
# the grid, see classify_position). The result
# is uniform per unit volume of water in the region, i.e. the number of
# particles in each model cell is proportional to its water volume in the
# region (density weighted by cell volumes).
# depth_reference:
# - "mean_sea_level": d is the depth below z = 0 (as for all seedings);
# - "free_surface" (CROCO): d is the depth below the free surface ζ at the
#   release time (ζ from `[seeding] vertical_file`, bilinear on ocean ρ
#   points and linear in time, as in the advection). The water column is
#   then [ζ, −h] and the seeding is uniform in it; the depth stored is
#   d − ζ (from z = 0, negative where the particle is above z = 0).
#   With "mean_sea_level" and ζ > 0, the water above z = 0 would receive no
#   particle (on SWIO ζ ≈ 0.4 m while the top s-layer is 1–2 m thick).
# Release times: src/Seeding/release_times.jl. `source` = index of the centre.

function seed_particles(::Val{:uniform}, params, rng; grid = nothing)
    grid === nothing &&
        throw(ArgumentError("uniform seeding needs the model grid ([seeding] grid_file) to keep water only"))
    u = params["uniform"]
    lons, lats = u["center_lon_deg"], u["center_lat_deg"]
    length(lons) == length(lats) && !isempty(lons) ||
        throw(ArgumentError("[uniform] center_lon_deg and center_lat_deg must have the same, non-zero length"))
    radii = u["radius_km"]
    length(radii) in (1, length(lons)) ||
        throw(ArgumentError("[uniform] radius_km must have one value or one per centre"))
    dmin, dmax = u["depth_min_m"], u["depth_max_m"]
    dmax > dmin || throw(ArgumentError("[uniform] depth_max_m must be larger than depth_min_m"))
    from_surface = u["depth_reference"] == "free_surface"
    zeta = from_surface ? free_surface_records(grid, params) : nothing
    R = hasproperty(grid, :earth_radius_m) ? grid.earth_radius_m : DEFAULT_EARTH_RADIUS_M
    plan = ReleasePlan(u, "uniform")
    n = u["particles_per_center"]
    total = length(plan.times) * length(lons) * n
    lon, lat, depth = zeros(total), zeros(total), zeros(total)
    release, source = zeros(total), zeros(Int, total)
    m = 0
    for w in eachindex(plan.times), (c, (λc, φc)) in enumerate(zip(lons, lats))
        α = 1e3 * radii[min(c, end)] / R
        α < π || throw(ArgumentError("[uniform] radius_km is larger than half the circumference"))
        draws = 0
        for _ in 1:n
            m += 1
            # Release time first: with "free_surface", ζ depends on it.
            t = draw_release_time(rng, plan, w)
            while true
                draws += 1
                draws <= MAX_DRAWS_PER_PARTICLE * n ||
                    throw(ArgumentError("uniform centre $c ($(λc)°, $(φc)°): almost all draws fall " *
                                        "outside the water between $dmin and $dmax m"))
                θ = acos(1 - rand(rng) * (1 - cos(α)))
                β = 2π * rand(rng)
                lon[m], lat[m] = tangent_to_sphere(λc, φc, θ * cos(β), θ * sin(β))
                d = dmin + (dmax - dmin) * rand(rng)
                if from_surface
                    x, y = grid_state(grid, lon[m], lat[m])
                    ζ = free_surface_at(grid, zeta, x, y, t)
                    depth[m] = d - ζ
                else
                    depth[m] = d
                end
                classify_position(grid, lon[m], lat[m], depth[m]) == ACTIVE && break
            end
            release[m], source[m] = t, c
        end
    end
    order = release_order(plan, release)
    return (lon = lon[order], lat = lat[order], depth = depth[order],
            release_time = release[order], source = source[order])
end

# ζ records of the CROCO file `[seeding] vertical_file` (window of 2 slots).
function free_surface_records(grid, params)
    grid isa CrocoGrid ||
        throw(ArgumentError("[uniform] depth_reference = \"free_surface\" is only for CROCO grids"))
    s, u = params["seeding"], params["uniform"]
    file = s["vertical_file"]
    isempty(file) && throw(ArgumentError("[uniform] depth_reference = \"free_surface\" needs [seeding] vertical_file " *
                                         "(a CROCO output file with $(u["zeta_var"]))"))
    records = NetCDFRecords([file], u["zeta_var"]; time_var = u["time_var"])
    origin = records.time_origin
    origin == s["time_origin"] ||
        throw(ArgumentError("$file: time origin \"$origin\" differs from [seeding] time_origin \"$(s["time_origin"])\""))
    return FieldWindow(records; nslots = 2)
end

# ζ at grid state (x, y) and time t (window advanced as needed).
function free_surface_at(grid::CrocoGrid, zeta, x, y, t)
    covers_time(zeta, t) ||
        throw(ArgumentError("release time $t s is outside the ζ records of [seeding] vertical_file"))
    ensure_window!(zeta, t, t)
    return free_surface(grid, zeta, x, y, t)
end

const UNIFORM_SPECS = [
    ParameterSpec("center_lon_deg", Vector{Float64}, [0.0]; units = "deg",
                  description = "longitudes of the centres of the circular areas"),
    ParameterSpec("center_lat_deg", Vector{Float64}, [45.0]; units = "deg", bounds = (-90, 90),
                  description = "latitudes of the centres"),
    ParameterSpec("radius_km", Vector{Float64}, [10.0]; units = "km", bounds = (1e-6, 2e4),
                  description = "radius of the circular areas (one value, or one per centre)"),
    ParameterSpec("depth_min_m", Float64, 0.0; units = "m", bounds = (0, 1e5),
                  description = "top of the depth range (positive downward)"),
    ParameterSpec("depth_max_m", Float64, 1e4; units = "m", bounds = (0, 1e5),
                  description = "bottom of the depth range (beyond the bottom: the whole water column)"),
    ParameterSpec("depth_reference", String, "mean_sea_level"; allowed = ["mean_sea_level", "free_surface"],
                  description = "depths below z = 0, or (croco) below the free surface at the release time " *
                                "(zeta from [seeding] vertical_file)"),
    ParameterSpec("zeta_var", String, "zeta"; description = "free_surface: name of the free-surface variable"),
    ParameterSpec("time_var", String, "time"; description = "free_surface: name of the time variable"),
    ParameterSpec("particles_per_center", Int, 100; bounds = (1, 10^9),
                  description = "particles per centre and per release time (instant) or window (uniform)"),
    RELEASE_SPECS...,
]
