# Accuracy check of interpolation and advection on the axisymmetric vortex
# (`enoch vortex-check`).
#
# Particles start due north of the vortex centre at angular distances α₀
# (start_alpha_deg) and are advected separately during `periods` rotation
# periods T(α₀), rounded to a whole number of time steps. Diagnostics:
#   position error  great-circle distance between the final position and the
#                   exact position p(t) (analytic rotation, same duration)
#   radial error    max over the time steps of R |α(t) − α₀| (exact value 0)
#   closure         distance between final and initial positions (includes
#                   the effect of rounding the duration to whole steps)
# `velocity = "analytic"` evaluates the exact velocity (time-stepping error
# only); `"gridded"` uses the C-grid fields and the interpolation scheme.

schema_section(schema::ParameterSchema, name) =
    last(schema.sections[findfirst(s -> first(s) == name, schema.sections)])

const VORTEX_CHECK_SCHEMA = ParameterSchema(
    "vortex_check",
    "Accuracy of interpolation and advection on the analytic axisymmetric vortex.",
    [
        "vortex" => schema_section(VORTEX_SCHEMA, "vortex"),
        "grid" => schema_section(VORTEX_SCHEMA, "grid"),
        "time" => with_default(schema_section(VORTEX_SCHEMA, "time"), "nt", 1),
        "advection" => filter(s -> s.name != "duration_s", ADVECTION_SPECS),
        "boundaries" => BOUNDARY_SPECS,
        "check" => [
            ParameterSpec("velocity", String, "gridded"; allowed = ["gridded", "analytic"],
                          description = "gridded: interpolated C-grid fields; analytic: exact velocity"),
            ParameterSpec("start_alpha_deg", Vector{Float64}, [0.5, 1.0, 2.0, 3.0, 4.0];
                          units = "deg", bounds = (0, 89),
                          description = "angular distances to the centre of the starting points (due north)"),
            ParameterSpec("start_depth_m", Float64, 10.0; units = "m", bounds = (0, 1e5),
                          description = "starting depth"),
            ParameterSpec("periods", Float64, 1.0; bounds = (1e-6, 1e6),
                          description = "duration of each run in rotation periods T(α₀)"),
        ],
    ];
    checks = VORTEX_GRID_CHECKS,
)

register_schema!(VORTEX_CHECK_SCHEMA)

function vortex_check_velocity(params, grid, vortex)
    params["check"]["velocity"] == "analytic" &&
        return AnalyticVelocity((λ, φ, z, t) -> (velocity(vortex, λ, φ)..., 0.0))
    nt, interval = params["time"]["nt"], params["time"]["dt_s"]
    times = [(n - 1) * interval for n in 1:nt]
    nslots = required_slots(times, params["advection"]["timestep_s"])
    _, rotation = vortex_geometry(params)
    source(variable) = ConstantRecords(vortex_field(vortex, grid, variable, rotation), times)
    return GriddedVelocity(grid, source(:u), source(:v), source(:w); nslots,
                           interpolation = params["advection"]["interpolation"])
end

"""
    run_vortex_check(params; io = stdout) -> Vector{NamedTuple}

Run the accuracy check described at the top of this file and print a table.
"""
function run_vortex_check(params; io = stdout)
    grid, vortex = build_vortex(params)
    vel = vortex_check_velocity(params, grid, vortex)
    adv, chk = params["advection"], params["check"]
    bc = boundary_conditions(params["boundaries"])
    R = grid.earth_radius_m
    dt = adv["timestep_s"]
    sign = adv["direction"] == "forward" ? 1 : -1

    results = NamedTuple[]
    for α0 in chk["start_alpha_deg"]
        lon0, lat0 = vortex.center_lon_deg, vortex.center_lat_deg + α0
        lat0 < 90 || throw(ArgumentError("start point beyond the pole for α₀ = $α0°"))
        period = rotation_period(vortex, lon0, lat0)
        nsteps = max(1, round(Int, chk["periods"] * period / dt))
        duration = nsteps * dt
        p = Particles([lon0], [lat0], [chk["start_depth_m"]]; release_time = adv["start_time_s"])
        αref = angular_distance(vortex, lon0, lat0)
        max_radial = Ref(0.0)
        track(p, t, n) = p.status[1] == ACTIVE &&
            (max_radial[] = max(max_radial[], R * abs(angular_distance(vortex, p.lon[1], p.lat[1]) - αref)))
        advect!(p, vel, grid; advection_kwargs(adv)..., duration_s = duration, boundaries = bc,
                callback = track)
        exact = analytic_position(vortex, lon0, lat0, sign * duration)
        push!(results, (alpha_deg = α0, period_s = period, steps = nsteps,
                        position_error_m = great_circle_distance(R, p.lon[1], p.lat[1], exact...),
                        max_radial_error_m = max_radial[],
                        closure_m = great_circle_distance(R, p.lon[1], p.lat[1], lon0, lat0),
                        path_length_m = speed(vortex, lon0, lat0) * duration,
                        status = STATUS_NAMES[p.status[1]]))
    end
    print_vortex_check(io, params, results)
    return results
end

function print_vortex_check(io, params, results)
    adv = params["advection"]
    println(io, "vortex check: profile = $(params["vortex"]["profile"]), velocity = ",
            params["check"]["velocity"], ", grid spacing = $(params["grid"]["dlon_deg"])° × ",
            "$(params["grid"]["dlat_deg"])°, $(adv["timestepper"]), dt = $(adv["timestep_s"]) s, ",
            "$(adv["direction"]), $(adv["mode"]), periods = $(params["check"]["periods"])")
    println(io, rpad("α₀ [deg]", 10), rpad("T [s]", 14), rpad("steps", 8),
            rpad("pos. err [m]", 14), rpad("rel. err", 11), rpad("radial [m]", 13),
            rpad("closure [m]", 13), "status")
    for r in results
        fmt(x) = string(round(x; sigdigits = 4))
        println(io, rpad(fmt(r.alpha_deg), 10), rpad(fmt(r.period_s), 14), rpad(r.steps, 8),
                rpad(fmt(r.position_error_m), 14), rpad(fmt(r.position_error_m / r.path_length_m), 11),
                rpad(fmt(r.max_radial_error_m), 13), rpad(fmt(r.closure_m), 13), r.status)
    end
    println(io, "rel. err = position error / path length")
end
