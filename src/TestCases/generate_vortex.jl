# Driver of `enoch vortex`: parameters -> grid, analytic fields -> NetCDF files.
#
# Fields written (steady, depth-independent):
#   uo  at U points: eastward velocity  [m s-1]
#   vo  at V points: northward velocity [m s-1]
#   wo  at W points: vertical velocity = 0 [m s-1], positive upward (NEMO sign)
#   angdist at T points: angular distance to the vortex centre [deg].
#     It is constant along exact trajectories: a test for tracer tagging.
# All fields are set to 0 where the corresponding mask is 0 (land), as in
# NEMO output.

const ROTATION_KEYS = ("type", "rotation_center_lon_deg", "rotation_center_lat_deg",
                       "rotation_tilt_deg")

"""
    vortex_geometry(params) -> (grid, rotation)

Grid of the `[grid]` section: a RegularLonLatCGrid (rotation = nothing) or,
for type = "rotated", a CurvilinearCGrid regular in rotated coordinates
(rotation = (frame, grid in rotated coordinates)).
"""
function vortex_geometry(params)
    gp = params["grid"]
    kw = NamedTuple(Symbol(k) => v for (k, v) in sort!(collect(gp); by = first) if !(k in ROTATION_KEYS))
    regular = RegularLonLatCGrid(; kw...)
    get(gp, "type", "regular") == "regular" && return regular, nothing
    frame = RotatedFrame(gp["rotation_center_lon_deg"], gp["rotation_center_lat_deg"],
                         gp["rotation_tilt_deg"])
    return rotated_lonlat_cgrid(frame; kw...), (frame, regular)
end

"""
    build_vortex(params) -> (grid, vortex)
"""
function build_vortex(params)
    grid, _ = vortex_geometry(params)
    return grid, make_vortex(params, grid)
end

function make_vortex(params, grid)
    p = params["vortex"]
    return AxisymmetricVortex(; center_lon_deg = p["center_lon_deg"],
                                  center_lat_deg = p["center_lat_deg"],
                                  profile = vortex_profile(p["profile"], p),
                                  rotation = p["rotation"],
                                  earth_radius_m = grid.earth_radius_m)
end

"""
    vortex_field(vortex, grid, variable) -> Array (nx, ny, nz)

Analytic `variable` (`:u`, `:v`, `:w` or `:angdist`) at its grid points, masked.
"""
function vortex_field(vortex::AxisymmetricVortex, grid::RegularLonLatCGrid, variable::Symbol)
    point = variable === :angdist ? :t : variable
    variable === :w && return zeros(grid.nx, grid.ny, grid.nz)   # mask irrelevant for zeros
    lons, lats = point_lons(grid, point), point_lats(grid, point)
    value(λ, φ) = variable === :u ? velocity(vortex, λ, φ)[1] :
                  variable === :v ? velocity(vortex, λ, φ)[2] :
                  variable === :angdist ? rad2deg(angular_distance(vortex, λ, φ)) :
                  throw(ArgumentError("unknown variable :$variable"))
    horizontal = [value(λ, φ) for λ in lons, φ in lats]
    mask = point_mask(grid, point)
    return [horizontal[i, j] * mask[i, j, k] for i in 1:grid.nx, j in 1:grid.ny, k in 1:grid.nz]
end

"""
    vortex_field(vortex, grid::CurvilinearCGrid, variable, rotation) -> Array (nx, ny, nz)

On a rotated grid: u, v are the components along the grid directions i, j
(rotated east and north), as written by NEMO on curvilinear grids.
"""
function vortex_field(vortex::AxisymmetricVortex, grid::CurvilinearCGrid, variable::Symbol, rotation)
    frame, r = rotation
    point = variable === :angdist ? :t : variable
    variable === :w && return zeros(grid.nx, grid.ny, grid.nz)
    variable in (:u, :v, :angdist) || throw(ArgumentError("unknown variable :$variable"))
    function value(λr, φr)
        p = matvec(frame.M, lonlat_to_xyz(λr, φr))
        variable === :angdist && return rad2deg(angular_distance(vortex.center, p))
        ei, ej = rotated_directions(frame, λr, φr)
        return dot3(velocity_vector(vortex, p), variable === :u ? ei : ej)
    end
    horizontal = [value(λ, φ) for λ in point_lons(r, point), φ in point_lats(r, point)]
    mask = point_mask(grid, point)
    return [horizontal[i, j] * mask[i, j, k] for i in 1:grid.nx, j in 1:grid.ny, k in 1:grid.nz]
end

vortex_field(vortex, grid::RegularLonLatCGrid, variable::Symbol, ::Nothing) =
    vortex_field(vortex, grid, variable)

# Global attributes: every parameter, so that output files are self-documenting.
function parameter_attributes(params)
    attributes = Dict{String, Any}()
    for (section, values) in params, (name, value) in values
        attributes["$(section).$(name)"] = value
    end
    attributes["title"] = "EnOCH analytic axisymmetric vortex"
    attributes["source"] = "Enoch.jl v$(ENOCH_VERSION), enoch vortex"
    attributes["comment"] = "Steady rotation about the vortex centre axis: v = s ω(α) R (c × p); " *
                            "see docs/src/test_cases.md"
    return attributes
end

# Split 1:nt into consecutive chunks of `per_file` records (0 = one chunk).
record_chunks(nt, per_file) =
    per_file == 0 ? [1:nt] : [n:min(n + per_file - 1, nt) for n in 1:per_file:nt]

"""
    generate_vortex(params; verbose=true) -> Vector{String}

Write mesh_mask, velocity and tracer files. Returns the paths written.
"""
function generate_vortex(params; verbose = true)
    grid, rotation = vortex_geometry(params)
    vortex = make_vortex(params, grid)
    out = params["output"]
    nt, dt = params["time"]["nt"], params["time"]["dt_s"]
    times = [(n - 1) * dt for n in 1:nt]
    time_origin = params["time"]["time_origin"]
    attributes = parameter_attributes(params)
    mkpath(out["directory"])
    file(name) = joinpath(out["directory"], "$(out["prefix"])_$(name).nc")

    paths = String[]
    push!(paths, write_nemo_mesh_mask(file("mesh_mask"), grid;
                                      attributes, overwrite = out["overwrite"]))

    rotated = rotation !== nothing
    variables = [(:u, "grid_U", "uo", "m s-1", rotated ? "velocity along grid i" : "eastward velocity"),
                 (:v, "grid_V", "vo", "m s-1", rotated ? "velocity along grid j" : "northward velocity"),
                 (:w, "grid_W", "wo", "m s-1", "upward vertical velocity"),
                 (:angdist, "grid_T", "angdist", "degree",
                  "angular distance to the vortex centre")]
    chunks = record_chunks(nt, out["records_per_file"])
    for (variable, grid_name, name, units, long_name) in variables
        point = variable === :angdist ? :t : variable
        field3d = vortex_field(vortex, grid, variable, rotation)
        for (n, records) in enumerate(chunks)
            suffix = length(chunks) == 1 ? grid_name : "$(grid_name)_$(lpad(n, 4, '0'))"
            field = repeat(field3d, 1, 1, 1, length(records))
            push!(paths, write_nemo_field(file(suffix), grid, point, name, field, times[records];
                                          units, long_name, time_origin, attributes,
                                          overwrite = out["overwrite"]))
        end
    end

    if verbose
        println("grid: $(grid.nx) × $(grid.ny) × $(grid.nz)$(rotated ? " (rotated)" : ""), $(nt) time records")
        φ = vortex.center_lat_deg
        for λ in (vortex.center_lon_deg + 1.0, vortex.center_lon_deg + 2.0)
            println("  at (lon, lat) = ($λ, $φ): speed = ",
                    round(speed(vortex, λ, φ); sigdigits = 6), " m/s, period = ",
                    round(rotation_period(vortex, λ, φ); sigdigits = 8), " s")
        end
        foreach(p -> println("wrote ", p), paths)
    end
    return paths
end
