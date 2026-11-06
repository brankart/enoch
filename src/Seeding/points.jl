# Seeding methods with explicit positions.
#
# "points": positions listed in the parameter file ([points] section).
# "csv":    positions read from a text file, one particle per line:
#               lon_deg, lat_deg, depth_m, release_time_s
#           separated by commas and/or blanks; lines starting with '#' and a
#           non-numeric header line are ignored.
# `source` = 0 (no release site) for both methods. Explicit positions are
# not resampled: a particle on land is lost at release (recorded).

function seed_particles(::Val{:points}, params, rng; grid = nothing)
    p = params["points"]
    n = length(p["lon_deg"])
    all(length(p[k]) == n for k in ("lat_deg", "depth_m", "release_time_s")) ||
        throw(ArgumentError("[points] lon_deg, lat_deg, depth_m, release_time_s must have the same length"))
    n > 0 || throw(ArgumentError("[points] no particle given"))
    return (lon = copy(p["lon_deg"]), lat = copy(p["lat_deg"]), depth = copy(p["depth_m"]),
            release_time = copy(p["release_time_s"]), source = zeros(Int, n))
end

function seed_particles(::Val{:csv}, params, rng; grid = nothing)
    path = params["csv"]["file"]
    isfile(path) || throw(ArgumentError("[csv] file not found: $path"))
    rows = Vector{Float64}[]
    first_data_line = true
    for (number, line) in enumerate(eachline(path))
        stripped = strip(line)
        (isempty(stripped) || startswith(stripped, "#")) && continue
        values = tryparse.(Float64, split(stripped, r"[,\s]+"; keepempty = false))
        is_header = first_data_line && any(isnothing, values)
        first_data_line = false
        is_header && continue
        any(isnothing, values) && throw(ArgumentError("$path, line $number: non-numeric value"))
        length(values) == 4 ||
            throw(ArgumentError("$path, line $number: expected 4 columns (lon, lat, depth, release_time)"))
        push!(rows, values)
    end
    isempty(rows) && throw(ArgumentError("$path: no particle found"))
    column(k) = [r[k] for r in rows]
    return (lon = column(1), lat = column(2), depth = column(3), release_time = column(4),
            source = zeros(Int, length(rows)))
end

const POINTS_SPECS = [
    ParameterSpec("lon_deg", Vector{Float64}, Float64[]; units = "deg", description = "longitudes"),
    ParameterSpec("lat_deg", Vector{Float64}, Float64[]; units = "deg", bounds = (-90, 90),
                  description = "latitudes"),
    ParameterSpec("depth_m", Vector{Float64}, Float64[]; units = "m", bounds = (0, 1e5),
                  description = "depths (positive downward)"),
    ParameterSpec("release_time_s", Vector{Float64}, Float64[]; units = "s",
                  description = "release times, in seconds since time_origin"),
]

const CSV_SPECS = [
    ParameterSpec("file", String, "particles.csv";
                  description = "text file with columns lon_deg, lat_deg, depth_m, release_time_s"),
]
