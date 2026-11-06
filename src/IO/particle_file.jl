# Standard particle file: initial conditions of one labelled particle set,
# written by `enoch seed`, read by `enoch advect`.
#
# NetCDF, one dimension `trajectory` (one entry per particle):
#   trajectory(trajectory)    Int64  particle id (cf_role = trajectory_id)
#   lon, lat(trajectory)      Float64 [degrees_east, degrees_north]
#   depth(trajectory)         Float64 [m], positive down
#   release_time(trajectory)  Float64, units "seconds since <time_origin>"
#   source(trajectory)        Int32  release site index (0 = undefined)
# Global attributes: label, seeding parameters.

"""
    write_particle_file(path, particles; label, time_origin, attributes = Dict(),
                        overwrite = false)

`particles` is a NamedTuple of vectors (lon, lat, depth, release_time, source).
"""
function write_particle_file(path, particles; label, time_origin,
                             attributes = Dict{String, Any}(), overwrite = false)
    n = length(particles.lon)
    all(length(getfield(particles, k)) == n for k in (:lat, :depth, :release_time, :source)) ||
        throw(DimensionMismatch("particle vectors have different lengths"))
    dir = dirname(path)
    isempty(dir) || mkpath(dir)
    check_writable(path, overwrite)
    NCDataset(path, "c") do ds
        defDim(ds, "trajectory", n)
        write_global_attributes!(ds, attributes)
        ds.attrib["label"] = label
        ds.attrib["title"] = "EnOCH initial particle set"
        defVar(ds, "trajectory", collect(Int64, 1:n), ("trajectory",);
               attrib = ["cf_role" => "trajectory_id", "long_name" => "particle id"])
        defVar(ds, "lon", Float64.(particles.lon), ("trajectory",);
               attrib = ["units" => "degrees_east", "standard_name" => "longitude"])
        defVar(ds, "lat", Float64.(particles.lat), ("trajectory",);
               attrib = ["units" => "degrees_north", "standard_name" => "latitude"])
        defVar(ds, "depth", Float64.(particles.depth), ("trajectory",);
               attrib = ["units" => "m", "positive" => "down", "standard_name" => "depth"])
        rt = defVar(ds, "release_time", Float64, ("trajectory",);
                    attrib = ["units" => "seconds since $time_origin", "long_name" => "release time"])
        rt.var[:] = Float64.(particles.release_time)        # raw seconds, no date conversion
        defVar(ds, "source", Int32.(particles.source), ("trajectory",);
               attrib = ["long_name" => "release site index (0 = undefined)"])
    end
    return path
end

"""
    read_particle_file(path) -> NamedTuple

Returns (id, lon, lat, depth, release_time, source, label, time_units).
"""
function read_particle_file(path)
    isfile(path) || throw(ArgumentError("particle file not found: $path"))
    NCDataset(path) do ds
        for name in ("trajectory", "lon", "lat", "depth", "release_time")
            haskey(ds, name) || throw(ArgumentError("$path: variable '$name' missing"))
        end
        source = haskey(ds, "source") ? Int.(ds["source"].var[:]) : zeros(Int, ds.dim["trajectory"])
        return (id = Int.(ds["trajectory"].var[:]), lon = Float64.(ds["lon"].var[:]),
                lat = Float64.(ds["lat"].var[:]), depth = Float64.(ds["depth"].var[:]),
                release_time = Float64.(ds["release_time"].var[:]), source = source,
                label = String(get(ds.attrib, "label", "")),
                time_units = String(ds["release_time"].attrib["units"]))
    end
end
