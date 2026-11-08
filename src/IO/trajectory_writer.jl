# Trajectory output, based on the CF "trajectory" layout (discrete sampling
# geometries, multidimensional array representation), with one deliberate
# departure: all particles share the output times, so time is stored once,
# time(obs), instead of time(trajectory, obs) (smaller files; decided by the
# project owner, INSTRUCT5).
#
#   dimensions: trajectory (particles), obs (output times)
#   trajectory(trajectory)          Int64, cf_role = "trajectory_id"
#   time(obs)                       Float64, "seconds since <origin>"
#   lon, lat, depth(trajectory, obs) positions (Float64 or Float32)
#   <tracer>(trajectory, obs)        sampled tracer values (optional)
#   per trajectory: release_time, source, status (final, flag_values/meanings),
#                   time_lost, lon_lost, lat_lost, depth_lost
#   global attribute featureType = "trajectory"
#
# An observation is written for a particle when it is active at the output
# time, or when it was lost exactly at that time; otherwise the positions are
# the fill value NaN (_FillValue = NaN). The position where a particle was
# lost is in lon_lost/lat_lost/depth_lost even when it falls between output
# times.
# Observations are buffered in memory (`buffer_obs` output times) and written
# in blocks; the file is chunked accordingly.

mutable struct TrajectoryWriter{T <: AbstractFloat}
    ds :: NCDataset
    path :: String
    nobs :: Int
    lon :: Matrix{T}            # buffer (buffer_obs, ntraj)
    lat :: Matrix{T}
    depth :: Matrix{T}
    time :: Vector{Float64}     # buffer (buffer_obs)
    tracer_names :: Vector{String}
    tracers :: Vector{Matrix{T}}  # buffers (buffer_obs, ntraj) per tracer
    nbuffered :: Int
    first_obs :: Int            # obs index of the first buffered output
end

"""
    open_trajectory_file(path, particles, nobs; source, time_units, precision = "float64",
                         attributes = Dict(), overwrite = false, buffer_obs = 16,
                         deflate_level = 0, tracers = []) -> TrajectoryWriter

`tracers`: vector of `name => attributes` (units, long_name, ...) of the
tracer variables to write.
"""
function open_trajectory_file(path, p::Particles, nobs; source = zeros(Int, length(p)),
                              time_units, precision = "float64", attributes = Dict{String, Any}(),
                              overwrite = false, buffer_obs = 16, deflate_level = 0,
                              tracers = Pair{String, Dict{String, Any}}[])
    T = precision == "float64" ? Float64 : precision == "float32" ? Float32 :
        throw(ArgumentError("precision must be \"float64\" or \"float32\""))
    nobs >= 1 || throw(ArgumentError("nobs must be ≥ 1"))
    ntraj = length(p)
    dir = dirname(path)
    isempty(dir) || mkpath(dir)
    check_writable(path, overwrite)
    ds = NCDataset(path, "c")
    try
        defDim(ds, "trajectory", ntraj)
        defDim(ds, "obs", nobs)
        write_global_attributes!(ds, attributes)
        ds.attrib["featureType"] = "trajectory"
        ds.attrib["comment"] = "CF trajectory layout, except time(obs) shared by all trajectories"
        ds.attrib["title"] = "EnOCH particle trajectories"

        defVar(ds, "trajectory", Int64.(p.id), ("trajectory",);
               attrib = ["cf_role" => "trajectory_id", "long_name" => "particle id"])
        B = min(buffer_obs, nobs)
        chunks = [B, max(1, min(ntraj, 65536))]
        def2d(name, type, attrib) =
            defVar(ds, name, type, ("obs", "trajectory"); fillvalue = type(NaN),
                   chunksizes = chunks, deflatelevel = deflate_level, attrib)
        defVar(ds, "time", Float64, ("obs",); fillvalue = NaN,
               attrib = ["units" => time_units, "standard_name" => "time", "axis" => "T"])
        def2d("lon", T, ["units" => "degrees_east", "standard_name" => "longitude", "axis" => "X"])
        def2d("lat", T, ["units" => "degrees_north", "standard_name" => "latitude", "axis" => "Y"])
        def2d("depth", T, ["units" => "m", "positive" => "down", "standard_name" => "depth",
                           "axis" => "Z"])
        for (name, attrib) in tracers
            name in ("trajectory", "time", "lon", "lat", "depth", "release_time", "source",
                     "status", "time_lost", "lon_lost", "lat_lost", "depth_lost") &&
                throw(ArgumentError("tracer name '$name' clashes with a trajectory variable"))
            meta = [string(k) => v for (k, v) in attrib]
            push!(meta, "comment" => "sampled at the particle position (masked trilinear interpolation)")
            def2d(name, T, meta)
        end
        rt = defVar(ds, "release_time", Float64, ("trajectory",);
                    attrib = ["units" => time_units, "long_name" => "release time"])
        rt.var[:] = p.release_time
        defVar(ds, "source", Int32.(source), ("trajectory",);
               attrib = ["long_name" => "release site index (0 = undefined)"])

        nt = length(p)
        return TrajectoryWriter{T}(ds, String(path), nobs, fill(T(NaN), B, nt),
                                   fill(T(NaN), B, nt), fill(T(NaN), B, nt), fill(NaN, B),
                                   [String(first(tr)) for tr in tracers],
                                   [fill(T(NaN), B, nt) for _ in tracers], 0, 1)
    catch
        close(ds)
        rethrow()
    end
end

"""
    record!(writer, particles, t, tracer_values = ())

Store the positions at output time `t` [s] (written to the file in blocks),
and the tracer values `tracer_values[k][i]` (one vector per tracer).
"""
function record!(w::TrajectoryWriter{T}, p::Particles, t, tracer_values = ()) where {T}
    length(tracer_values) == length(w.tracers) ||
        throw(ArgumentError("expected $(length(w.tracers)) tracer value vectors"))
    w.first_obs + w.nbuffered <= w.nobs ||
        throw(ArgumentError("more outputs than the $(w.nobs) observations of $(w.path)"))
    row = w.nbuffered + 1
    @inbounds for i in eachindex(p.id)
        written = is_written(p, i, t)
        w.lon[row, i] = written ? T(p.lon[i]) : T(NaN)
        w.lat[row, i] = written ? T(p.lat[i]) : T(NaN)
        w.depth[row, i] = written ? T(p.depth[i]) : T(NaN)
    end
    for (k, values) in enumerate(tracer_values)
        buffer = w.tracers[k]
        @inbounds for i in eachindex(p.id)
            buffer[row, i] = T(values[i])
        end
    end
    w.time[row] = t
    w.nbuffered = row
    row == size(w.lon, 1) && flush_buffer!(w)
    return w
end

flush_buffer!(w::TrajectoryWriter) = with_netcdf_lock(() -> write_buffer!(w))

function write_buffer!(w::TrajectoryWriter)
    nb = w.nbuffered
    nb == 0 && return w
    obs = w.first_obs:(w.first_obs + nb - 1)
    w.ds["time"].var[obs] = view(w.time, 1:nb)
    w.ds["lon"].var[obs, :] = view(w.lon, 1:nb, :)
    w.ds["lat"].var[obs, :] = view(w.lat, 1:nb, :)
    w.ds["depth"].var[obs, :] = view(w.depth, 1:nb, :)
    for (name, buffer) in zip(w.tracer_names, w.tracers)
        w.ds[name].var[obs, :] = view(buffer, 1:nb, :)
    end
    w.first_obs += nb
    w.nbuffered = 0
    return w
end

"""
    close_trajectory_file!(writer, particles)

Write the remaining observations and the final per-trajectory variables.
"""
close_trajectory_file!(w::TrajectoryWriter, p::Particles) =
    with_netcdf_lock(() -> write_final!(w, p))

function write_final!(w::TrajectoryWriter, p::Particles)
    try
        flush_buffer!(w)
        ds = w.ds
        codes = sort!(collect(keys(STATUS_NAMES)))
        defVar(ds, "status", p.status, ("trajectory",);
               attrib = ["long_name" => "final particle status",
                         "flag_values" => codes,
                         "flag_meanings" => join([STATUS_NAMES[c] for c in codes], " ")])
        lost = is_lost.(p.status)
        tl = defVar(ds, "time_lost", Float64, ("trajectory",); fillvalue = NaN,
                    attrib = ["units" => ds["time"].attrib["units"],
                              "long_name" => "time at which the particle was lost"])
        tl.var[:] = p.time_lost
        for (name, values, units) in (("lon_lost", p.lon, "degrees_east"),
                                      ("lat_lost", p.lat, "degrees_north"),
                                      ("depth_lost", p.depth, "m"))
            v = defVar(ds, name, Float64, ("trajectory",); fillvalue = NaN,
                       attrib = ["units" => units, "long_name" => "position where the particle was lost"])
            v.var[:] = ifelse.(lost, values, NaN)
        end
    finally
        close(w.ds)
    end
    return w.path
end
