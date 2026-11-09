# Trajectory output in the CF "trajectory" layout (discrete sampling
# geometries, multidimensional array representation, CF 1.x §9 and H.4.1).
#
#   dimensions: trajectory (particles), obs (observations since the release)
#   trajectory(trajectory)            Int64, cf_role = "trajectory_id"
#   time(trajectory, obs)             Float64, "seconds since <origin>"
#   lon, lat, depth(trajectory, obs)  positions (Float64 or Float32)
#   <tracer>(trajectory, obs)         sampled tracer values (optional)
#   per trajectory: release_time, source, status (final, flag_values/meanings),
#                   time_lost, lon_lost, lat_lost, depth_lost
#   global attribute featureType = "trajectory"
#
# Observation k (1-based) of a particle is at time
#     release_time + (k - 1) obs_interval    (obs_interval signed: < 0 backward),
# so obs counts the output intervals since the release, the same for all
# particles; time(trajectory, obs) holds these times.
# An observation is written for a particle when it is active at that time,
# or was lost or completed exactly then (src/Fields/tracer_sampler.jl,
# is_written); otherwise time, positions and tracers are the fill value NaN
# (_FillValue = NaN). The position where a particle was lost is in
# lon_lost/lat_lost/depth_lost even when it falls between observations.
#
# Buffering (the buffer holds observations first_obs.. of particles
# first_col..):
# - one release time for all particles: blocks of `buffer_obs` observations
#   of all particles, written when full (all particles reach observation k
#   at the same step);
# - otherwise: whole trajectories of a window of consecutive particles,
#   written once `flush_done!` reports that all particles before a given
#   index have passed their last observation. With particles ordered by
#   release time, the window holds about the particles released during one
#   tracking duration (memory: up to about 2 × that number × nobs × the
#   bytes of the variables); otherwise it may grow to the whole set (warning
#   when it holds more than half of the particles and WINDOW_WARNING_BYTES).

mutable struct TrajectoryWriter{T <: AbstractFloat}
    ds :: NCDataset
    path :: String
    nobs :: Int
    obs_interval :: Float64        # [s], signed
    release_time :: Vector{Float64}
    by_obs :: Bool                 # buffer blocks of observations (one release time) or trajectories
    lon :: Matrix{T}               # buffer (observations, particles)
    lat :: Matrix{T}
    depth :: Matrix{T}
    tracer_names :: Vector{String}
    tracers :: Vector{Matrix{T}}   # buffers per tracer
    first_obs :: Int               # observation of buffer row 1
    first_col :: Int               # particle index of buffer column 1 (earlier ones are written)
    min_flush :: Int               # by trajectories: write at least this many at once
    warned :: Bool
end

const WINDOW_WARNING_BYTES = 4 * 2^30

"""
    open_trajectory_file(path, particles, nobs; obs_interval_s, source, time_units,
                         precision = "float64", attributes = Dict(), overwrite = false,
                         deflate_level = 0, tracers = []) -> TrajectoryWriter

`nobs` observations per particle, `obs_interval_s` [s] apart (signed: < 0 for
backward runs) from the release time. `tracers`: vector of
`name => attributes` (units, long_name, ...) of the tracer variables.
"""
function open_trajectory_file(path, p::Particles, nobs; obs_interval_s, source = zeros(Int, length(p)),
                              time_units, precision = "float64", attributes = Dict{String, Any}(),
                              overwrite = false, deflate_level = 0, buffer_obs = 16,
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
        ds.attrib["Conventions"] = "CF-1.8"
        ds.attrib["comment"] = "CF trajectory layout (multidimensional array representation); " *
                               "observation k of a particle is at release_time + (k - 1) * obs_interval_s"
        ds.attrib["obs_interval_s"] = Float64(obs_interval_s)
        ds.attrib["title"] = "EnOCH particle trajectories"

        defVar(ds, "trajectory", Int64.(p.id), ("trajectory",);
               attrib = ["cf_role" => "trajectory_id", "long_name" => "particle id"])
        by_obs = ntraj > 0 && all(==(p.release_time[1]), p.release_time)
        # Chunks: blocks of observations of many particles, or whole
        # trajectories (about 2^20 values).
        B = min(buffer_obs, nobs)
        cols = by_obs ? max(1, min(ntraj, 65536)) : clamp(2^20 ÷ nobs, 1, max(ntraj, 1))
        def2d(name, type, attrib) =
            defVar(ds, name, type, ("obs", "trajectory"); fillvalue = type(NaN),
                   chunksizes = [by_obs ? B : nobs, cols], deflatelevel = deflate_level, attrib)
        def2d("time", Float64, ["units" => time_units, "standard_name" => "time", "axis" => "T"])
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
            push!(meta, "coordinates" => "time lon lat depth")
            def2d(name, T, meta)
        end
        rt = defVar(ds, "release_time", Float64, ("trajectory",);
                    attrib = ["units" => time_units, "long_name" => "release time"])
        rt.var[:] = p.release_time
        defVar(ds, "source", Int32.(source), ("trajectory",);
               attrib = ["long_name" => "release site index (0 = undefined)"])

        rows, cap = by_obs ? (B, ntraj) : (nobs, min(ntraj, max(cols, 1024)))
        buffer() = fill(T(NaN), rows, cap)
        return TrajectoryWriter{T}(ds, String(path), nobs, Float64(obs_interval_s), copy(p.release_time),
                                   by_obs, buffer(), buffer(), buffer(), [String(first(tr)) for tr in tracers],
                                   [buffer() for _ in tracers], 1, 1, cols, false)
    catch
        close(ds)
        rethrow()
    end
end

buffer_columns(w::TrajectoryWriter) = size(w.lon, 2)

# Make room in the buffer for particle i.
function ensure_column!(w::TrajectoryWriter{T}, i) where {T}
    i >= w.first_col || throw(ArgumentError("particle $i of $(w.path) is already written"))
    need = i - w.first_col + 1
    cap = buffer_columns(w)
    need <= cap && return w
    newcap = min(max(cap + cap ÷ 2, need), length(w.release_time) - w.first_col + 1)
    grow(b) = (g = fill(T(NaN), w.nobs, newcap); copyto!(g, b); g)
    w.lon, w.lat, w.depth = grow(w.lon), grow(w.lat), grow(w.depth)
    w.tracers = [grow(b) for b in w.tracers]
    bytes = (3 + length(w.tracers)) * sizeof(T) * w.nobs * newcap
    if bytes > WINDOW_WARNING_BYTES && 2newcap > length(w.release_time) && !w.warned
        w.warned = true
        @warn "$(w.path): $(round(bytes / 2^30; digits = 1)) GiB of trajectories buffered in memory " *
              "(particles not ordered by release time, or no tracking duration: " *
              "set [advection] tracking_duration_s, or seed with release = \"uniform\")"
    end
    return w
end

"""
    record!(writer, particles, t, indices, k, tracer_values = ())

Store observation `k` (time `t` [s]) of the particles `indices`, and the
tracer values `tracer_values[m][j]` of particle `indices[j]` (one vector per
tracer).
"""
function record!(w::TrajectoryWriter{T}, p::Particles, t, indices, k, tracer_values = ()) where {T}
    length(tracer_values) == length(w.tracers) ||
        throw(ArgumentError("expected $(length(w.tracers)) tracer value vectors"))
    1 <= k <= w.nobs || throw(ArgumentError("observation $k not in 1:$(w.nobs) of $(w.path)"))
    isempty(indices) && return w
    w.by_obs || ensure_column!(w, maximum(indices))
    r = k - w.first_obs + 1
    1 <= r <= size(w.lon, 1) || throw(ArgumentError("observation $k of $(w.path) is already written"))
    c0 = w.first_col - 1
    @inbounds for i in indices
        written = is_written(p, i, t)
        c = i - c0
        w.lon[r, c] = written ? T(p.lon[i]) : T(NaN)
        w.lat[r, c] = written ? T(p.lat[i]) : T(NaN)
        w.depth[r, c] = written ? T(p.depth[i]) : T(NaN)
    end
    for (buffer, values) in zip(w.tracers, tracer_values)
        @inbounds for (j, i) in enumerate(indices)
            buffer[r, i - c0] = T(values[j])
        end
    end
    # Blocks of observations: written when the last row is filled (all
    # particles share the release time, so they are recorded together).
    w.by_obs && r == size(w.lon, 1) && with_netcdf_lock(() -> write_rows!(w))
    return w
end

"""
    flush_done!(writer, last_done)

Particles up to index `last_done` have all their observations: write them
when enough of them are buffered (in blocks of complete trajectories).
"""
function flush_done!(w::TrajectoryWriter, last_done)
    w.by_obs && return w
    m = last_done - w.first_col + 1
    m >= max(w.min_flush, buffer_columns(w) ÷ 4) || return w
    with_netcdf_lock(() -> write_columns!(w, m))
    return w
end

# Write buffer rows `rows` and columns `cols` (buffer indices) to the file.
function write_block!(w::TrajectoryWriter, rows, cols)
    (isempty(rows) || isempty(cols)) && return w
    obs = (w.first_obs - 1) .+ rows
    traj = (w.first_col - 1) .+ cols
    lon = view(w.lon, rows, cols)
    time = [isnan(lon[a, b]) ? NaN : w.release_time[traj[b]] + (obs[a] - 1) * w.obs_interval
            for a in eachindex(rows), b in eachindex(cols)]
    w.ds["time"].var[obs, traj] = time
    w.ds["lon"].var[obs, traj] = lon
    w.ds["lat"].var[obs, traj] = view(w.lat, rows, cols)
    w.ds["depth"].var[obs, traj] = view(w.depth, rows, cols)
    for (name, buffer) in zip(w.tracer_names, w.tracers)
        w.ds[name].var[obs, traj] = view(buffer, rows, cols)
    end
    return w
end

# Blocks of observations: write the filled rows and start the next block.
function write_rows!(w::TrajectoryWriter{T}) where {T}
    nr = min(size(w.lon, 1), w.nobs - w.first_obs + 1)
    nr <= 0 && return w
    write_block!(w, 1:nr, 1:size(w.lon, 2))
    for b in (w.lon, w.lat, w.depth, w.tracers...)
        fill!(b, T(NaN))
    end
    w.first_obs += nr
    return w
end

# Whole trajectories: write particles first_col:first_col+m-1 and shift the buffer.
function write_columns!(w::TrajectoryWriter{T}, m) where {T}
    m <= 0 && return w
    cap = buffer_columns(w)
    nb = min(m, cap)                       # columns beyond the buffer were never recorded (fill values)
    write_block!(w, 1:w.nobs, 1:nb)
    for b in (w.lon, w.lat, w.depth, w.tracers...)
        nb < cap && copyto!(b, 1, b, nb * w.nobs + 1, (cap - nb) * w.nobs)
        fill!(view(b, :, (cap - nb + 1):cap), T(NaN))
    end
    w.first_col += m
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
        w.by_obs ? write_rows!(w) : write_columns!(w, length(w.release_time) - w.first_col + 1)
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
