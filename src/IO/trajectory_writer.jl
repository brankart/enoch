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
# Buffering (buffers of (rows, particles), column c holding particle
# first_col + c - 1):
# - one release time for all particles: blocks of `buffer_obs` observations
#   of all particles, written when full (all particles reach observation k
#   at the same step);
# - otherwise: blocks of B = `buffer_obs ÷ 2` observations per particle
#   (block m holds observations mB + 1 .. mB + B, of the particle's own
#   release), in two halves of the buffer (block m in half m mod 2). A
#   completed block stays in the buffer until it is written, together with
#   the other completed blocks, as hyperslabs (block m, consecutive
#   particles); this happens at the latest when the particle starts block
#   m + 2 in the same half, i.e. about every B observations. The columns
#   follow a window of consecutive particles, which moves once `flush_done!`
#   reports that all particles before a given index have their last
#   observation. Memory: 2B rows × the particles in the window (about the
#   particles released during one tracking duration), independent of the
#   number of observations. The values written are the same in both modes;
#   only the chunk layout of the file differs.

mutable struct TrajectoryWriter{T <: AbstractFloat}
    ds :: NCDataset
    path :: String
    nobs :: Int
    obs_interval :: Float64        # [s], signed
    release_time :: Vector{Float64}
    by_obs :: Bool                 # blocks of observations of all particles (one release time) or per particle
    block_obs :: Int               # observations per block (B)
    lon :: Matrix{T}               # buffer (rows, particles)
    lat :: Matrix{T}
    depth :: Matrix{T}
    tracer_names :: Vector{String}
    tracers :: Vector{Matrix{T}}   # buffers per tracer
    first_obs :: Int               # by_obs: observation of buffer row 1
    first_col :: Int               # particle index of buffer column 1 (earlier ones are written)
    block :: Matrix{Int}           # per particle: block held in half h (2, columns), -1 = empty
    complete :: Matrix{Bool}       # per particle: the block of half h has its last observation
    npending :: Int                # number of complete blocks in the buffer
    min_flush :: Int               # per particle: move the window by at least this many particles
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
        # Chunks: the blocks of observations of the buffer, over many
        # particles (one release time; about 2^20 values), or over fewer
        # particles (2^16 values: a block of consecutive particles written
        # at once usually spans several chunks, and partial chunks stay small).
        buffer_obs >= 2 || throw(ArgumentError("buffer_obs must be ≥ 2"))
        B = by_obs ? min(buffer_obs, nobs) : min(buffer_obs ÷ 2, nobs)
        cols = by_obs ? max(1, min(ntraj, 65536)) : clamp(2^16 ÷ B, 1, max(ntraj, 1))
        def2d(name, type, attrib) =
            defVar(ds, name, type, ("obs", "trajectory"); fillvalue = type(NaN),
                   chunksizes = [B, cols], deflatelevel = deflate_level, attrib)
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

        rows, cap = by_obs ? (B, ntraj) : (2B, min(ntraj, 1024))
        buffer() = fill(T(NaN), rows, cap)
        ncap = by_obs ? 0 : cap
        return TrajectoryWriter{T}(ds, String(path), nobs, Float64(obs_interval_s), copy(p.release_time),
                                   by_obs, B, buffer(), buffer(), buffer(), [String(first(tr)) for tr in tracers],
                                   [buffer() for _ in tracers], 1, 1, fill(-1, 2, ncap), fill(false, 2, ncap),
                                   0, 1024, false)
    catch
        close(ds)
        rethrow()
    end
end

buffer_columns(w::TrajectoryWriter) = size(w.lon, 2)
buffers(w::TrajectoryWriter) = (w.lon, w.lat, w.depth, w.tracers...)

# Per particle: make room in the buffer for particle i.
function ensure_column!(w::TrajectoryWriter{T}, i) where {T}
    i >= w.first_col || throw(ArgumentError("particle $i of $(w.path) is already written"))
    need = i - w.first_col + 1
    cap = buffer_columns(w)
    need <= cap && return w
    newcap = min(max(cap + cap ÷ 2, need), length(w.release_time) - w.first_col + 1)
    grow(b, v) = (g = fill(v, size(b, 1), newcap); copyto!(g, b); g)
    w.lon, w.lat, w.depth = grow(w.lon, T(NaN)), grow(w.lat, T(NaN)), grow(w.depth, T(NaN))
    w.tracers = [grow(b, T(NaN)) for b in w.tracers]
    w.block, w.complete = grow(w.block, -1), grow(w.complete, false)
    bytes = sum(sizeof, buffers(w))
    if bytes > WINDOW_WARNING_BYTES && !w.warned
        w.warned = true
        @warn "$(w.path): $(round(bytes / 2^30; digits = 1)) GiB of trajectory blocks buffered in memory " *
              "(particles not ordered by release time, or no tracking duration: " *
              "set [advection] tracking_duration_s, or seed with release = \"uniform\")"
    end
    return w
end

"""
    record!(writer, particles, t, indices, k, tracer_values = ())

Store observation `k` (time `t` [s]) of the particles `indices`, and the
tracer values `tracer_values[m][j]` of particle `indices[j]` (one vector per
tracer). Observations of a particle are recorded in increasing order.
"""
function record!(w::TrajectoryWriter{T}, p::Particles, t, indices, k, tracer_values = ()) where {T}
    length(tracer_values) == length(w.tracers) ||
        throw(ArgumentError("expected $(length(w.tracers)) tracer value vectors"))
    1 <= k <= w.nobs || throw(ArgumentError("observation $k not in 1:$(w.nobs) of $(w.path)"))
    isempty(indices) && return w
    if w.by_obs
        r = k - w.first_obs + 1
        1 <= r <= size(w.lon, 1) || throw(ArgumentError("observation $k of $(w.path) is already written"))
    else
        ensure_column!(w, maximum(indices))
        minimum(indices) >= w.first_col ||
            throw(ArgumentError("particle $(minimum(indices)) of $(w.path) is already written"))
        B = w.block_obs
        m = (k - 1) ÷ B
        h = mod(m, 2) + 1
        r = (h - 1) * B + (k - 1) % B + 1
        last = (k - 1) % B == B - 1 || k == w.nobs
        make_room!(w, indices, h, m)
    end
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
    if w.by_obs
        # Blocks of observations: written when the last row is filled (all
        # particles share the release time, so they are recorded together).
        r == size(w.lon, 1) && with_netcdf_lock(() -> write_rows!(w))
    else
        @inbounds for i in indices
            c = i - c0
            w.block[h, c] = m
            if last && !w.complete[h, c]
                w.complete[h, c] = true
                w.npending += 1
            end
        end
    end
    return w
end

# Per particle: half h of the particles `indices` must be empty or hold
# block m. Otherwise write the complete blocks (all particles), then any
# earlier block still there (observations never recorded: fill values).
function make_room!(w::TrajectoryWriter, indices, h, m)
    c0 = w.first_col - 1
    busy(i) = (b = w.block[h, i - c0]; b >= 0 && b != m)
    any(busy, indices) || return w
    with_netcdf_lock() do
        write_blocks!(w, (hh, c) -> w.complete[hh, c])
        if any(busy, indices)
            mark = falses(buffer_columns(w))
            for i in indices
                mark[i - c0] = true
            end
            write_blocks!(w, (hh, c) -> hh == h && mark[c] && w.block[hh, c] != m)
        end
    end
    return w
end

"""
    flush_done!(writer, last_done)

Particles up to index `last_done` have all their observations: write the
complete blocks and move the buffer window when enough of them are done.
"""
function flush_done!(w::TrajectoryWriter, last_done)
    w.by_obs && return w
    n = last_done - w.first_col + 1
    n >= max(w.min_flush, buffer_columns(w) ÷ 4) || return w
    with_netcdf_lock(() -> shift_columns!(w, n))
    return w
end

# Write buffer rows `rows` (observations `obs`) of buffer columns `cols`.
function write_block!(w::TrajectoryWriter, rows, obs, cols)
    (isempty(rows) || isempty(cols)) && return w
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

# By observations: write the filled rows and start the next block.
function write_rows!(w::TrajectoryWriter{T}) where {T}
    nr = min(size(w.lon, 1), w.nobs - w.first_obs + 1)
    nr <= 0 && return w
    write_block!(w, 1:nr, (w.first_obs - 1) .+ (1:nr), 1:size(w.lon, 2))
    for b in buffers(w)
        fill!(b, T(NaN))
    end
    w.first_obs += nr
    return w
end

# Per particle: write the blocks of the halves (h, c) with select(h, c), as
# hyperslabs of consecutive particles holding the same block, and empty them.
function write_blocks!(w::TrajectoryWriter{T}, select) where {T}
    B, cap = w.block_obs, buffer_columns(w)
    for h in 1:2
        c = 1
        while c <= cap
            m = w.block[h, c]
            if m < 0 || !select(h, c)
                c += 1
                continue
            end
            c1 = c
            while c1 < cap && w.block[h, c1 + 1] == m && select(h, c1 + 1)
                c1 += 1
            end
            obs = (m * B + 1):min(m * B + B, w.nobs)
            rows = (h - 1) * B .+ (1:length(obs))
            write_block!(w, rows, obs, c:c1)
            for b in buffers(w)
                fill!(view(b, rows, c:c1), T(NaN))
            end
            for cc in c:c1
                w.npending -= w.complete[h, cc]
                w.block[h, cc] = -1
                w.complete[h, cc] = false
            end
            c = c1 + 1
        end
    end
    return w
end

# Per particle: write all blocks of particles first_col:first_col+n-1 (and
# the other complete blocks), then move the window past them.
function shift_columns!(w::TrajectoryWriter{T}, n) where {T}
    n <= 0 && return w
    cap = buffer_columns(w)
    nb = min(n, cap)                       # columns beyond the buffer were never recorded (fill values)
    write_blocks!(w, (h, c) -> c <= nb || w.complete[h, c])
    for b in (buffers(w)..., w.block, w.complete)
        R = size(b, 1)
        nb < cap && copyto!(b, 1, b, nb * R + 1, (cap - nb) * R)
    end
    for b in buffers(w)
        fill!(view(b, :, (cap - nb + 1):cap), T(NaN))
    end
    fill!(view(w.block, :, (cap - nb + 1):cap), -1)
    fill!(view(w.complete, :, (cap - nb + 1):cap), false)
    w.first_col += n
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
        w.by_obs ? write_rows!(w) : write_blocks!(w, (h, c) -> true)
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
