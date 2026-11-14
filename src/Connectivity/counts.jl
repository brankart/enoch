# Connectivity counts of one particle set (one member, one label).
#
# Source: the particles released in release bin b = 1..nb, i.e. with
#     T₀ + (b − 1) Δt_o ≤ σ (release − T₀) < T₀ + b Δt_o    (σ = ±1: run direction)
# where T₀ is the start of the run and Δt_o the release bin width.
# Destination d: a block of ocean cells at each level (block size) of
# src/Connectivity/cells.jl; first_arrival and occupancy exist per level.
# Delay bins a = 1..nd of width Δdt up to dt_max = nd Δdt: delay τ ∈
# ((a − 1) Δdt, a Δdt], with τ = 0 (the release cell) in bin 1.
#
# Counts (all are numbers of particles; fractions, cumulated values and
# confidence intervals are computed from them when needed):
#   first_arrival[d, b, a]  particles of bin b whose first arrival at d
#                           (first entry in one of its ocean cells) is in
#                           delay bin a
#   occupancy[d, b, a]      (option) particles of bin b in d at age a Δdt
#                           (observed positions; Δdt a multiple of the
#                           observation interval)
#   released[b]             particles of bin b (released during the run)
#   lost[b, a]              particles of bin b lost (coast, bottom, open
#                           boundary) with a loss delay in bin a
#   incomplete[b]           particles of bin b followed for less than dt_max
#                           without being lost (end of the run before dt_max):
#                           their later arrivals are missing
# Connectivity of a source window = Σ_b first_arrival / Σ_b released over
# the bins of the window; cumulated over delay bins: "reached before dt".
#
# First arrival per particle: the destinations already reached by the
# current particle are marked in `stamps[l]` (one integer per destination
# of level l);
# particles are processed one after the other within a task, so no set per
# particle is needed. Online, a set per particle in flight would replace
# the stamps (same counts).
#
# Accumulators: `ConnectivityCounts` holds the totals (dense arrays);
# `CountBuffer` records the increments of one task (array indices of the
# arrivals and occupancies, small per-bin arrays), added to the totals
# afterwards by `merge_counts!`. Memory of a buffer grows with the number of
# arrivals, not with the grid (threads, and later the online computation).

struct ConnectivityCounts
    first_arrival :: Vector{Array{Int32, 4}}       # per level: (nbx, nby, nw, nd)
    occupancy :: Union{Nothing, Vector{Array{Int32, 4}}}
    released :: Vector{Int64}                      # (nb)
    lost :: Matrix{Int64}                          # (nb, nd)
    incomplete :: Vector{Int64}                    # (nb)
    rejected :: Base.RefValue{Int}                 # segments not followed (implausible jumps)
    b0 :: Int                                      # first release bin of the window
    nw :: Int                                      # release bins in the window
end

"""
    ConnectivityCounts(cells, nb, nd; occupancy = false, window = 1:nb)

Totals for the levels of `cells` (DestinationCells), nb release bins and
nd delay bins. The arrays by destination (`first_arrival`, `occupancy`)
hold only the release bins of `window` (consecutive): bin b is at index
b − first(window) + 1. Particles of other bins are ignored by
`add_particle!` (they are counted with their own window: the release bins
are processed in groups, written as each group is complete).
"""
function ConnectivityCounts(cells::DestinationCells, nb, nd; occupancy = false, window = 1:nb)
    nw = length(window)
    new() = [zeros(Int32, l.nbx, l.nby, nw, nd) for l in cells.levels]
    return ConnectivityCounts(new(), occupancy ? new() : nothing,
                              zeros(Int64, nb), zeros(Int64, nb, nd), zeros(Int64, nb), Ref(0),
                              first(window), nw)
end

struct CountBuffer
    dims :: Vector{NTuple{4, Int}}         # per level: (nbx, nby, nw, nd) of the totals
    arrivals :: Vector{Vector{Int}}        # per level: linear indices of first_arrival increments
    occupied :: Vector{Vector{Int}}        # per level: linear indices of occupancy increments
    occupancy :: Bool
    released :: Vector{Int64}
    lost :: Matrix{Int64}
    incomplete :: Vector{Int64}
    rejected :: Base.RefValue{Int}
    b0 :: Int
    nw :: Int
end

function CountBuffer(cells::DestinationCells, nb, nd; occupancy = false, window = 1:nb)
    L, nw = length(cells.levels), length(window)
    return CountBuffer([(l.nbx, l.nby, nw, nd) for l in cells.levels], [Int[] for _ in 1:L],
                       [Int[] for _ in 1:L], occupancy, zeros(Int64, nb), zeros(Int64, nb, nd),
                       zeros(Int64, nb), Ref(0), first(window), nw)
end

"""Release bin b in the window of the accumulator?"""
@inline in_window(acc, b) = acc.b0 <= b < acc.b0 + acc.nw

"""Stamp arrays (one per level) for `add_particle!`."""
new_stamps(cells::DestinationCells) = [zeros(Int, l.nbx, l.nby) for l in cells.levels]

@inline linear_index4(d, I, J, b, a) = I + d[1] * ((J - 1) + d[2] * ((b - 1) + d[3] * (a - 1)))

@inline count_arrival!(acc::ConnectivityCounts, l, I, J, b, a) =
    (@inbounds acc.first_arrival[l][I, J, b, a] += Int32(1); nothing)
@inline count_arrival!(acc::CountBuffer, l, I, J, b, a) =
    (@inbounds push!(acc.arrivals[l], linear_index4(acc.dims[l], I, J, b, a)); nothing)
@inline count_occupancy!(acc::ConnectivityCounts, l, I, J, b, a) =
    (acc.occupancy === nothing || (@inbounds acc.occupancy[l][I, J, b, a] += Int32(1)); nothing)
@inline count_occupancy!(acc::CountBuffer, l, I, J, b, a) =
    (acc.occupancy && (@inbounds push!(acc.occupied[l], linear_index4(acc.dims[l], I, J, b, a))); nothing)
has_occupancy(acc::ConnectivityCounts) = acc.occupancy !== nothing
has_occupancy(acc::CountBuffer) = acc.occupancy

"""
    ConnectivityBins(t0, direction, release_bin_s, delay_bin_s, max_delay_s, nb)

Release and delay bins (see the top of the file).
"""
struct ConnectivityBins
    t0 :: Float64              # start of the run [s]
    sign :: Int                # +1 forward, −1 backward
    release_bin_s :: Float64
    delay_bin_s :: Float64
    max_delay_s :: Float64
    nb :: Int
    nd :: Int
end

function ConnectivityBins(t0, direction, release_bin_s, delay_bin_s, max_delay_s, nb)
    release_bin_s > 0 && delay_bin_s > 0 && max_delay_s > 0 ||
        throw(ArgumentError("release_bin_s, delay_bin_s and max_delay_s must be positive"))
    nd = round(Int, max_delay_s / delay_bin_s)
    nd >= 1 && abs(nd * delay_bin_s - max_delay_s) <= 1e-9 * max_delay_s ||
        throw(ArgumentError("max_delay_s must be a multiple of delay_bin_s"))
    direction in ("forward", "backward") || throw(ArgumentError("unknown direction $direction"))
    return ConnectivityBins(t0, direction == "forward" ? 1 : -1, release_bin_s, delay_bin_s,
                            max_delay_s, nb, nd)
end

"""Release bin of a release time (0 if outside 1..nb)."""
@inline function release_bin(b::ConnectivityBins, release)
    x = b.sign * (release - b.t0) / b.release_bin_s
    k = floor(Int, clamp(x + 1e-9, -1.0, b.nb + 1.0)) + 1   # tolerance: releases on the clock
    return 1 <= k <= b.nb ? k : 0
end

"""Delay bin of a delay τ ≥ 0 [s] (0 if beyond dt_max)."""
@inline function delay_bin(b::ConnectivityBins, τ)
    τ <= b.max_delay_s * (1 + 1e-12) || return 0
    return clamp(ceil(Int, τ / b.delay_bin_s - 1e-9), 1, b.nd)
end

"""
    ParticlePath(lon, lat, time, nobs, release, status, time_lost, lon_lost, lat_lost)

Observations of one particle (vectors over obs, NaN where absent) and its
fate, as stored in a trajectory file. `time` is a vector of observation
times, or `nothing`: observation k is then at release + (k − 1) Δ_obs
(signed output interval), as the trajectory writer defines it (the `time`
variable of the files holds exactly these values, so it need not be read).
Positions may be Float32 (as stored); they are converted when used.
"""
struct ParticlePath{V, T}
    lon :: V
    lat :: V
    time :: T
    release :: Float64
    status :: Int8
    time_lost :: Float64
    lon_lost :: Float64
    lat_lost :: Float64
end

"""Time of observation k of `p` (Δ: signed output interval [s])."""
@inline obs_time(p::ParticlePath{V, Nothing}, k, Δ) where {V} = p.release + (k - 1) * Δ
@inline obs_time(p::ParticlePath, k, Δ) = Float64(@inbounds p.time[k])

"""
    add_particle!(acc, stamps, id, cells, grid, bins, path; detection = "segments",
                  obs_interval_s, occupancy_every = 0, max_cells = 50, uv = nothing)

Add one particle to the accumulator `acc` (`ConnectivityCounts` or
`CountBuffer`). `stamps` (`new_stamps(cells)`) mark the destinations
already reached by the particle `id` (> 0, distinct for each particle
processed with these stamp arrays), at each level. Particles released
outside the window of release bins of `acc` are ignored. `uv`: the cell
coordinates of the observations (two vectors), when already computed.
"""
function add_particle!(acc, stamps, id, cells::DestinationCells, grid, bins::ConnectivityBins,
                       p::ParticlePath; detection = "segments", obs_interval_s, occupancy_every = 0,
                       max_cells = 50, uv = nothing)
    b = release_bin(bins, p.release)
    (b == 0 || p.status == NOT_RELEASED) && return acc
    in_window(acc, b) || return acc
    acc.released[b] += 1
    bw = b - acc.b0 + 1                      # index in the arrays by destination
    release = p.release
    # (Variables of the closure are not assigned elsewhere in this function:
    # otherwise Julia boxes them, and the counting allocates at every cell.)
    levels = cells.levels
    # Ocean cell (i, j) entered at time t: first arrival in its block at each level.
    reached = (i, j, t) -> begin
        ad = delay_bin(bins, abs(t - release))
        ad == 0 && return nothing
        for l in eachindex(levels)
            I, J = block_index(levels[l].block, i, j)
            st = stamps[l]
            @inbounds st[I, J] == id && continue
            @inbounds st[I, J] = id
            count_arrival!(acc, l, I, J, bw, ad)
        end
        return nothing
    end
    # Observations within the maximum delay.
    nobs = length(p.lon)
    kmax = min(nobs, floor(Int, bins.max_delay_s / abs(obs_interval_s) + 1e-9) + 1)
    occupancy = occupancy_every > 0 && has_occupancy(acc)
    cellwork = !isempty(levels)              # no cell destination: only released, lost, incomplete
    last = 0
    u0, v0, t0 = NaN, NaN, NaN
    for k in 1:kmax
        @inbounds lon, lat = Float64(p.lon[k]), Float64(p.lat[k])
        t = obs_time(p, k, obs_interval_s)
        (isfinite(lon) && isfinite(lat) && isfinite(t)) || break
        if !cellwork
            t0, last = t, k
            continue
        end
        u, v = uv === nothing ? cell_coordinates(grid, lon, lat) : (@inbounds (uv[1][k], uv[2][k]))
        if detection == "points" || k == 1
            ci, cj = ocean_cell(cells, u, v)
            ci > 0 && reached(ci, cj, t)
        else
            follow_segment!(reached, acc, cells, u0, v0, t0, u, v, t, max_cells)
        end
        if occupancy && k > 1 && (k - 1) % occupancy_every == 0
            ci, cj = ocean_cell(cells, u, v)
            ka = (k - 1) ÷ occupancy_every
            if ci > 0 && ka <= bins.nd
                for l in eachindex(levels)
                    I, J = block_index(levels[l].block, ci, cj)
                    count_occupancy!(acc, l, I, J, bw, ka)
                end
            end
        end
        u0, v0, t0, last = u, v, t, k
    end
    lost = is_lost(p.status) && isfinite(p.time_lost)
    if lost
        al = delay_bin(bins, abs(p.time_lost - release))
        al > 0 && (acc.lost[b, al] += 1)
        # Path from the last observation to the loss position (between observations).
        if cellwork && detection == "segments" && last > 0 && al > 0 && abs(p.time_lost - release) > abs(t0 - release)
            u, v = cell_coordinates(grid, p.lon_lost, p.lat_lost)
            follow_segment!(reached, acc, cells, u0, v0, t0, u, v, p.time_lost, max_cells)
        end
    end
    # Followed for less than dt_max without being lost (end of the run).
    if !lost && (last == 0 || abs(t0 - release) < bins.max_delay_s * (1 - 1e-12))
        acc.incomplete[b] += 1
    end
    return acc
end

function follow_segment!(reached, acc, cells, u0, v0, t0, u1, v1, t1, max_cells)
    ok = segment_cells(cells, u0, v0, u1, v1; max_cells) do I, J, s
        reached(I, J, t0 + s * (t1 - t0))
    end
    ok || (acc.rejected[] += 1)
    return ok
end

"""Add the increments recorded in `buffer` to the totals `counts`."""
function merge_counts!(dest::ConnectivityCounts, src::CountBuffer)
    for l in eachindex(dest.first_arrival)
        fa = dest.first_arrival[l]
        @inbounds for li in src.arrivals[l]
            fa[li] += Int32(1)
        end
        if dest.occupancy !== nothing
            occ = dest.occupancy[l]
            @inbounds for li in src.occupied[l]
                occ[li] += Int32(1)
            end
        end
    end
    dest.released .+= src.released
    dest.lost .+= src.lost
    dest.incomplete .+= src.incomplete
    dest.rejected[] += src.rejected[]
    return dest
end
