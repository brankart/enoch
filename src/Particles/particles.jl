# Particle set stored as a structure of arrays (one vector per attribute),
# the layout suited to threaded loops and, later, GPU kernels.
#
# Positions: longitude, latitude [deg], depth [m, positive downward].
# x, y: horizontal coordinates in which the grid advects particles (its
# "state"): longitude/latitude on regular lon-lat grids, fractional grid
# indices on curvilinear grids (see grid_state). Set at release; lon, lat are
# updated from x, y after every step.
# zs: vertical state: depth [m] on z-level grids, fractional s-level index on
# CROCO grids (see vertical_state); depth is updated from it after every step.
# Times: seconds since the time origin of the velocity fields.

# Particle status codes (Int8).
const NOT_RELEASED = Int8(0)
const ACTIVE = Int8(1)
const LOST_COAST = Int8(2)
const LOST_BOTTOM = Int8(3)
const LOST_OPEN_BOUNDARY = Int8(4)
const COMPLETED = Int8(5)          # tracked for the whole tracking duration, then stopped

const STATUS_NAMES = Dict(NOT_RELEASED => "not_released", ACTIVE => "active",
                          LOST_COAST => "lost_coast", LOST_BOTTOM => "lost_bottom",
                          LOST_OPEN_BOUNDARY => "lost_open_boundary", COMPLETED => "completed")

is_lost(status) = LOST_COAST <= status <= LOST_OPEN_BOUNDARY

struct Particles
    id :: Vector{Int}
    lon :: Vector{Float64}           # [deg]
    lat :: Vector{Float64}           # [deg]
    depth :: Vector{Float64}         # [m], positive downward
    x :: Vector{Float64}             # grid state coordinates (NaN before release)
    y :: Vector{Float64}
    zs :: Vector{Float64}            # vertical state coordinate (NaN before release)
    release_time :: Vector{Float64}  # [s]
    status :: Vector{Int8}
    time_lost :: Vector{Float64}     # [s], NaN while not lost
end

"""
    Particles(lon, lat, depth; release_time = 0.0, id = 1:length(lon), min_depth = 0.0)

Particle set with positions `lon`, `lat` [deg] and `depth` [m], depth ≥
`min_depth` (0: at or below mean sea level; on CROCO grids, where depth is
measured from z = 0 and the free surface can be above it, `-Inf`). All particles
start as `NOT_RELEASED`; they become `ACTIVE` when the simulation clock reaches
their `release_time` [s] (scalar or vector).
"""
function Particles(lon, lat, depth; release_time = 0.0, id = 1:length(lon), min_depth = 0.0)
    n = length(lon)
    length(lat) == n && length(depth) == n && length(id) == n ||
        throw(DimensionMismatch("lon, lat, depth and id must have the same length"))
    release = release_time isa Real ? fill(Float64(release_time), n) : collect(Float64, release_time)
    length(release) == n || throw(DimensionMismatch("release_time must have length $n"))
    all(isfinite, lon) && all(isfinite, lat) && all(isfinite, depth) && all(isfinite, release) ||
        throw(ArgumentError("particle positions and release times must be finite"))
    all(d -> d >= min_depth, depth) ||
        throw(ArgumentError(min_depth == 0 ? "depths must be ≥ 0 (positive downward)" :
                            "depths must be ≥ $min_depth (positive downward)"))
    return Particles(collect(Int, id), collect(Float64, lon), collect(Float64, lat),
                     collect(Float64, depth), fill(NaN, n), fill(NaN, n), fill(NaN, n), release,
                     fill(NOT_RELEASED, n), fill(NaN, n))
end

Base.length(p::Particles) = length(p.id)

"""Number of particles in each status, as a Dict name => count."""
status_counts(p::Particles) =
    Dict(name => count(==(code), p.status) for (code, name) in STATUS_NAMES)
