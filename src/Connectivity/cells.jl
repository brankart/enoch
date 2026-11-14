# Destinations of the connectivity diagnostic: disjoint cells.
#
# A destination is a block of n × n model T cells (n = 1: the model cells).
# Several block sizes (levels, `cell_block = [1, 3, ...]`) are counted in
# one pass: the path is followed once at model-cell resolution, and each
# ocean cell crossed is mapped to its block at every level. First arrival
# in a block is therefore exact at every level (it cannot be obtained by
# adding the counts of its cells afterwards: a particle crossing several
# cells of the block would be counted several times).
# Model T cell (i, j) is the unit square
# [i − 1/2, i + 1/2) × [j − 1/2, j + 1/2) in fractional T-point indices
# (u, v): u = (λ − λ_1)/Δλ + 1 on regular lon-lat grids, the inverse of the
# bilinear map of the T points (`locate`) on curvilinear and CROCO grids.
# Block (I, J) holds the cells i = (I − 1) n + 1 .. I n (same for j).
# Only ocean cells (surface tmask = 1) count: a particle reaches a block
# when it enters one of its ocean cells.
#
# Path between two observations: straight segment in (u, v), at uniform
# speed in time (the observation times are its ends). The cells crossed
# are enumerated in order with their entry time (grid traversal of
# Amanatides & Woo, 1987). Straight in index space is the natural
# assumption on curvilinear grids; over one output interval (e.g. 1 day,
# about 1.5 cells on the SWIO grid) the difference from a great circle is
# far below a cell.
# The same functions serve the online computation (positions of the time
# steps, already in index space on curvilinear and CROCO grids).

"""Destinations of one block size."""
struct DestinationLevel
    block :: Int                   # n: cells per block side
    nbx :: Int                     # destinations (blocks)
    nby :: Int
    lon :: Matrix{Float64}         # (nbx, nby) mean longitude of the T points of the block
    lat :: Matrix{Float64}
    ocean_cells :: Matrix{Int32}   # (nbx, nby) number of ocean cells in the block
end

struct DestinationCells
    nx :: Int                      # model T cells
    ny :: Int
    ocean :: Matrix{Bool}          # (nx, ny) surface ocean cells
    levels :: Vector{DestinationLevel}
end

"""
    DestinationCells(grid; blocks = [1])

Destinations of `grid`: blocks of n × n T cells for each n of `blocks`
(distinct, ≥ 1).
"""
function DestinationCells(grid::CGrid; blocks = [1])
    isempty(blocks) && throw(ArgumentError("cell_block is empty"))
    all(>=(1), blocks) || throw(ArgumentError("cell_block values must be ≥ 1"))
    allunique(blocks) || throw(ArgumentError("cell_block values must be distinct"))
    lon, lat = tpoint_lonlat(grid)
    nx, ny = size(lon)
    ocean = grid.tmask[:, :, 1] .== 1
    levels = map(blocks) do block
        nbx, nby = cld(nx, block), cld(ny, block)
        blon, blat = zeros(nbx, nby), zeros(nbx, nby)
        count, nocean = zeros(Int, nbx, nby), zeros(Int32, nbx, nby)
        for j in 1:ny, i in 1:nx
            I, J = block_index(block, i, j)
            blon[I, J] += lon[i, j]
            blat[I, J] += lat[i, j]
            count[I, J] += 1
            nocean[I, J] += ocean[i, j]
        end
        DestinationLevel(block, nbx, nby, blon ./ count, blat ./ count, nocean)
    end
    return DestinationCells(nx, ny, ocean, levels)
end

@inline block_index(block, i, j) = (div(i - 1, block) + 1, div(j - 1, block) + 1)

# Longitudes and latitudes of the T points (nx, ny).
function tpoint_lonlat(g::RegularLonLatCGrid)
    lon = [g.lon_min_deg + (i - 1) * g.dlon_deg for i in 1:g.nx, j in 1:g.ny]
    lat = [g.lat_min_deg + (j - 1) * g.dlat_deg for i in 1:g.nx, j in 1:g.ny]
    return lon, lat
end
tpoint_lonlat(g::CurvilinearCGrid) = (Array(g.lon.t), Array(g.lat.t))
tpoint_lonlat(g::CrocoGrid) = tpoint_lonlat(g.horizontal)

"""
    cell_coordinates(grid, lon, lat) -> (u, v)

Fractional T-point indices of a position (T cell (i, j) = unit square
around (i, j)).
"""
@inline cell_coordinates(g::RegularLonLatCGrid, lon, lat) =
    ((lon - g.lon_min_deg) / g.dlon_deg + 1, (lat - g.lat_min_deg) / g.dlat_deg + 1)
@inline cell_coordinates(g::CurvilinearCGrid, lon, lat) = locate(g, lon, lat)
@inline cell_coordinates(g::CrocoGrid, lon, lat) = locate(g.horizontal, lon, lat)

"""
    state_cell_coordinates(grid, x, y) -> (u, v)

Same, from the grid state of the advection (online use): lon/lat on
regular grids, already fractional indices on curvilinear and CROCO grids.
"""
@inline state_cell_coordinates(g::RegularLonLatCGrid, x, y) = cell_coordinates(g, x, y)
@inline state_cell_coordinates(g::Union{CurvilinearCGrid, CrocoGrid}, x, y) = (x, y)

"""
    ocean_cell(cells, u, v) -> (i, j) or (0, 0)

Model cell of the position (u, v); (0, 0) outside the grid or in a land
cell. Its destination at a level is `block_index(level.block, i, j)`.
"""
@inline function ocean_cell(c::DestinationCells, u, v)
    (isfinite(u) && isfinite(v)) || return 0, 0
    i, j = floor(Int, clamp(u + 0.5, -1.0, c.nx + 2.0)), floor(Int, clamp(v + 0.5, -1.0, c.ny + 2.0))
    return checked_ocean_cell(c, i, j)
end

@inline function checked_ocean_cell(c::DestinationCells, i, j)
    (1 <= i <= c.nx && 1 <= j <= c.ny) || return 0, 0
    @inbounds c.ocean[i, j] || return 0, 0
    return i, j
end

"""Destination block of position (u, v) at level `l` ((0, 0) if none)."""
@inline function destination(c::DestinationCells, u, v, l = 1)
    i, j = ocean_cell(c, u, v)
    i == 0 && return 0, 0
    return block_index(c.levels[l].block, i, j)
end

"""
    segment_cells(f, cells, u0, v0, u1, v1; max_cells) -> Bool

Call `f(i, j, s)` for each ocean model cell (i, j) crossed by the segment
(u0, v0) → (u1, v1), in order, with the fraction s ∈ [0, 1] of the segment
at which the cell is entered (0 for the
cell of the start point). A segment crossing more than `max_cells` cell
boundaries is not followed (implausible jump: corrupted input); the
function then returns false.
"""
function segment_cells(f, c::DestinationCells, u0, v0, u1, v1; max_cells = 50)
    (isfinite(u0) && isfinite(v0) && isfinite(u1) && isfinite(v1)) || return false
    x0, y0, x1, y1 = u0 + 0.5, v0 + 0.5, u1 + 0.5, v1 + 0.5        # cell i = floor(x)
    abs(x1 - x0) + abs(y1 - y0) > max_cells + 2 && return false
    i, j = floor(Int, x0), floor(Int, y0)
    iend, jend = floor(Int, x1), floor(Int, y1)
    n = abs(iend - i) + abs(jend - j)
    n > max_cells && return false
    dx, dy = x1 - x0, y1 - y0
    si, sj = dx > 0 ? 1 : -1, dy > 0 ? 1 : -1
    # Fraction of the segment at the next vertical (x) and horizontal (y) cell edge.
    tx = dx == 0 ? Inf : (dx > 0 ? (i + 1 - x0) : (x0 - i)) / abs(dx)
    ty = dy == 0 ? Inf : (dy > 0 ? (j + 1 - y0) : (y0 - j)) / abs(dy)
    ddx, ddy = dx == 0 ? Inf : 1 / abs(dx), dy == 0 ? Inf : 1 / abs(dy)
    ci, cj = checked_ocean_cell(c, i, j)
    ci > 0 && f(ci, cj, 0.0)
    for _ in 1:n
        if tx < ty
            i += si; s = tx; tx += ddx
        else
            j += sj; s = ty; ty += ddy
        end
        ci, cj = checked_ocean_cell(c, i, j)
        ci > 0 && f(ci, cj, clamp(s, 0.0, 1.0))
    end
    return true
end

"""Cell (i, j) and the fractions [s_in, s_out] of a segment inside it (`segment_pieces!`)."""
const CellPiece = Tuple{Int, Int, Float64, Float64}

"""
    segment_jump(u0, v0, u1, v1, max_cells) -> Bool

True if the segment crosses more than `max_cells` cell boundaries (or has a
non-finite end): an implausible jump that `segment_cells` does not follow.
"""
@inline function segment_jump(u0, v0, u1, v1, max_cells)
    (isfinite(u0) && isfinite(v0) && isfinite(u1) && isfinite(v1)) || return true
    x0, y0, x1, y1 = u0 + 0.5, v0 + 0.5, u1 + 0.5, v1 + 0.5
    abs(x1 - x0) + abs(y1 - y0) > max_cells + 2 && return true
    return abs(floor(Int, x1) - floor(Int, x0)) + abs(floor(Int, y1) - floor(Int, y0)) > max_cells
end

"""
    segment_pieces!(pieces, u0, v0, u1, v1) -> pieces   (pieces::Vector{CellPiece})

All model cells crossed by the segment (u0, v0) → (u1, v1), in order, as
`(i, j, s_in, s_out)`: cell (i, j) (possibly land or outside the grid: check
with `checked_ocean_cell`) holds the segment for s ∈ [s_in, s_out]. Same
traversal as `segment_cells`; a zero-length segment gives one piece [0, 1].
The caller checks `segment_jump` first.
"""
function segment_pieces!(pieces::Vector{CellPiece}, u0, v0, u1, v1)
    empty!(pieces)
    x0, y0, x1, y1 = u0 + 0.5, v0 + 0.5, u1 + 0.5, v1 + 0.5
    i, j = floor(Int, x0), floor(Int, y0)
    n = abs(floor(Int, x1) - i) + abs(floor(Int, y1) - j)
    dx, dy = x1 - x0, y1 - y0
    si, sj = dx > 0 ? 1 : -1, dy > 0 ? 1 : -1
    tx = dx == 0 ? Inf : (dx > 0 ? (i + 1 - x0) : (x0 - i)) / abs(dx)
    ty = dy == 0 ? Inf : (dy > 0 ? (j + 1 - y0) : (y0 - j)) / abs(dy)
    ddx, ddy = dx == 0 ? Inf : 1 / abs(dx), dy == 0 ? Inf : 1 / abs(dy)
    s_in = 0.0
    for _ in 1:n
        if tx < ty
            s = tx; ni, nj = i + si, j; tx += ddx
        else
            s = ty; ni, nj = i, j + sj; ty += ddy
        end
        s = clamp(s, s_in, 1.0)
        push!(pieces, (i, j, s_in, s))
        i, j, s_in = ni, nj, s
    end
    push!(pieces, (i, j, s_in, 1.0))
    return pieces
end
