# Destinations of the connectivity diagnostic: disjoint cells.
#
# A destination is a block of n × n model T cells (n = cell_block; n = 1:
# the model cells). Model T cell (i, j) is the unit square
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

struct DestinationCells
    nx :: Int                      # model T cells
    ny :: Int
    block :: Int                   # n: cells per block side
    nbx :: Int                     # destinations (blocks)
    nby :: Int
    ocean :: Matrix{Bool}          # (nx, ny) surface ocean cells
    lon :: Matrix{Float64}         # (nbx, nby) mean longitude of the T points of the block
    lat :: Matrix{Float64}
    ocean_cells :: Matrix{Int32}   # (nbx, nby) number of ocean cells in the block
end

"""
    DestinationCells(grid; block = 1)

Destination blocks of `block` × `block` T cells of `grid`.
"""
function DestinationCells(grid::CGrid; block = 1)
    block >= 1 || throw(ArgumentError("cell_block must be ≥ 1"))
    lon, lat = tpoint_lonlat(grid)
    nx, ny = size(lon)
    ocean = grid.tmask[:, :, 1] .== 1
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
    return DestinationCells(nx, ny, block, nbx, nby, ocean, blon ./ count, blat ./ count, nocean)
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
    destination(cells, u, v) -> (I, J) or (0, 0)

Destination block of the position (u, v); (0, 0) outside the grid or in a
land cell.
"""
@inline function destination(c::DestinationCells, u, v)
    (isfinite(u) && isfinite(v)) || return 0, 0
    i, j = floor(Int, clamp(u + 0.5, -1.0, c.nx + 2.0)), floor(Int, clamp(v + 0.5, -1.0, c.ny + 2.0))
    return cell_destination(c, i, j)
end

@inline function cell_destination(c::DestinationCells, i, j)
    (1 <= i <= c.nx && 1 <= j <= c.ny) || return 0, 0
    @inbounds c.ocean[i, j] || return 0, 0
    return block_index(c.block, i, j)
end

"""
    segment_cells(f, cells, u0, v0, u1, v1; max_cells) -> Bool

Call `f(I, J, s)` for each ocean cell crossed by the segment (u0, v0) →
(u1, v1), in order, with the destination block (I, J) of the cell and the
fraction s ∈ [0, 1] of the segment at which the cell is entered (0 for the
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
    I, J = cell_destination(c, i, j)
    I > 0 && f(I, J, 0.0)
    for _ in 1:n
        if tx < ty
            i += si; s = tx; tx += ddx
        else
            j += sj; s = ty; ty += ddy
        end
        I, J = cell_destination(c, i, j)
        I > 0 && f(I, J, clamp(s, 0.0, 1.0))
    end
    return true
end
