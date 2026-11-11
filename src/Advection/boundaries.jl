# Boundary behaviour of particles, applied after every complete time step
# (not in intermediate Runge-Kutta stages, which may extrapolate).
#
# Options (user parameters, [boundaries] section):
#   surface:        "auto"    "reflect" if vertical diffusion is used (Kv > 0),
#                             "clamp" otherwise                       (default)
#                   "clamp"   depth < 0 is set to 0
#                   "reflect" depth < 0 is replaced by -depth
#                   Particles are never lost at the surface.
#   coast:          "reflect" a step whose path enters a land column (land
#                             surface cell) is reflected on the first land
#                             face crossed (specular reflection, see
#                             reflect_coast)                          (default)
#                   "lost"    particle in a land T cell whose surface cell
#                             is also land (land column)
#   bottom:         "lost"    particle below the bottom of its water column, or
#                             in a land T cell of a column that is ocean at
#                             the surface (this includes lateral contact with
#                             a bathymetry step)                    (default)
#                   "reflect" depth z ≥ H (bottom of the water column at the
#                             particle position) is replaced by
#                             clamp(2H − z, 0, H⁻). When a particle moves
#                             laterally into a shallower column, this lifts
#                             it into that column (approximation: the
#                             particle follows the topography).
#   open_boundary:  "lost"    particle outside the grid (or at a non-finite
#                             position), or in an ocean T
#                             cell of the outermost row (i = 1, nx or
#                             j = 1, ny), where interpolation stencils end
# A lost particle keeps the position at which it was detected and the time
# of detection (end of the step); it is not advected any more.
# Contact is only detected at the end of each step: a particle could cross a
# land cell narrower than one step's displacement unnoticed (choose dt such
# that |u| dt is smaller than the grid spacing).

const SURFACE_OPTIONS = ("auto", "clamp", "reflect")
const BOTTOM_OPTIONS = ("lost", "reflect")
const COAST_OPTIONS = ("reflect", "lost")
const LOSS_OPTIONS = ("lost",)

# Stored as plain values (no Symbols), so that the conditions can be passed
# to GPU kernels. The open-boundary option has a single value ("lost") and
# is not stored.
const SURFACE_AUTO = Int8(0)
const SURFACE_CLAMP = Int8(1)
const SURFACE_REFLECT = Int8(2)
const SURFACE_CODES = Dict("auto" => SURFACE_AUTO, "clamp" => SURFACE_CLAMP, "reflect" => SURFACE_REFLECT)

struct BoundaryConditions
    surface :: Int8           # SURFACE_AUTO, SURFACE_CLAMP or SURFACE_REFLECT
    bottom_reflect :: Bool    # bottom = "reflect" (else "lost")
    coast_reflect :: Bool     # coast = "reflect" (else "lost")
end

"""
    BoundaryConditions(; surface = "auto", coast = "reflect", bottom = "lost",
                         open_boundary = "lost")
"""
function BoundaryConditions(; surface = "auto", coast = "reflect", bottom = "lost",
                              open_boundary = "lost")
    surface in SURFACE_OPTIONS ||
        throw(ArgumentError("surface boundary must be one of $SURFACE_OPTIONS"))
    bottom in BOTTOM_OPTIONS ||
        throw(ArgumentError("bottom boundary must be one of $BOTTOM_OPTIONS"))
    coast in COAST_OPTIONS || throw(ArgumentError("coast boundary must be one of $COAST_OPTIONS"))
    open_boundary in LOSS_OPTIONS ||
        throw(ArgumentError("open_boundary boundary must be one of $LOSS_OPTIONS"))
    return BoundaryConditions(SURFACE_CODES[surface], bottom == "reflect", coast == "reflect")
end

"""
    resolve_surface(bc, vertical_diffusion::Bool) -> BoundaryConditions

Replace surface = "auto" by "reflect" (vertical diffusion) or "clamp".
"""
function resolve_surface(bc::BoundaryConditions, vertical_diffusion::Bool)
    bc.surface == SURFACE_AUTO || return bc
    return BoundaryConditions(vertical_diffusion ? SURFACE_REFLECT : SURFACE_CLAMP, bc.bottom_reflect,
                              bc.coast_reflect)
end

# ---------------------------------------------------------------------------
# Reflection at the coast (coast = "reflect").
#
# Cell coordinates (u, v): T cell (i, j) is the unit square
# [i − 1/2, i + 1/2) × [j − 1/2, j + 1/2); u = (λ − λ_1)/Δλ + 1 on regular
# lon-lat grids, the grid state (fractional T indices) on curvilinear and
# CROCO grids. A land column is a T cell whose surface cell is land.
#
# The displacement of a step (or of a diffusion increment) goes from the
# start position, in an ocean column, to the end position, along the
# straight segment in (u, v). If the segment enters a land column, the part
# beyond the first land face crossed is mirrored across that face (specular
# reflection: the component normal to the face changes sign). The mirrored
# segment is checked again (corners, narrow passages), at most 4 times; if
# it still enters land, the particle stays at its start position for this
# step. Cells outside the grid are not land (open boundary).
# On curvilinear grids the mirror is taken in index space, i.e. normal to
# the grid line of the face (exact for orthogonal grids).

@inline state_to_cell(g::RegularLonLatCGrid, x, y) =
    ((x - g.lon_min_deg) / g.dlon_deg + 1, (y - g.lat_min_deg) / g.dlat_deg + 1)
@inline cell_to_state(g::RegularLonLatCGrid, u, v) =
    (g.lon_min_deg + (u - 1) * g.dlon_deg, g.lat_min_deg + (v - 1) * g.dlat_deg)
@inline state_to_cell(g::Union{CurvilinearCGrid, CrocoGrid}, x, y) = (x, y)
@inline cell_to_state(g::Union{CurvilinearCGrid, CrocoGrid}, u, v) = (u, v)

@inline land_column(g, i, j) = 1 <= i <= g.nx && 1 <= j <= g.ny && (@inbounds g.tmask[i, j, 1] == 0)

"""
    first_land_face(grid, u0, v0, u1, v1) -> (axis, face)

First face of a land column crossed by the segment (u0, v0) → (u1, v1) in
cell coordinates: axis 1 (face u = face) or 2 (face v = face); (0, 0.0) if
none. The start cell is not tested.
"""
@inline function first_land_face(g, u0, v0, u1, v1)
    (isfinite(u0) && isfinite(v0) && isfinite(u1) && isfinite(v1)) || return 0, 0.0
    x0, y0, x1, y1 = u0 + 0.5, v0 + 0.5, u1 + 0.5, v1 + 0.5          # cell i = floor(x)
    abs(x1 - x0) + abs(y1 - y0) > 1000 && return 0, 0.0              # far outside: open boundary
    i, j = floor(Int, x0), floor(Int, y0)
    n = abs(floor(Int, x1) - i) + abs(floor(Int, y1) - j)
    dx, dy = x1 - x0, y1 - y0
    si, sj = dx > 0 ? 1 : -1, dy > 0 ? 1 : -1
    tx = dx == 0 ? Inf : (dx > 0 ? (i + 1 - x0) : (x0 - i)) / abs(dx)
    ty = dy == 0 ? Inf : (dy > 0 ? (j + 1 - y0) : (y0 - j)) / abs(dy)
    ddx, ddy = dx == 0 ? Inf : 1 / abs(dx), dy == 0 ? Inf : 1 / abs(dy)
    for _ in 1:n
        if tx < ty
            i += si; tx += ddx
            land_column(g, i, j) && return 1, (si > 0 ? i - 0.5 : i + 0.5)
        else
            j += sj; ty += ddy
            land_column(g, i, j) && return 2, (sj > 0 ? j - 0.5 : j + 0.5)
        end
    end
    return 0, 0.0
end

"""
    reflect_coast(grid, x0, y0, x1, y1) -> (x, y)

End position, in grid state coordinates, of a displacement from (x0, y0)
(in an ocean column) to (x1, y1), reflected on the coast (see above).
"""
@inline function reflect_coast(g, x0, y0, x1, y1)
    u0, v0 = state_to_cell(g, x0, y0)
    u1, v1 = state_to_cell(g, x1, y1)
    for n in 1:5
        axis, face = first_land_face(g, u0, v0, u1, v1)
        # No land crossed: the end position unchanged (no round trip through
        # cell coordinates, so results away from the coast are bit-identical
        # to coast = "lost").
        axis == 0 && return n == 1 ? (x1, y1) : cell_to_state(g, u1, v1)
        if axis == 1
            u1 = 2face - u1
        else
            v1 = 2face - v1
        end
    end
    return x0, y0                       # still entering land: no displacement for this step
end

"""
    apply_surface(bc, depth, surface = 0.0) -> depth

Clamp or reflect at the surface located at depth `surface` (0 on z-level
grids, −ζ with a free surface).
"""
@inline apply_surface(bc::BoundaryConditions, depth, surface = 0.0) =
    depth >= surface ? depth : (bc.surface == SURFACE_REFLECT ? 2surface - depth : surface)

"""
    apply_bottom(bc, grid, x, y, depth) -> depth

Reflection at the bottom of the water column (bottom = "reflect"); no
change otherwise, or when the particle is outside the grid or in a land
column (it is then classified as lost).
"""
@inline function apply_bottom(bc::BoundaryConditions, g, x, y, depth)
    bc.bottom_reflect || return depth
    (isfinite(x) && isfinite(y) && isfinite(depth)) || return depth
    i, j, _ = tcell_index(g, x, y, 0.0)
    (1 <= i <= g.nx && 1 <= j <= g.ny) || return depth
    @inbounds g.tmask[i, j, 1] == 0 && return depth
    H = column_bottom(g, i, j)
    depth < H && return depth
    return clamp(2H - depth, 0.0, prevfloat(H))
end

"""
    classify_position(grid, lon, lat, depth) -> status

`ACTIVE`, `LOST_COAST`, `LOST_BOTTOM` or `LOST_OPEN_BOUNDARY` (see top of file).
"""
@inline classify_position(g, lon, lat, depth) =
    classify_state(g, grid_state(g, lon, lat)..., depth)

"""
    classify_state(grid, x, y, depth) -> status

Same as `classify_position` with grid state coordinates x, y.
"""
@inline function classify_state(g, x, y, depth)
    isfinite(x) && isfinite(y) && isfinite(depth) || return LOST_OPEN_BOUNDARY
    i, j, k = tcell_index(g, x, y, depth)
    (1 <= i <= g.nx && 1 <= j <= g.ny) || return LOST_OPEN_BOUNDARY
    @inbounds g.tmask[i, j, 1] == 0 && return LOST_COAST
    below_bottom(g, i, j, k, depth) && return LOST_BOTTOM
    (i == 1 || i == g.nx || j == 1 || j == g.ny) && return LOST_OPEN_BOUNDARY
    return ACTIVE
end
