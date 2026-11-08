# Boundary behaviour of particles, applied after every complete time step
# (not in intermediate Runge-Kutta stages, which may extrapolate).
#
# Options (user parameters, [boundaries] section):
#   surface:        "auto"    "reflect" if vertical diffusion is used (Kv > 0),
#                             "clamp" otherwise                       (default)
#                   "clamp"   depth < 0 is set to 0
#                   "reflect" depth < 0 is replaced by -depth
#                   Particles are never lost at the surface.
#   coast:          "lost"    particle in a land T cell whose surface cell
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
const LOSS_OPTIONS = ("lost",)

# Stored as plain values (no Symbols), so that the conditions can be passed
# to GPU kernels. The coast and open-boundary options have a single value
# ("lost") and are not stored.
const SURFACE_AUTO = Int8(0)
const SURFACE_CLAMP = Int8(1)
const SURFACE_REFLECT = Int8(2)
const SURFACE_CODES = Dict("auto" => SURFACE_AUTO, "clamp" => SURFACE_CLAMP, "reflect" => SURFACE_REFLECT)

struct BoundaryConditions
    surface :: Int8           # SURFACE_AUTO, SURFACE_CLAMP or SURFACE_REFLECT
    bottom_reflect :: Bool    # bottom = "reflect" (else "lost")
end

"""
    BoundaryConditions(; surface = "auto", coast = "lost", bottom = "lost",
                         open_boundary = "lost")
"""
function BoundaryConditions(; surface = "auto", coast = "lost", bottom = "lost",
                              open_boundary = "lost")
    surface in SURFACE_OPTIONS ||
        throw(ArgumentError("surface boundary must be one of $SURFACE_OPTIONS"))
    bottom in BOTTOM_OPTIONS ||
        throw(ArgumentError("bottom boundary must be one of $BOTTOM_OPTIONS"))
    for (name, value) in (("coast", coast), ("open_boundary", open_boundary))
        value in LOSS_OPTIONS || throw(ArgumentError("$name boundary must be one of $LOSS_OPTIONS"))
    end
    return BoundaryConditions(SURFACE_CODES[surface], bottom == "reflect")
end

"""
    resolve_surface(bc, vertical_diffusion::Bool) -> BoundaryConditions

Replace surface = "auto" by "reflect" (vertical diffusion) or "clamp".
"""
function resolve_surface(bc::BoundaryConditions, vertical_diffusion::Bool)
    bc.surface == SURFACE_AUTO || return bc
    return BoundaryConditions(vertical_diffusion ? SURFACE_REFLECT : SURFACE_CLAMP, bc.bottom_reflect)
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
