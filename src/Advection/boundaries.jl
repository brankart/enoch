# Boundary behaviour of particles, applied after every complete time step
# (not in intermediate Runge-Kutta stages, which may extrapolate).
#
# Options (user parameters, [boundaries] section):
#   surface:        "clamp"   depth < 0 is set to 0                  (default)
#                   "reflect" depth < 0 is replaced by -depth
#                   Particles are never lost at the surface.
#   coast:          "lost"    particle in a land T cell whose surface cell
#                             is also land (land column)
#   bottom:         "lost"    particle below the bottom face, or in a land T
#                             cell of a column that is ocean at the surface
#                             (this includes lateral contact with a
#                             bathymetry step)
#   open_boundary:  "lost"    particle outside the grid (or at a non-finite
#                             position), or in an ocean T
#                             cell of the outermost row (i = 1, nx or
#                             j = 1, ny), where interpolation stencils end
# A lost particle keeps the position at which it was detected and the time
# of detection (end of the step); it is not advected any more.
# Contact is only detected at the end of each step: a particle could cross a
# land cell narrower than one step's displacement unnoticed (choose dt such
# that |u| dt is smaller than the grid spacing).

const SURFACE_OPTIONS = ("clamp", "reflect")
const LOSS_OPTIONS = ("lost",)

struct BoundaryConditions
    surface :: Symbol
    coast :: Symbol
    bottom :: Symbol
    open_boundary :: Symbol
end

"""
    BoundaryConditions(; surface = "clamp", coast = "lost", bottom = "lost",
                         open_boundary = "lost")
"""
function BoundaryConditions(; surface = "clamp", coast = "lost", bottom = "lost",
                              open_boundary = "lost")
    surface in SURFACE_OPTIONS ||
        throw(ArgumentError("surface boundary must be one of $SURFACE_OPTIONS"))
    for (name, value) in (("coast", coast), ("bottom", bottom), ("open_boundary", open_boundary))
        value in LOSS_OPTIONS || throw(ArgumentError("$name boundary must be one of $LOSS_OPTIONS"))
    end
    return BoundaryConditions(Symbol(surface), Symbol(coast), Symbol(bottom), Symbol(open_boundary))
end

@inline apply_surface(bc::BoundaryConditions, depth) =
    depth >= 0 ? depth : (bc.surface === :clamp ? 0.0 : -depth)

"""
    classify_position(grid, lon, lat, depth) -> status

`ACTIVE`, `LOST_COAST`, `LOST_BOTTOM` or `LOST_OPEN_BOUNDARY` (see top of file).
"""
@inline function classify_position(g::RegularLonLatCGrid, lon, lat, depth)
    isfinite(lon) && isfinite(lat) && isfinite(depth) || return LOST_OPEN_BOUNDARY
    i, j, k = tcell_index(g, lon, lat, depth)
    (1 <= i <= g.nx && 1 <= j <= g.ny) || return LOST_OPEN_BOUNDARY
    k > g.nz && return LOST_BOTTOM
    @inbounds if g.tmask[i, j, k] == 0
        return g.tmask[i, j, 1] == 0 ? LOST_COAST : LOST_BOTTOM
    end
    (i == 1 || i == g.nx || j == 1 || j == g.ny) && return LOST_OPEN_BOUNDARY
    return ACTIVE
end
