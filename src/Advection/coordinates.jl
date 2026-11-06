# Equations of motion in spherical coordinates (longitude λ, latitude φ in
# degrees, depth z in metres, positive downward):
#
#   dλ/dt = (180/π) u / (R cos φ)
#   dφ/dt = (180/π) v / R
#   dz/dt = -w            (w positive upward)        in 3D mode
#   dz/dt = 0                                         in 2D mode
#
# with u, v, w [m s-1] interpolated at (λ, φ, z, t) and R the sphere radius
# [m]. The radius of the sphere is not corrected for depth (thin-shell
# approximation, consistent with the scale factors of the grid).
# Singular at the poles: grids must not include them.

@inline function lonlat_tendency(velocity, R, three_d::Bool, lon, lat, depth, t)
    u, v, w = velocity_at(velocity, lon, lat, depth, t)
    dlon = rad2deg(u / (R * cosd(lat)))
    dlat = rad2deg(v / R)
    ddepth = three_d ? -w : 0.0
    return (dlon, dlat, ddepth)
end

"""
    state_tendency(grid, velocity, three_d, x, y, depth, t) -> (dx/dt, dy/dt, dz/dt)

Time derivative of the grid state coordinates.
"""
@inline state_tendency(g::RegularLonLatCGrid, velocity, three_d::Bool, x, y, depth, t) =
    lonlat_tendency(velocity, g.earth_radius_m, three_d, x, y, depth, t)

# Curvilinear grids: index space. The gridded velocity already holds
# u / e1u and v / e2v (fractional indices per second), see GriddedVelocity.
@inline function state_tendency(g::CurvilinearCGrid, velocity::GriddedVelocity, three_d::Bool,
                                ξ, η, depth, t)
    dξ, dη, w = velocity_at(velocity, ξ, η, depth, t)
    return (dξ, dη, three_d ? -w : 0.0)
end

# Vertical state and physical depth. On z-level grids (regular and NEMO
# curvilinear) the vertical state is the depth itself and the surface is at
# depth 0; CROCO grids (s-coordinates) define their own methods.
@inline vertical_state(g::Union{RegularLonLatCGrid, CurvilinearCGrid}, velocity, x, y, depth, t) = depth
@inline physical_depth(g::Union{RegularLonLatCGrid, CurvilinearCGrid}, velocity, x, y, zs, t) = zs
@inline surface_depth(g::Union{RegularLonLatCGrid, CurvilinearCGrid}, velocity, x, y, t) = 0.0

"""Largest depth of the ocean on the grid [m] (bottom of the deepest column)."""
maximum_depth(g::Union{RegularLonLatCGrid, CurvilinearCGrid}) = g.depth_bottom_m
maximum_depth(g::CrocoGrid) = maximum(g.h[g.tmask[:, :, 1] .== 1]; init = 0.0)
