# Locating positions on the grid: fractional indices and linear weights.
#
# Regular lon-lat grid: the fractional (1-based) index of λ among points of a
# type whose offset is o (0 for T/V columns, 1/2 for U/F columns) is
#     x = (λ - λ_1) / Δλ + 1 - o,
# split into i0 = floor(x) and weight fx = x - i0 of point i0 + 1.
# Outside the range of points, the index is clamped to the nearest edge pair
# with fx ∈ {0, 1}: constant extrapolation. Particles never use extrapolated
# values for long: they are flagged as lost when they reach the outermost
# row of cells (see src/Advection/boundaries.jl); extrapolation only occurs
# in intermediate Runge-Kutta stages.

"""
    linear_index(x, n) -> (i0, f)

Split the fractional index `x` among points 1:n into (i0, f) with
1 ≤ i0 ≤ n - 1 and 0 ≤ f ≤ 1 (clamped outside). For n = 1: (1, 0).
"""
@inline function linear_index(x, n)
    n == 1 && return 1, 0.0
    x <= 1 && return 1, 0.0
    x >= n && return n - 1, 1.0
    i0 = unsafe_trunc(Int, x)          # x > 1 here, so trunc = floor
    return i0, x - i0
end

"""
    horizontal_index(grid, offset, lon, lat) -> (i0, fx, j0, fy)

Linear weights in the grid of points with index offsets `offset = (ox, oy)`.
"""
@inline function horizontal_index(g::RegularLonLatCGrid, offset, lon, lat)
    x = (lon - g.lon_min_deg) / g.dlon_deg + 1 - offset[1]
    y = (lat - g.lat_min_deg) / g.dlat_deg + 1 - offset[2]
    i0, fx = linear_index(x, g.nx)
    j0, fy = linear_index(y, g.ny)
    return i0, fx, j0, fy
end

"""
    vertical_index(levels, z) -> (k0, fz)

Linear weights between `levels` (increasing depths [m]) at depth `z`,
constant extrapolation above the first and below the last level.
"""
@inline function vertical_index(levels, z)
    n = length(levels)
    n == 1 && return 1, 0.0
    z <= levels[1] && return 1, 0.0
    z >= levels[n] && return n - 1, 1.0
    k0 = searchsortedlast(levels, z)
    return k0, (z - levels[k0]) / (levels[k0+1] - levels[k0])
end

"""
    tcell_index(grid, lon, lat, depth) -> (i, j, k)

Indices of the T cell containing the (finite) position. i, j may lie outside
1:nx, 1:ny (position outside the grid); k = nz + 1 below the bottom face.
Cell (i, j) spans λ_i ± Δλ/2, φ_j ± Δφ/2; cell k spans [W(k), W(k+1)).
"""
@inline function tcell_index(g::RegularLonLatCGrid, lon, lat, depth)
    # Clamping before conversion keeps far-away positions representable.
    i = floor(Int, clamp((lon - g.lon_min_deg) / g.dlon_deg + 0.5, -1.0, g.nx + 1.0)) + 1
    j = floor(Int, clamp((lat - g.lat_min_deg) / g.dlat_deg + 0.5, -1.0, g.ny + 1.0)) + 1
    k = depth >= g.depth_bottom_m ? g.nz + 1 : max(searchsortedlast(g.depth_w_m, depth), 1)
    return i, j, k
end
