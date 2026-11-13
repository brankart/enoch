# "masked_linear" interpolation of T-point fields (tracers):
# trilinear in (λ, φ, z) from T points on T levels (or on W levels for
# fields at W points, e.g. the vertical diffusivity), linear in time, using
# only ocean points (tmask = 1). The weights of the 8 surrounding points are
# those of trilinear interpolation, set to 0 on land and renormalised:
#     f = Σ_ocean w_k f_k / Σ_ocean w_k,
# so values stored on land (0 in NEMO output) never contaminate the result.
# If all points with non-zero weight are land, the result is NaN.
# Constant extrapolation outside the T points (as for velocities).
# Exact for fields linear in each direction when all 8 points are ocean.

@inline function masked_trilinear(data, slot, mask, i0, fx, j0, fy, k0, fz)
    nz = size(data, 3)
    k1 = min(k0 + 1, nz)
    num, den = 0.0, 0.0
    @inbounds for (k, wz) in ((k0, 1 - fz), (k1, fz)), (j, wy) in ((j0, 1 - fy), (j0 + 1, fy)),
                  (i, wx) in ((i0, 1 - fx), (i0 + 1, fx))
        w = wx * wy * wz
        (w == 0 || mask[i, j, k] == 0) && continue
        num += w * data[i, j, k, slot]
        den += w
    end
    return den > 0 ? num / den : NaN
end

"""
    interpolate_tracer(window, grid, lon, lat, depth, t, levels = grid.depth_t_m) -> value

Masked trilinear interpolation (see top of file) of the field held by
`window` at (lon, lat, depth, t): horizontally from the T points, vertically
from the levels `levels` (`grid.depth_t_m` for T points, `grid.depth_w_m` for
W points: level k is the top face of cell k, an ocean point where cell k is).
The records for `t` must be loaded.
"""
@inline function interpolate_tracer(window, g::CGrid, lon, lat, depth, t, levels = g.depth_t_m)
    i0, fx, j0, fy = horizontal_index(g, (0.0, 0.0), lon, lat)
    k0, fz = vertical_index(levels, depth)
    s0, s1, a = time_weights(window, t)
    f0 = masked_trilinear(window.data, s0, g.tmask, i0, fx, j0, fy, k0, fz)
    a == 0 && return f0
    return (1 - a) * f0 + a * masked_trilinear(window.data, s1, g.tmask, i0, fx, j0, fy, k0, fz)
end
