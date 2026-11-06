# Rotated lon-lat grids: regular in rotated coordinates (λ', φ'), curvilinear
# in geographic coordinates. Used to validate curvilinear-grid advection
# against analytic solutions (exact scale factors and grid directions).
#
# Rotation: p_geo = M p_rot with M = Rz(λc) · Ry(−φc) · Rx(γ):
# the rotated origin (λ' = 0, φ' = 0) maps to the geographic point (λc, φc),
# and the rotated grid lines are tilted by γ about that point.
# Exact geometry on a sphere of radius R (Δλ', Δφ' in radians):
#   e1 = R cos φ' Δλ',  e2 = R Δφ';
# grid directions: i along the rotated east e'_λ, j along the rotated north e'_φ.

struct RotatedFrame
    M :: NTuple{3, NTuple{3, Float64}}     # rows of the rotation matrix
end

matvec(M, v) = (dot3(M[1], v), dot3(M[2], v), dot3(M[3], v))
matmul(A, B) = Tuple(Tuple(sum(A[i][k] * B[k][j] for k in 1:3) for j in 1:3) for i in 1:3)

"""
    RotatedFrame(center_lon_deg, center_lat_deg, tilt_deg)
"""
function RotatedFrame(center_lon_deg, center_lat_deg, tilt_deg)
    sa, ca = sincosd(center_lon_deg)
    sb, cb = sincosd(-center_lat_deg)
    sg, cg = sincosd(tilt_deg)
    Rz = ((ca, -sa, 0.0), (sa, ca, 0.0), (0.0, 0.0, 1.0))
    Ry = ((cb, 0.0, sb), (0.0, 1.0, 0.0), (-sb, 0.0, cb))
    Rx = ((1.0, 0.0, 0.0), (0.0, cg, -sg), (0.0, sg, cg))
    return RotatedFrame(matmul(matmul(Rz, Ry), Rx))
end

"""Geographic (lon, lat) of rotated coordinates (λ', φ')."""
rotated_to_geographic(F::RotatedFrame, λr, φr; lon_reference = 0.0) =
    xyz_to_lonlat(matvec(F.M, lonlat_to_xyz(λr, φr)); lon_reference)

"""Unit vectors of the grid directions i, j (geographic Cartesian) at (λ', φ')."""
function rotated_directions(F::RotatedFrame, λr, φr)
    e, n = east_north_basis(λr, φr)
    return matvec(F.M, e), matvec(F.M, n)
end

"""
    rotated_lonlat_cgrid(frame; lon_min_deg, lon_max_deg, lat_min_deg, lat_max_deg,
                         dlon_deg, dlat_deg, nz, depth_max_m,
                         earth_radius_m = DEFAULT_EARTH_RADIUS_M, land_border = true)
        -> CurvilinearCGrid

C-grid regular in the rotated coordinates of `frame` (ranges and spacings in
rotated degrees, T points as in RegularLonLatCGrid).
"""
function rotated_lonlat_cgrid(frame::RotatedFrame; lon_min_deg, lon_max_deg, lat_min_deg,
                              lat_max_deg, dlon_deg, dlat_deg, nz, depth_max_m,
                              earth_radius_m = DEFAULT_EARTH_RADIUS_M, land_border = true)
    # The regular grid in rotated coordinates gives the indices, masks and levels.
    r = RegularLonLatCGrid(; lon_min_deg, lon_max_deg, lat_min_deg, lat_max_deg, dlon_deg,
                             dlat_deg, nz, depth_max_m, earth_radius_m, land_border)
    lon_ref = rotated_to_geographic(frame, 0.0, 0.0)[1]
    geo(point) = begin
        ll = [rotated_to_geographic(frame, λ, φ; lon_reference = lon_ref)
              for λ in point_lons(r, point), φ in point_lats(r, point)]
        first.(ll), last.(ll)
    end
    (lt, pt), (lu, pu), (lv, pv), (lf, pf) = geo(:t), geo(:u), geo(:v), geo(:f)
    return CurvilinearCGrid(; lon = (t = lt, u = lu, v = lv, f = lf),
                              lat = (t = pt, u = pu, v = pv, f = pf),
                              e1 = (t = e1(r, :t), u = e1(r, :u), v = e1(r, :v), f = e1(r, :f)),
                              e2 = (t = e2(r, :t), u = e2(r, :u), v = e2(r, :v), f = e2(r, :f)),
                              depth_t_m = depth_t(r), depth_w_m = depth_w(r),
                              depth_bottom_m = r.depth_bottom_m, tmask = copy(r.tmask),
                              earth_radius_m)
end
