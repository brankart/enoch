# Regular longitude-latitude Arakawa C-grid with NEMO index conventions.
#
# Horizontal staggering (same indices (i, j) for all points of one cell):
#   T(i, j) at (λ_i,          φ_j)
#   U(i, j) at (λ_i + Δλ/2,   φ_j)          east face of T(i, j)
#   V(i, j) at (λ_i,          φ_j + Δφ/2)   north face of T(i, j)
#   F(i, j) at (λ_i + Δλ/2,   φ_j + Δφ/2)
# with λ_i = lon_min + (i - 1) Δλ and φ_j = lat_min + (j - 1) Δφ.
#
# Horizontal scale factors (exact for a regular lon-lat grid on a sphere of
# radius R, evaluated at the latitude of each point):
#   e1 = R cos(φ) Δλ,   e2 = R Δφ     (Δλ, Δφ in radians) [m]
#
# Vertical: k = 1 at the surface, depth positive downward [m], uniform layers
#   of thickness Δz = depth_max / nz:
#   W(k) at depth (k - 1) Δz   (top face of cell k),
#   T(k) at depth (k - 1/2) Δz.
#
# Masks (1 = ocean, 0 = land), following NEMO definitions:
#   umask(i,j,k) = tmask(i,j,k) tmask(i+1,j,k), 0 at i = nx;
#   vmask(i,j,k) = tmask(i,j,k) tmask(i,j+1,k), 0 at j = ny;
#   fmask(i,j,k) = product of the 4 surrounding tmask (no lateral slip
#   condition is encoded in fmask here).

struct RegularLonLatCGrid
    nx :: Int
    ny :: Int
    nz :: Int
    lon_min_deg :: Float64
    lat_min_deg :: Float64
    dlon_deg :: Float64
    dlat_deg :: Float64
    depth_max_m :: Float64
    earth_radius_m :: Float64
    land_border :: Bool
end

"""
    RegularLonLatCGrid(; lon_min_deg, lon_max_deg, lat_min_deg, lat_max_deg,
                         dlon_deg, dlat_deg, nz, depth_max_m,
                         earth_radius_m = DEFAULT_EARTH_RADIUS_M,
                         land_border = true)

Regular lon-lat C-grid whose T points span `[lon_min_deg, lon_max_deg]` ×
`[lat_min_deg, lat_max_deg]` with spacings `dlon_deg`, `dlat_deg`.
If `land_border`, the outermost row of T cells on each side is land, as in a
closed NEMO regional domain.
"""
function RegularLonLatCGrid(; lon_min_deg, lon_max_deg, lat_min_deg, lat_max_deg,
                              dlon_deg, dlat_deg, nz, depth_max_m,
                              earth_radius_m = DEFAULT_EARTH_RADIUS_M,
                              land_border = true)
    dlon_deg > 0 && dlat_deg > 0 || throw(ArgumentError("grid spacings must be positive"))
    nx = number_of_points(lon_min_deg, lon_max_deg, dlon_deg, "longitude")
    ny = number_of_points(lat_min_deg, lat_max_deg, dlat_deg, "latitude")
    lon_max_deg - lon_min_deg + dlon_deg <= 360 ||
        throw(ArgumentError("longitude range exceeds 360°"))
    # V and F points lie half a cell north of the northernmost T points.
    -90 < lat_min_deg && lat_max_deg + dlat_deg / 2 < 90 ||
        throw(ArgumentError("grid points must stay strictly between the poles"))
    nz >= 1 || throw(ArgumentError("nz must be ≥ 1"))
    depth_max_m > 0 || throw(ArgumentError("depth_max_m must be positive"))
    earth_radius_m > 0 || throw(ArgumentError("earth_radius_m must be positive"))
    min_points = land_border ? 3 : 2
    nx >= min_points && ny >= min_points ||
        throw(ArgumentError("grid needs at least $min_points points per direction"))
    return RegularLonLatCGrid(nx, ny, nz, lon_min_deg, lat_min_deg, dlon_deg, dlat_deg,
                              depth_max_m, earth_radius_m, land_border)
end

function number_of_points(xmin, xmax, dx, name)
    xmax > xmin || throw(ArgumentError("$name: max must be larger than min"))
    n = (xmax - xmin) / dx
    abs(n - round(n)) <= 1e-6 * max(1, n) ||
        throw(ArgumentError("$name range ($xmin to $xmax) is not a multiple of spacing $dx"))
    return Int(round(n)) + 1
end

"""
Offsets (in grid indices) of each point type relative to the T point.
"""
point_offset(point::Symbol) =
    point === :t ? (0.0, 0.0) :
    point === :u ? (0.5, 0.0) :
    point === :v ? (0.0, 0.5) :
    point === :f ? (0.5, 0.5) :
    throw(ArgumentError("unknown grid point type :$point (use :t, :u, :v, :f)"))

"""Longitudes [deg] of points of type `point` (vector of length nx)."""
point_lons(g::RegularLonLatCGrid, point::Symbol) =
    [g.lon_min_deg + (i - 1 + point_offset(point)[1]) * g.dlon_deg for i in 1:g.nx]

"""Latitudes [deg] of points of type `point` (vector of length ny)."""
point_lats(g::RegularLonLatCGrid, point::Symbol) =
    [g.lat_min_deg + (j - 1 + point_offset(point)[2]) * g.dlat_deg for j in 1:g.ny]

"""2D longitude array (nx, ny) of points of type `point` (NEMO `glam*`)."""
glam(g::RegularLonLatCGrid, point::Symbol) = repeat(point_lons(g, point), 1, g.ny)

"""2D latitude array (nx, ny) of points of type `point` (NEMO `gphi*`)."""
gphi(g::RegularLonLatCGrid, point::Symbol) = repeat(permutedims(point_lats(g, point)), g.nx, 1)

"""Zonal scale factor e1 [m] (nx, ny) at points of type `point`."""
e1(g::RegularLonLatCGrid, point::Symbol) =
    g.earth_radius_m .* cosd.(gphi(g, point)) .* deg2rad(g.dlon_deg)

"""Meridional scale factor e2 [m] (nx, ny) at points of type `point`."""
e2(g::RegularLonLatCGrid, point::Symbol) =
    fill(g.earth_radius_m * deg2rad(g.dlat_deg), g.nx, g.ny)

"""Layer thickness [m]."""
layer_thickness(g::RegularLonLatCGrid) = g.depth_max_m / g.nz

"""Depth [m] of T levels (NEMO `gdept_1d`)."""
depth_t(g::RegularLonLatCGrid) = [(k - 0.5) * layer_thickness(g) for k in 1:g.nz]

"""Depth [m] of W levels, top faces of T cells (NEMO `gdepw_1d`)."""
depth_w(g::RegularLonLatCGrid) = [(k - 1) * layer_thickness(g) for k in 1:g.nz]

"""Land-sea mask (nx, ny, nz) at T points, 1 = ocean."""
function tmask(g::RegularLonLatCGrid)
    mask = ones(Int8, g.nx, g.ny, g.nz)
    if g.land_border
        mask[1, :, :] .= 0
        mask[end, :, :] .= 0
        mask[:, 1, :] .= 0
        mask[:, end, :] .= 0
    end
    return mask
end

"""Land-sea mask at points of type `point` (see definitions at top of file)."""
function point_mask(g::RegularLonLatCGrid, point::Symbol)
    t = tmask(g)
    point === :t && return t
    m = zeros(Int8, size(t))
    nx, ny = g.nx, g.ny
    if point === :u
        @views m[1:nx-1, :, :] .= t[1:nx-1, :, :] .* t[2:nx, :, :]
    elseif point === :v
        @views m[:, 1:ny-1, :] .= t[:, 1:ny-1, :] .* t[:, 2:ny, :]
    elseif point === :f
        @views m[1:nx-1, 1:ny-1, :] .= t[1:nx-1, 1:ny-1, :] .* t[2:nx, 1:ny-1, :] .*
                                       t[1:nx-1, 2:ny, :] .* t[2:nx, 2:ny, :]
    else
        point_offset(point)  # throws for unknown types
    end
    return m
end
