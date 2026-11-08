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
# Vertical (z-levels, full cells): k = 1 at the surface, depth positive
#   downward [m]. W(k) is the top face of cell k (W(1) at depth 0), T(k) is
#   inside cell k, the bottom face of cell nz is at depth_bottom_m.
#   The keyword constructor builds uniform layers of thickness Δz = depth_max / nz:
#   W(k) at (k - 1) Δz, T(k) at (k - 1/2) Δz.
#
# Masks (1 = ocean, 0 = land), following NEMO definitions:
#   umask(i,j,k) = tmask(i,j,k) tmask(i+1,j,k), 0 at i = nx;
#   vmask(i,j,k) = tmask(i,j,k) tmask(i,j+1,k), 0 at j = ny;
#   fmask(i,j,k) = product of the 4 surrounding tmask (no lateral slip
#   condition is encoded in fmask here).

# Array fields are type parameters (Vector, Array on the CPU), so that a copy
# of the grid can hold GPU arrays (see src/Architectures/devices.jl).
struct RegularLonLatCGrid{V <: AbstractVector{Float64}, M <: AbstractArray{Int8, 3}}
    nx :: Int
    ny :: Int
    nz :: Int
    lon_min_deg :: Float64
    lat_min_deg :: Float64
    dlon_deg :: Float64
    dlat_deg :: Float64
    depth_t_m :: V                    # depth of T levels (nz)
    depth_w_m :: V                    # depth of W levels = top faces (nz)
    depth_bottom_m :: Float64         # bottom face of the last level
    earth_radius_m :: Float64
    land_border :: Bool
    tmask :: M                        # (nx, ny, nz), 1 = ocean
end

# Positional constructor converting scalars and arrays to the CPU types.
RegularLonLatCGrid(nx, ny, nz, lon_min, lat_min, dlon, dlat, depth_t, depth_w, depth_bottom,
                   earth_radius, land_border, tmask) =
    RegularLonLatCGrid{Vector{Float64}, Array{Int8, 3}}(nx, ny, nz, lon_min, lat_min, dlon, dlat,
                                                        collect(Float64, depth_t), collect(Float64, depth_w),
                                                        depth_bottom, earth_radius, land_border,
                                                        convert(Array{Int8, 3}, tmask))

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
    dz = depth_max_m / nz
    mask = ones(Int8, nx, ny, nz)
    if land_border
        mask[1, :, :] .= 0
        mask[end, :, :] .= 0
        mask[:, 1, :] .= 0
        mask[:, end, :] .= 0
    end
    return RegularLonLatCGrid(nx, ny, nz, lon_min_deg, lat_min_deg, dlon_deg, dlat_deg,
                              [(k - 0.5) * dz for k in 1:nz], [(k - 1) * dz for k in 1:nz],
                              Float64(depth_max_m), earth_radius_m, land_border, mask)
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

"""Depth [m] of T levels (NEMO `gdept_1d`)."""
depth_t(g::RegularLonLatCGrid) = g.depth_t_m

"""Depth [m] of W levels, top faces of T cells (NEMO `gdepw_1d`)."""
depth_w(g::RegularLonLatCGrid) = g.depth_w_m

"""Layer thicknesses [m] (NEMO `e3t_1d`)."""
layer_thicknesses(g::RegularLonLatCGrid) = diff([g.depth_w_m; g.depth_bottom_m])

"""Land-sea mask (nx, ny, nz) at T points, 1 = ocean."""
tmask(g::RegularLonLatCGrid) = g.tmask

"""Land-sea mask at points of type `point` (see definitions at top of file)."""
function point_mask(g, point::Symbol)
    t = tmask(g)
    point === :t && return copy(t)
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

# Interface used by the advection (see also src/Grids/curvilinear_cgrid.jl).
# The state coordinates of a regular lon-lat grid are longitude and latitude.

"""Grid state coordinates (x, y) of a position (lon, lat)."""
@inline grid_state(g::RegularLonLatCGrid, lon, lat) = (Float64(lon), Float64(lat))

"""Longitude and latitude of grid state coordinates (x, y)."""
@inline grid_lonlat(g::RegularLonLatCGrid, x, y) = (x, y)

"""
    horizontal_step(grid, x, y, dE, dN) -> (x, y)

Move by dE metres eastward (along i) and dN metres northward (along j).
"""
@inline horizontal_step(g::RegularLonLatCGrid, x, y, dE, dN) =
    (x + rad2deg(dE / (g.earth_radius_m * cosd(y))), y + rad2deg(dN / g.earth_radius_m))

"""
    column_bottom(grid, i, j) -> depth [m]

Bottom of the water column (i, j): bottom face of its deepest ocean cell
(0 for a land column). Assumes ocean cells contiguous from the surface.
"""
function column_bottom(g::RegularLonLatCGrid, i, j)
    k = 0
    @inbounds while k < g.nz && g.tmask[i, j, k + 1] == 1
        k += 1
    end
    return k == 0 ? 0.0 : k == g.nz ? g.depth_bottom_m : g.depth_w_m[k + 1]
end

"""Whether depth (in cell k of column i, j) is below the ocean (full cells)."""
@inline below_bottom(g::RegularLonLatCGrid, i, j, k, depth) =
    k > g.nz || @inbounds(g.tmask[i, j, k] == 0)
