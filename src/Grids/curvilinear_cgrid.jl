# Curvilinear orthogonal Arakawa C-grid (NEMO conventions), e.g. ORCA or
# regional extractions such as MED12, and rotated lon-lat grids.
#
# Horizontal: 2-D longitudes/latitudes and scale factors e1 (along i), e2
# (along j) [m] at T, U, V, F points; same staggering and index convention
# as RegularLonLatCGrid (U(i,j) between T(i,j) and T(i+1,j), ...).
# Vertical: z-levels (1-D depth_t, depth_w) with per-column bottom depth
# (partial bottom cells allowed): column_bottom_m[i,j] = Σ_k tmask e3t_0.
#
# State coordinates of particles: fractional T-point indices (ξ, η):
# ξ = i, η = j exactly at T(i, j). Advection in index space,
#     dξ/dt = u / e1u,  dη/dt = v / e2v,  dz/dt = −w,
# with u, v the grid-oriented velocity components (as written by NEMO:
# along +i and +j, not eastward/northward), interpolated in index space
# after division by the scale factors (see GriddedVelocity). No rotation of
# vectors is needed.
# Position mapping: (lon, lat) at (ξ, η) is the bilinear interpolation of
# the T-point coordinates in index space (linear extrapolation outside the
# T points); its inverse is computed by `locate` (Newton iteration in a
# cell + walk across cells, from a coarse lookup table).

const GridPoints = NamedTuple{(:t, :u, :v, :f), NTuple{4, Matrix{Float64}}}

"""Lookup table giving a starting T point for any (lon, lat)."""
struct GridLocator{M <: AbstractMatrix{Int32}}
    lon_ref :: Float64        # longitudes are taken in [lon_ref − 180, lon_ref + 180)
    lon0 :: Float64
    lat0 :: Float64
    dbin :: Float64
    start_i :: M
    start_j :: M
end

# Array fields are type parameters (CPU arrays, or GPU arrays in a device
# copy, see src/Architectures/devices.jl); P: NamedTuple (t, u, v, f) of
# matrices (GridPoints on the CPU).
struct CurvilinearCGrid{P, V <: AbstractVector{Float64}, M <: AbstractMatrix{Float64},
                        I <: AbstractArray{Int8, 3}, L <: GridLocator}
    nx :: Int
    ny :: Int
    nz :: Int
    lon :: P                       # [deg]
    lat :: P
    e1 :: P                        # [m]
    e2 :: P
    depth_t_m :: V
    depth_w_m :: V
    depth_bottom_m :: Float64      # bottom face of the last level (1-D)
    column_bottom_m :: M
    earth_radius_m :: Float64      # not used by index-space advection; kept as metadata
    tmask :: I
    locator :: L
end

"""
    CurvilinearCGrid(; lon, lat, e1, e2, depth_t_m, depth_w_m, depth_bottom_m, tmask,
                       column_bottom_m = nothing, earth_radius_m = DEFAULT_EARTH_RADIUS_M)

`lon`, `lat`, `e1`, `e2`: NamedTuples (t, u, v, f) of (nx, ny) arrays.
Without `column_bottom_m`, full cells are assumed (bottom face of the
deepest ocean cell).
"""
function CurvilinearCGrid(; lon, lat, e1, e2, depth_t_m, depth_w_m, depth_bottom_m, tmask,
                            column_bottom_m = nothing, earth_radius_m = DEFAULT_EARTH_RADIUS_M)
    nx, ny, nz = size(tmask)
    nx >= 2 && ny >= 2 || throw(ArgumentError("grid needs at least 2 points per direction"))
    convert_points(p, name) = begin
        all(size(getfield(p, k)) == (nx, ny) for k in (:t, :u, :v, :f)) ||
            throw(DimensionMismatch("$name arrays must have size ($nx, $ny)"))
        GridPoints(Tuple(Float64.(getfield(p, k)) for k in (:t, :u, :v, :f)))
    end
    lon, lat, e1, e2 = convert_points(lon, "lon"), convert_points(lat, "lat"),
                       convert_points(e1, "e1"), convert_points(e2, "e2")
    all(e -> all(>(0), e), (e1.t, e1.u, e1.v, e2.t, e2.u, e2.v)) ||
        throw(ArgumentError("scale factors must be positive"))
    length(depth_t_m) == nz && length(depth_w_m) == nz ||
        throw(DimensionMismatch("vertical levels must have length nz = $nz"))
    depth_w_m[1] == 0 && issorted(depth_w_m; lt = <=) && depth_bottom_m > depth_w_m[end] ||
        throw(ArgumentError("invalid vertical levels"))
    if column_bottom_m === nothing
        column_bottom_m = [full_cell_bottom(tmask, depth_w_m, depth_bottom_m, i, j) for i in 1:nx, j in 1:ny]
    end
    size(column_bottom_m) == (nx, ny) || throw(DimensionMismatch("column_bottom_m size"))
    return CurvilinearCGrid(nx, ny, nz, lon, lat, e1, e2, collect(Float64, depth_t_m),
                            collect(Float64, depth_w_m), Float64(depth_bottom_m),
                            Float64.(column_bottom_m), Float64(earth_radius_m), Int8.(tmask),
                            GridLocator(lon.t, lat.t))
end

function full_cell_bottom(tmask, depth_w, depth_bottom, i, j)
    nz = size(tmask, 3)
    k = 0
    while k < nz && tmask[i, j, k + 1] == 1
        k += 1
    end
    return k == 0 ? 0.0 : k == nz ? Float64(depth_bottom) : Float64(depth_w[k + 1])
end

# Accessors shared with RegularLonLatCGrid (used by the NetCDF writer).
glam(g::CurvilinearCGrid, point::Symbol) = copy(getfield(g.lon, point))
gphi(g::CurvilinearCGrid, point::Symbol) = copy(getfield(g.lat, point))
e1(g::CurvilinearCGrid, point::Symbol) = copy(getfield(g.e1, point))
e2(g::CurvilinearCGrid, point::Symbol) = copy(getfield(g.e2, point))
depth_t(g::CurvilinearCGrid) = g.depth_t_m
depth_w(g::CurvilinearCGrid) = g.depth_w_m
layer_thicknesses(g::CurvilinearCGrid) = diff([g.depth_w_m; g.depth_bottom_m])
tmask(g::CurvilinearCGrid) = g.tmask

# ---------------------------------------------------------------------------
# Position mapping

@inline wrap180(d) = mod(d + 180, 360) - 180

# Cell (i0, j0) and (possibly extrapolating) weights of index coordinates.
@inline function cell_weights(n, x)
    i0 = clamp(floor(Int, clamp(x, -1e9, 1e9)), 1, n - 1)
    return i0, x - i0
end

"""
    grid_lonlat(grid, ξ, η) -> (lon, lat)

Bilinear interpolation of the T-point coordinates at fractional indices.
"""
@inline function grid_lonlat(g::CurvilinearCGrid, ξ, η)
    i0, a = cell_weights(g.nx, ξ)
    j0, b = cell_weights(g.ny, η)
    L, P = g.lon.t, g.lat.t
    @inbounds begin
        l00 = L[i0, j0]
        lon = l00 + (1 - a) * b * wrap180(L[i0, j0+1] - l00) + a * (1 - b) * wrap180(L[i0+1, j0] - l00) +
              a * b * wrap180(L[i0+1, j0+1] - l00)
        lat = (1 - a) * (1 - b) * P[i0, j0] + a * (1 - b) * P[i0+1, j0] +
              (1 - a) * b * P[i0, j0+1] + a * b * P[i0+1, j0+1]
    end
    return lon, lat
end

function GridLocator(lont, latt)
    lon_ref = lont[1, 1]
    lon = lon_ref .+ wrap180.(lont .- lon_ref)
    spacing = [abs(wrap180(lont[i+1, j] - lont[i, j])) for i in 1:size(lont, 1)-1, j in 1:size(lont, 2)]
    dbin = 2 * max(maximum(spacing), maximum(abs, diff(latt; dims = 2)))
    lon0, lat0 = minimum(lon), minimum(latt)
    nbx = floor(Int, (maximum(lon) - lon0) / dbin) + 1
    nby = floor(Int, (maximum(latt) - lat0) / dbin) + 1
    si, sj = zeros(Int32, nbx, nby), zeros(Int32, nbx, nby)
    for j in axes(lon, 2), i in axes(lon, 1)
        bi = floor(Int, (lon[i, j] - lon0) / dbin) + 1
        bj = floor(Int, (latt[i, j] - lat0) / dbin) + 1
        si[bi, bj], sj[bi, bj] = i, j
    end
    # Empty bins take the start point of a filled neighbour (breadth-first).
    queue = [(bi, bj) for bj in 1:nby, bi in 1:nbx if si[bi, bj] != 0]
    head = 1
    while head <= length(queue)
        bi, bj = queue[head]
        head += 1
        for (ci, cj) in ((bi + 1, bj), (bi - 1, bj), (bi, bj + 1), (bi, bj - 1))
            (1 <= ci <= nbx && 1 <= cj <= nby && si[ci, cj] == 0) || continue
            si[ci, cj], sj[ci, cj] = si[bi, bj], sj[bi, bj]
            push!(queue, (ci, cj))
        end
    end
    return GridLocator(Float64(lon_ref), Float64(lon0), Float64(lat0), Float64(dbin), si, sj)
end

# Inverse of the bilinear map of cell (i0, j0): (a, b) such that the
# interpolated (lon, lat) equals the target (Newton iteration; longitudes
# scaled by cos(lat) of the first corner to keep the problem isotropic).
function inverse_bilinear(g::CurvilinearCGrid, i0, j0, lon, lat)
    L, P = g.lon.t, g.lat.t
    @inbounds begin
        c = cosd(P[i0, j0])
        l00 = L[i0, j0]
        x00, x10, x01, x11 = 0.0, c * wrap180(L[i0+1, j0] - l00), c * wrap180(L[i0, j0+1] - l00),
                             c * wrap180(L[i0+1, j0+1] - l00)
        y00, y10, y01, y11 = P[i0, j0], P[i0+1, j0], P[i0, j0+1], P[i0+1, j0+1]
    end
    xt, yt = c * wrap180(lon - l00), lat
    a, b = 0.5, 0.5
    for _ in 1:20
        fx = x00 + a * (x10 - x00) + b * (x01 - x00) + a * b * (x11 - x10 - x01 + x00) - xt
        fy = y00 + a * (y10 - y00) + b * (y01 - y00) + a * b * (y11 - y10 - y01 + y00) - yt
        jxa = (x10 - x00) + b * (x11 - x10 - x01 + x00)
        jxb = (x01 - x00) + a * (x11 - x10 - x01 + x00)
        jya = (y10 - y00) + b * (y11 - y10 - y01 + y00)
        jyb = (y01 - y00) + a * (y11 - y10 - y01 + y00)
        det = jxa * jyb - jxb * jya
        det == 0 && break
        da = (fx * jyb - fy * jxb) / det
        db = (jxa * fy - jya * fx) / det
        a -= da
        b -= db
        abs(da) + abs(db) < 1e-13 && break
    end
    return a, b
end

"""
    locate(grid, lon, lat) -> (ξ, η)

Fractional T-point indices of (lon, lat): inverse of `grid_lonlat`. Points
outside the grid get extrapolated indices (ξ < 1, ξ > nx, ...).
"""
function locate(g::CurvilinearCGrid, lon, lat)
    loc = g.locator
    lonr = loc.lon_ref + wrap180(lon - loc.lon_ref)
    nbx, nby = size(loc.start_i)
    bi = clamp(floor(Int, clamp((lonr - loc.lon0) / loc.dbin, -1e9, 1e9)) + 1, 1, nbx)
    bj = clamp(floor(Int, clamp((lat - loc.lat0) / loc.dbin, -1e9, 1e9)) + 1, 1, nby)
    i0 = clamp(Int(loc.start_i[bi, bj]), 1, g.nx - 1)
    j0 = clamp(Int(loc.start_j[bi, bj]), 1, g.ny - 1)
    tol = 1e-9
    a, b = 0.0, 0.0
    for _ in 1:(g.nx + g.ny + 10)
        a, b = inverse_bilinear(g, i0, j0, lon, lat)
        di = a < -tol ? -1 : a > 1 + tol ? 1 : 0
        dj = b < -tol ? -1 : b > 1 + tol ? 1 : 0
        (di == 0 && dj == 0) && break
        ni, nj = clamp(i0 + di, 1, g.nx - 1), clamp(j0 + dj, 1, g.ny - 1)
        (ni == i0 && nj == j0) && break           # outside the grid: extrapolate
        i0, j0 = ni, nj
    end
    return i0 + a, j0 + b
end

# ---------------------------------------------------------------------------
# Interface used by the advection (see RegularLonLatCGrid for the regular case)

@inline grid_state(g::CurvilinearCGrid, lon, lat) = locate(g, lon, lat)

@inline function horizontal_index(g::CurvilinearCGrid, offset, ξ, η)
    i0, fx = linear_index(ξ - offset[1], g.nx)
    j0, fy = linear_index(η - offset[2], g.ny)
    return i0, fx, j0, fy
end

@inline function tcell_index(g::CurvilinearCGrid, ξ, η, depth)
    i = floor(Int, clamp(ξ + 0.5, -1.0, g.nx + 1.0))
    j = floor(Int, clamp(η + 0.5, -1.0, g.ny + 1.0))
    k = depth >= g.depth_bottom_m ? g.nz + 1 : max(searchsortedlast(g.depth_w_m, depth), 1)
    return i, j, k
end

@inline column_bottom(g::CurvilinearCGrid, i, j) = @inbounds g.column_bottom_m[i, j]

@inline below_bottom(g::CurvilinearCGrid, i, j, k, depth) =
    @inbounds depth >= g.column_bottom_m[i, j] || k > g.nz || g.tmask[i, j, k] == 0

# Bilinear interpolation of a T-point (nx, ny) array at (ξ, η), clamped.
@inline function interpolate_t2d(g::CurvilinearCGrid, A, ξ, η)
    i0, fx = linear_index(ξ, g.nx)
    j0, fy = linear_index(η, g.ny)
    @inbounds return (1 - fx) * (1 - fy) * A[i0, j0] + fx * (1 - fy) * A[i0+1, j0] +
                     (1 - fx) * fy * A[i0, j0+1] + fx * fy * A[i0+1, j0+1]
end

@inline horizontal_step(g::CurvilinearCGrid, ξ, η, dE, dN) =
    (ξ + dE / interpolate_t2d(g, g.e1.t, ξ, η), η + dN / interpolate_t2d(g, g.e2.t, ξ, η))
