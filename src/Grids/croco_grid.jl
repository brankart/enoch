# CROCO (ROMS family) grids: orthogonal curvilinear horizontal grid (ρ, u, v
# points, metrics pm = 1/Δx, pn = 1/Δy) and terrain-following s-coordinate.
#
# Horizontal: handled by an inner CurvilinearCGrid whose T points are the ρ
# points; u(i, j) lies between ρ(i, j) and ρ(i+1, j), v(i, j) between ρ(i, j)
# and ρ(i, j+1) (same convention as NEMO; the CROCO u and v arrays, one
# point shorter, are padded with zeros at i = nx, j = ny).
#
# Vertical (CROCO/ROMS s-coordinate, N levels, s ∈ [−1, 0], stretching C(s)):
#   Vtransform = 2:  z0 = (hc s + h C) / (hc + h),   z = ζ + (ζ + h) z0
#   Vtransform = 1:  z0 = hc (s − C) + h C,          z = z0 + ζ (1 + z0 / h)
# with h the bathymetry, ζ the free surface, hc the critical depth. W levels
# (s_w, Cs_w, N + 1 values) bound the layers; ρ levels (s_rho, Cs_rho) are
# inside them. z_w(0) = −h (bottom), z_w(N) = ζ (surface).
#
# Vertical state of particles: κ = fractional w-level index (κ = 0 at the
# bottom, κ = N at the surface, ρ level k at κ = k − ½). z(κ) is linear in κ
# between consecutive w levels (exact inverse in `vertical_state`), with h
# and ζ interpolated at the particle position. Physical depth = −z (relative
# to the geoid, so negative above the mean sea level when ζ > 0).
# Vertical motion: dκ/dt = ω / (∂z/∂κ), where ω ("omega" in CROCO output) is
# the velocity [m s⁻¹] through the moving s-surfaces (see CrocoVelocity).
#
# For the generic interpolation code, `depth_t_m` and `depth_w_m` hold the κ
# positions of the ρ and w levels (not depths).

# Array fields are type parameters (see CurvilinearCGrid).
struct CrocoGrid{H <: CurvilinearCGrid, M <: AbstractMatrix{Float64}, V <: AbstractVector{Float64},
                 I <: AbstractArray{Int8, 3}}
    nx :: Int
    ny :: Int
    nz :: Int                          # number of ρ levels N
    horizontal :: H
    h :: M                             # bathymetry at ρ points [m]
    hc :: Float64                      # critical depth [m]
    vtransform :: Int
    s_w :: V                           # N + 1 (bottom to surface)
    cs_w :: V
    s_r :: V                           # N
    cs_r :: V
    tmask :: I                         # (nx, ny, N), mask_rho on every level
    depth_t_m :: V                     # κ of ρ levels: 0.5, 1.5, ..., N − 0.5
    depth_w_m :: V                     # κ of w levels: 0, 1, ..., N
    earth_radius_m :: Float64
end

"""
    CrocoGrid(; lon_rho, lat_rho, pm, pn, mask_rho, h, hc, vtransform, s_w, cs_w,
                s_r, cs_r, earth_radius_m = DEFAULT_EARTH_RADIUS_M)

Arrays in Julia order (ξ, η) = (xi_rho, eta_rho).
"""
function CrocoGrid(; lon_rho, lat_rho, pm, pn, mask_rho, h, hc, vtransform, s_w, cs_w, s_r, cs_r,
                     earth_radius_m = DEFAULT_EARTH_RADIUS_M)
    nx, ny = size(lon_rho)
    N = length(s_r)
    length(cs_r) == N && length(s_w) == N + 1 && length(cs_w) == N + 1 ||
        throw(DimensionMismatch("s-coordinate arrays: N ρ levels and N + 1 w levels expected"))
    vtransform in (1, 2) || throw(ArgumentError("Vtransform must be 1 or 2, got $vtransform"))
    issorted(s_w; lt = <=) && s_w[1] ≈ -1 && s_w[end] ≈ 0 ||
        throw(ArgumentError("s_w must increase from −1 (bottom) to 0 (surface)"))
    for (name, a) in (("lat_rho", lat_rho), ("pm", pm), ("pn", pn), ("mask_rho", mask_rho), ("h", h))
        size(a) == (nx, ny) || throw(DimensionMismatch("$name must have size ($nx, $ny)"))
    end
    all(>(0), pm) && all(>(0), pn) || throw(ArgumentError("pm, pn must be positive"))
    lon, lat = Float64.(lon_rho), Float64.(lat_rho)
    # Staggered coordinates and metrics (used for output and scale factors).
    mid_x(A) = [i < nx ? 0.5 * (A[i, j] + A[i+1, j]) : 1.5A[i, j] - 0.5A[i-1, j] for i in 1:nx, j in 1:ny]
    mid_y(A) = [j < ny ? 0.5 * (A[i, j] + A[i, j+1]) : 1.5A[i, j] - 0.5A[i, j-1] for i in 1:nx, j in 1:ny]
    pmf, pnf = Float64.(pm), Float64.(pn)
    tmask = repeat(Int8.(mask_rho .!= 0), 1, 1, N)
    κr = [k - 0.5 for k in 1:N]
    horizontal = CurvilinearCGrid(; lon = (t = lon, u = mid_x(lon), v = mid_y(lon), f = mid_y(mid_x(lon))),
                                    lat = (t = lat, u = mid_x(lat), v = mid_y(lat), f = mid_y(mid_x(lat))),
                                    e1 = (t = 1 ./ pmf, u = 1 ./ mid_x(pmf), v = 1 ./ mid_y(pmf),
                                          f = 1 ./ mid_y(mid_x(pmf))),
                                    e2 = (t = 1 ./ pnf, u = 1 ./ mid_x(pnf), v = 1 ./ mid_y(pnf),
                                          f = 1 ./ mid_y(mid_x(pnf))),
                                    depth_t_m = κr, depth_w_m = collect(0.0:N-1), depth_bottom_m = Float64(N),
                                    tmask, earth_radius_m)
    return CrocoGrid(nx, ny, N, horizontal, Float64.(h), Float64(hc), Int(vtransform),
                     Float64.(s_w), Float64.(cs_w), Float64.(s_r), Float64.(cs_r), tmask, κr,
                     collect(0.0:N), Float64(earth_radius_m))
end

tmask(g::CrocoGrid) = g.tmask

# ---------------------------------------------------------------------------
# Vertical coordinate

"""z [m] of the s-coordinate value s with stretching C, for bathymetry h and free surface ζ."""
@inline function z_of_s(g::CrocoGrid, s, C, h, ζ)
    if g.vtransform == 2
        z0 = (g.hc * s + h * C) / (g.hc + h)
        return ζ + (ζ + h) * z0
    else
        z0 = g.hc * (s - C) + h * C
        return z0 + ζ * (1 + z0 / h)
    end
end

"""z of w level k (0 = bottom, N = surface)."""
@inline z_w(g::CrocoGrid, k, h, ζ) = @inbounds z_of_s(g, g.s_w[k+1], g.cs_w[k+1], h, ζ)

"""z of ρ level k (1 = bottom layer, N = surface layer)."""
@inline z_r(g::CrocoGrid, k, h, ζ) = @inbounds z_of_s(g, g.s_r[k], g.cs_r[k], h, ζ)

"""
    z_of_kappa(g, κ, h, ζ) -> z

Linear in κ between consecutive w levels; linear extrapolation outside [0, N].
"""
@inline function z_of_kappa(g::CrocoGrid, κ, h, ζ)
    k = clamp(floor(Int, clamp(κ, -1e9, 1e9)), 0, g.nz - 1)
    a = κ - k
    return (1 - a) * z_w(g, k, h, ζ) + a * z_w(g, k + 1, h, ζ)
end

"""Inverse of `z_of_kappa`."""
@inline function kappa_of_z(g::CrocoGrid, z, h, ζ)
    lo, hi = 0, g.nz                                   # z_w increasing with k
    while hi - lo > 1
        mid = (lo + hi) >> 1
        z_w(g, mid, h, ζ) <= z ? (lo = mid) : (hi = mid)
    end
    z0, z1 = z_w(g, lo, h, ζ), z_w(g, lo + 1, h, ζ)
    return lo + (z - z0) / (z1 - z0)
end

"""
    dz_dkappa_w(g, k, h, ζ) -> ∂z/∂κ at w level k [m]

Distance between the ρ levels around w level k (twice the half layer at the
bottom and at the surface).
"""
@inline function dz_dkappa_w(g::CrocoGrid, k, h, ζ)
    k == 0 && return 2 * (z_r(g, 1, h, ζ) - z_w(g, 0, h, ζ))
    k == g.nz && return 2 * (z_w(g, g.nz, h, ζ) - z_r(g, g.nz, h, ζ))
    return z_r(g, k + 1, h, ζ) - z_r(g, k, h, ζ)
end

"""Bathymetry h [m] at fractional ρ indices (bilinear)."""
@inline bathymetry(g::CrocoGrid, ξ, η) = interpolate_t2d(g.horizontal, g.h, ξ, η)

# ---------------------------------------------------------------------------
# Interface used by the advection

@inline grid_state(g::CrocoGrid, lon, lat) = locate(g.horizontal, lon, lat)
@inline grid_lonlat(g::CrocoGrid, ξ, η) = grid_lonlat(g.horizontal, ξ, η)
@inline horizontal_index(g::CrocoGrid, offset, ξ, η) = horizontal_index(g.horizontal, offset, ξ, η)
@inline horizontal_step(g::CrocoGrid, ξ, η, dE, dN) = horizontal_step(g.horizontal, ξ, η, dE, dN)
@inline function tcell_index(g::CrocoGrid, ξ, η, depth)
    i, j, _ = tcell_index(g.horizontal, ξ, η, 0.0)
    return i, j, 1
end

@inline physical_depth(g::CrocoGrid, velocity, ξ, η, κ, t) =
    -z_of_kappa(g, κ, bathymetry(g, ξ, η), free_surface(velocity, ξ, η, t))

@inline vertical_state(g::CrocoGrid, velocity, ξ, η, depth, t) =
    kappa_of_z(g, -depth, bathymetry(g, ξ, η), free_surface(velocity, ξ, η, t))

@inline surface_depth(g::CrocoGrid, velocity, ξ, η, t) = -free_surface(velocity, ξ, η, t)

@inline function classify_state(g::CrocoGrid, ξ, η, depth)
    isfinite(ξ) && isfinite(η) && isfinite(depth) || return LOST_OPEN_BOUNDARY
    i, j, _ = tcell_index(g, ξ, η, depth)
    (1 <= i <= g.nx && 1 <= j <= g.ny) || return LOST_OPEN_BOUNDARY
    @inbounds g.tmask[i, j, 1] == 0 && return LOST_COAST
    depth >= bathymetry(g, ξ, η) && return LOST_BOTTOM
    (i == 1 || i == g.nx || j == 1 || j == g.ny) && return LOST_OPEN_BOUNDARY
    return ACTIVE
end
