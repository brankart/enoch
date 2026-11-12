# Flux-preserving C-grid interpolation (scheme "cgrid_flux") on NEMO
# curvilinear z-level grids (partial bottom cells allowed), in the index
# space (ξ, η, κ) of the advection. Same scheme as on CROCO grids
# (croco_flux_velocity.jl; after Parcels v2, Delandmeter & van Sebille 2019).
#
# Cell (i, j, k): ξ ∈ [i − ½, i + ½], η ∈ [j − ½, j + ½], κ ∈ [k − 1, k]
# (κ = 0 at the surface, increasing downward). Volume fluxes through its
# faces [m³ s⁻¹], with NEMO's discrete definitions (those of its continuity
# equation):
#   U(i + ½, j, k) = u · e2u · e3u_0 · umask
#   V(i, j + ½, k) = v · e1v · e3v_0 · vmask
#   W(i, j, k)     = w · e1t · e2t · tmask      at the top face of cell k
#                                               (w positive upward)
# W = 0 at the bottom face of the deepest cell (nz + 1) and at the sea floor
# (tmask = 0 below the last wet cell); the surface W (k = 1) is kept as in
# the files (free-surface and freshwater fluxes). Volume J = e1t · e2t ·
# e3t_0 · tmask. With these definitions the MED12 5-day means satisfy the
# discrete continuity equation to single-precision round-off (median 3·10⁻⁸
# of the face fluxes), except the surface cells of river runoff, which are
# volume sources (report-INSTRUCT11).
#
# Velocity in the cell (index space), a, b, c ∈ [0, 1] the position in it:
#   dξ/dt = [(1 − a) U(i − ½) + a U(i + ½)] / J
#   dη/dt = [(1 − b) V(j − ½) + b V(j + ½)] / J
#   dκ/dt = −[(1 − c) W(k) + c W(k + 1)] / J
# (W upward, κ downward). Divergence-free in index space when the fluxes
# satisfy continuity: the invariant density is J per unit index volume.
#
# Vertical coordinate: in column (i, j) the cell faces are at the depths
#   zw(i, j, 1) = 0,  zw(i, j, k + 1) = zw(i, j, k) + e3t_0(i, j, k)
# and depth = zw(k) + (κ − k + 1) · e3t_0(k) in cell k (linear), so that a
# distribution uniform per unit volume has the density J in index space. The
# face depths differ from the reference gdepw_1d by at most 0.19 m on MED12
# (NEMO's e3t_1d are not exact differences of gdepw_1d); the bottom face of
# the deepest wet cell is the column bottom Σ tmask e3t_0 (as for the
# boundaries). The column of a particle is that of the T cell it is in;
# below the deepest wet cell (and above the surface) the map is extrapolated
# linearly in the deepest wet cell (in the first cell), so that it is one to
# one. Across columns κ is continuous; the depth jumps only in partial bottom
# cells (as on CROCO grids, where the cell thicknesses vary everywhere).
# Fluxes are interpolated linearly in time; J, zw are fixed (linear free
# surface: no time-varying volume in the files).

"""
    NemoFluxVelocity(grid, u_source, v_source, w_source; e3t, e3u, e3v, nslots = 3,
                     eltype = Float64, prefetch = false)

Flux-preserving scheme ("cgrid_flux") on a `CurvilinearCGrid` from the
NEMO records of u, v (grid directions, at U and V points) and w (upward, at
W points), with the vertical scale factors `e3t`, `e3u`, `e3v` (nx, ny, nz)
of the mesh_mask (`e3t_0`, `e3u_0`, `e3v_0`).
"""
struct NemoFluxVelocity{G <: CurvilinearCGrid, U, V, W, J, Z, B}
    grid :: G
    u :: U              # U fluxes at U points (nx, ny, nz)
    v :: V              # V fluxes at V points
    w :: W              # W fluxes at the top faces (nx, ny, nz)
    volume :: J         # cell volumes (nx, ny, nz), steady window
    zw :: Z             # face depths (nx, ny, nz + 1), steady window
    nwet :: B           # number of wet cells of each column (nx, ny, 1), steady window
end

function NemoFluxVelocity(g::CurvilinearCGrid, u_source, v_source, w_source; e3t, e3u, e3v,
                          nslots = 3, eltype = Float64, prefetch = false)
    nx, ny, nz = g.nx, g.ny, g.nz
    for (name, s) in (("u", u_source), ("v", v_source), ("w", w_source))
        record_size(s) == (nx, ny, nz) ||
            throw(DimensionMismatch("$name records have size $(record_size(s)), grid is $((nx, ny, nz))"))
    end
    for (name, e) in (("e3t", e3t), ("e3u", e3u), ("e3v", e3v))
        size(e) == (nx, ny, nz) || throw(DimensionMismatch("$name must have size $((nx, ny, nz))"))
    end
    tm = g.tmask
    all(e3t[i, j, k] > 0 for i in 1:nx, j in 1:ny, k in 1:nz if tm[i, j, k] == 1) ||
        throw(ArgumentError("e3t must be positive in ocean cells"))
    for j in 1:ny, i in 1:nx, k in 2:nz
        tm[i, j, k] == 1 && tm[i, j, k-1] == 0 &&
            throw(ArgumentError("column ($i, $j): ocean cell below a land cell (wet cells must start at the surface)"))
    end
    umask, vmask = point_mask(g, :u), point_mask(g, :v)
    fu = [umask[i, j, k] * g.e2.u[i, j] * e3u[i, j, k] for i in 1:nx, j in 1:ny, k in 1:nz]
    fv = [vmask[i, j, k] * g.e1.v[i, j] * e3v[i, j, k] for i in 1:nx, j in 1:ny, k in 1:nz]
    fw = [tm[i, j, k] * g.e1.t[i, j] * g.e2.t[i, j] for i in 1:nx, j in 1:ny, k in 1:nz]
    volume = [tm[i, j, k] * g.e1.t[i, j] * g.e2.t[i, j] * e3t[i, j, k] for i in 1:nx, j in 1:ny, k in 1:nz]
    zw = zeros(nx, ny, nz + 1)
    for k in 1:nz, j in 1:ny, i in 1:nx
        zw[i, j, k+1] = zw[i, j, k] + e3t[i, j, k]
    end
    nwet = Float64[count(k -> tm[i, j, k] == 1, 1:nz) for i in 1:nx, j in 1:ny, _ in 1:1]
    window(s) = FieldWindow(s; nslots, eltype, prefetch)
    static(a) = FieldWindow(ConstantRecords(a, [0.0]); nslots = 1)
    return NemoFluxVelocity(g, window(ScaledRecords(u_source, fu)), window(ScaledRecords(v_source, fv)),
                            window(ScaledRecords(w_source, fw)), static(volume), static(zw), static(nwet))
end

windows(vel::NemoFluxVelocity) = (vel.u, vel.v, vel.w, vel.volume, vel.zw, vel.nwet)

function ensure_window!(vel::NemoFluxVelocity, ta, tb)
    foreach(w -> ensure_window!(w, ta, tb), windows(vel))
    return vel
end

covers_time(vel::NemoFluxVelocity, t) = all(w -> covers_time(w, t), windows(vel))

# Value of a steady window at (i, j, k).
@inline static_at(w, i, j, k) = @inbounds Float64(w.data[i, j, k, 1])

# T column of a horizontal position (clamped to the grid).
@inline nemo_column(g::CurvilinearCGrid, ξ, η) =
    (clamp(floor(Int, clamp(ξ + 0.5, -1e9, 1e9)), 1, g.nx), clamp(floor(Int, clamp(η + 0.5, -1e9, 1e9)), 1, g.ny))

"""
    nemo_depth(vel, ξ, η, κ) -> depth

Depth [m] of the vertical index coordinate κ in the column of (ξ, η) (see
the top of the file).
"""
@inline function nemo_depth(vel::NemoFluxVelocity, ξ, η, κ)
    g = vel.grid
    i, j = nemo_column(g, ξ, η)
    kmax = max(round(Int, static_at(vel.nwet, i, j, 1)), 1)
    k = clamp(floor(Int, clamp(κ, -1e9, 1e9)) + 1, 1, kmax)
    z0, z1 = static_at(vel.zw, i, j, k), static_at(vel.zw, i, j, k + 1)
    return z0 + (κ - (k - 1)) * (z1 - z0)
end

"""
    nemo_kappa(vel, ξ, η, depth) -> κ

Inverse of `nemo_depth`.
"""
@inline function nemo_kappa(vel::NemoFluxVelocity, ξ, η, depth)
    g = vel.grid
    i, j = nemo_column(g, ξ, η)
    kmax = max(round(Int, static_at(vel.nwet, i, j, 1)), 1)
    # Last face at or above `depth` among faces 1..kmax (binary search).
    lo, hi = 1, kmax
    while lo < hi
        mid = (lo + hi + 1) >> 1
        if static_at(vel.zw, i, j, mid) <= depth
            lo = mid
        else
            hi = mid - 1
        end
    end
    z0, z1 = static_at(vel.zw, i, j, lo), static_at(vel.zw, i, j, lo + 1)
    return (lo - 1) + (depth - z0) / (z1 - z0)
end

@inline function velocity_at(vel::NemoFluxVelocity, ξ, η, κ, t)
    g = vel.grid
    i = clamp(floor(Int, clamp(ξ + 0.5, -1e9, 1e9)), 2, g.nx - 1)
    j = clamp(floor(Int, clamp(η + 0.5, -1e9, 1e9)), 2, g.ny - 1)
    k = clamp(floor(Int, clamp(κ, -1e9, 1e9)) + 1, 1, g.nz)
    a = clamp(ξ - (i - 0.5), 0.0, 1.0)
    b = clamp(η - (j - 0.5), 0.0, 1.0)
    c = clamp(κ - (k - 1), 0.0, 1.0)
    J = static_at(vel.volume, i, j, k)
    J > 0 || return 0.0, 0.0, 0.0                    # land cell (intermediate stages only)
    dξ = ((1 - a) * at_time(vel.u, i - 1, j, k, t) + a * at_time(vel.u, i, j, k, t)) / J
    dη = ((1 - b) * at_time(vel.v, i, j - 1, k, t) + b * at_time(vel.v, i, j, k, t)) / J
    wb = k < g.nz ? at_time(vel.w, i, j, k + 1, t) : 0.0
    dκ = -((1 - c) * at_time(vel.w, i, j, k, t) + c * wb) / J
    return dξ, dη, dκ
end

@inline function state_tendency(g::CurvilinearCGrid, velocity::NemoFluxVelocity, three_d::Bool, ξ, η, κ, t)
    dξ, dη, dκ = velocity_at(velocity, ξ, η, κ, t)
    return (dξ, dη, three_d ? dκ : 0.0)
end

# Vertical state: κ (the surface stays at depth 0: linear free surface).
@inline vertical_state(g::CurvilinearCGrid, velocity::NemoFluxVelocity, ξ, η, depth, t) =
    nemo_kappa(velocity, ξ, η, depth)
@inline physical_depth(g::CurvilinearCGrid, velocity::NemoFluxVelocity, ξ, η, κ, t) =
    nemo_depth(velocity, ξ, η, κ)
