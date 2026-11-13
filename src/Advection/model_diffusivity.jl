# Vertical diffusivity read from the model (NEMO W files, e.g. `voavt`), with a
# well-mixed treatment of strongly mixed layers ([diffusion] kv_source =
# "model"). Included after diffusion.jl.
#
# Principle: the particles follow the Lagrangian counterpart of the model's
# own finite-volume vertical diffusion. In NEMO, the diffusive flux between
# the T cells k − 1 and k of a column is K_k (C_{k−1} − C_k) / e3w_k through
# the W level k (K_k = Kv at that level, e3w_k = distance between the two T
# points), with no flux through the surface and the sea floor:
#   e3t_k dC_k/dt = K_k (C_{k−1} − C_k) / e3w_k − K_{k+1} (C_k − C_{k+1}) / e3w_{k+1}.
# A particle in cell k jumps to cell k − 1 or k + 1 at the rates
#   r(k → k−1) = K_k / (e3w_k e3t_k),   r(k → k+1) = K_{k+1} / (e3w_{k+1} e3t_k),
# and is placed at a uniformly random depth in the cell it jumps to. The
# probability of finding it in each cell then obeys exactly the equation
# above, and a distribution uniform per unit volume stays uniform (detailed
# balance: e3t_k r(k → k+1) = e3t_{k+1} r(k+1 → k) = K_{k+1} / e3w_{k+1}).
# This replaces a continuous random walk in a piecewise-linear K(z): with the
# model profiles (Kv dropping from 10 to 10⁻⁵ m²/s between two W levels at the
# base of a convective layer), that walk needs prohibitively small steps
# near K ≈ 0 and otherwise accumulates particles below it (report-INSTRUCT11).
#
# Mixed blocks (well-mixed treatment). Where the jump rates are large
# compared to 1/Δt, cells are merged into blocks: scanning the column from the
# surface down, each block is the longest run of cells a..b starting after
# the previous block whose mixing time
#   τ = L · Σ_{k = a+1..b} e3w_k / K_k      (L = Σ e3t: thickness; L²/K̄ with
#                                           K̄ the harmonic mean)
# satisfies τ ≤ c |Δt| (c: [diffusion] kv_mixing_ratio; the slowest diffusive
# mode of a layer decays as exp(−π² t / τ), so with c = 1 the residual after
# one step is ≤ e^{−π²} ≈ 5·10⁻⁵). A single cell is a block of its own. A
# particle in a block of several cells is placed at a uniformly random depth
# in the block at every step; jumps between blocks occur across their edge W
# levels at the rate K_edge / (e3w_edge L_block) (the same detailed balance).
# Mixing within a block is thus instantaneous: a timing error ≤ τ ≤ c |Δt|.
# The greedy partition keeps the number of jumps per step small: a cell that
# could not be merged with its neighbour has K / e3w < (L₁ + L₂)/(c |Δt|) at
# their common level, i.e. ≲ 2/c jumps per step across it for similar
# thicknesses.
#
# Step: after the advective step, the particle at depth z in the T column
# (i, j) is in block B; a continuous-time Markov chain between blocks is
# simulated over |Δt| (exponential waiting times). At the end, a particle
# that jumped, or that is in a block of several cells, gets a uniformly
# random depth in its block; otherwise it keeps its depth (cells are not
# mixed internally by the diffusion: no artificial mixing at the grid
# scale). A particle outside its water column after the advective step is
# left to the boundary conditions.
#
# Geometry: face depths zw = cumulated e3t_0 (as in the flux-preserving
# scheme, src/Fields/nemo_flux_velocity.jl), e3w_0 of the mesh_mask (or the
# mean of the two e3t_0 if absent). K: the model values at the interior W
# levels 2..n (n wet cells), linear in time between records, negative values
# set to 0; the surface and sea-floor values are not used (no flux).
# Horizontal: constant Kh (as kv_source = "constant"); Kv acts in the T
# column of the particle (Kv is a property of the model column).
# Random numbers: components JUMP_COMPONENT + 2s, + 2s + 1 of `counter_hash`
# for jump s (pairs 0–1 of `normal_pair`: horizontal), UNIFORM_COMPONENT for
# the final depth. Forward runs only (an explicit error, see `advect!`).

const UNIFORM_COMPONENT = UInt64(0x7fffffff)
const JUMP_COMPONENT = UInt64(64)
const MAX_KV_JUMPS = 100_000                          # safeguard only

"""
    ModelDiffusivity(grid, kv_source, e3t, e3w = nothing; kh_m2_s = 0, mixing_ratio = 1,
                     nslots = 3, eltype = Float64, prefetch = false)

Kh constant; Kv from the records `kv_source` (W levels, nx × ny × nz) on the
`CurvilinearCGrid` `grid`, with the vertical scale factors `e3t` (e3t_0) and
`e3w` (e3w_0; default: mean of the neighbouring e3t).
"""
struct ModelDiffusivity{G, K, Z, E, B}
    grid :: G
    kv :: K                   # Kv at W levels (nx, ny, nz)
    zw :: Z                   # face depths (nx, ny, nz + 1), steady window
    e3w :: E                  # distance between T points at W level k (nx, ny, nz), steady window
    nwet :: B                 # wet cells per column (nx, ny, 1), steady window
    kh_m2_s :: Float64
    mixing_ratio :: Float64   # c
end

function ModelDiffusivity(g::CurvilinearCGrid, kv_source, e3t, e3w = nothing; kh_m2_s = 0.0, mixing_ratio = 1.0,
                          nslots = 3, eltype = Float64, prefetch = false)
    nx, ny, nz = g.nx, g.ny, g.nz
    record_size(kv_source) == (nx, ny, nz) ||
        throw(DimensionMismatch("Kv records have size $(record_size(kv_source)), grid is $((nx, ny, nz))"))
    size(e3t) == (nx, ny, nz) || throw(DimensionMismatch("e3t must have size $((nx, ny, nz))"))
    kh_m2_s >= 0 || throw(ArgumentError("kh_m2_s must be ≥ 0"))
    mixing_ratio > 0 || throw(ArgumentError("mixing_ratio must be > 0"))
    if e3w === nothing
        e3w = copy(e3t)
        e3w[:, :, 2:nz] .= 0.5 .* (e3t[:, :, 1:nz-1] .+ e3t[:, :, 2:nz])
    end
    size(e3w) == (nx, ny, nz) || throw(DimensionMismatch("e3w must have size $((nx, ny, nz))"))
    zw = zeros(nx, ny, nz + 1)
    for k in 1:nz, j in 1:ny, i in 1:nx
        zw[i, j, k+1] = zw[i, j, k] + e3t[i, j, k]
    end
    nwet = Float64[count(k -> g.tmask[i, j, k] == 1, 1:nz) for i in 1:nx, j in 1:ny, _ in 1:1]
    for j in 1:ny, i in 1:nx, k in 2:round(Int, nwet[i, j, 1])
        e3w[i, j, k] > 0 || throw(ArgumentError("e3w must be positive between ocean cells"))
    end
    static(a) = FieldWindow(ConstantRecords(Float64.(a), [0.0]); nslots = 1)
    kv = FieldWindow(ScaledRecords(kv_source, Float64.(g.tmask)); nslots, eltype, prefetch)
    return ModelDiffusivity(g, kv, static(zw), static(e3w), static(nwet), Float64(kh_m2_s), Float64(mixing_ratio))
end

windows(d::ModelDiffusivity) = (d.kv, d.zw, d.e3w, d.nwet)

# ---------------------------------------------------------------------------
# Column at time t (allocation-free, usable in kernels).

@inline zw_level(d::ModelDiffusivity, i, j, k) = static_at(d.zw, i, j, k)

# Conductance K_k / e3w_k [m s⁻¹] of the interior W level k (2..n).
@inline conductance(d::ModelDiffusivity, i, j, k, t) =
    max(at_time(d.kv, i, j, k, t), 0.0) / static_at(d.e3w, i, j, k)

# End of the block starting at cell a (see the top of the file).
@inline function block_end(d::ModelDiffusivity, i, j, n, t, τmax, a)
    L = zw_level(d, i, j, a + 1) - zw_level(d, i, j, a)
    R = 0.0
    b = a
    while b < n
        q = conductance(d, i, j, b + 1, t)
        q > 0 || break
        Ln = L + zw_level(d, i, j, b + 2) - zw_level(d, i, j, b + 1)
        Rn = R + 1 / q
        Ln * Rn <= τmax || break
        L, R, b = Ln, Rn, b + 1
    end
    return b
end

"""
    column_block(d, i, j, n, t, τmax, m) -> (a, b)

Block (cells a..b) of the partition of column (i, j) holding cell m.
"""
@inline function column_block(d::ModelDiffusivity, i, j, n, t, τmax, m)
    a = 1
    b = block_end(d, i, j, n, t, τmax, a)
    while b < m
        a = b + 1
        b = block_end(d, i, j, n, t, τmax, a)
    end
    return a, b
end

# Cell holding depth z ∈ [0, H] (binary search on the face depths).
@inline function column_cell(d::ModelDiffusivity, i, j, n, z)
    lo, hi = 1, n
    while lo < hi
        mid = (lo + hi + 1) >> 1
        if zw_level(d, i, j, mid) <= z
            lo = mid
        else
            hi = mid - 1
        end
    end
    return lo
end

@inline uniform_number(key, id, step, k) = uniform_open0(counter_hash(key, id, step, k))

"""
    vertical_diffusion(d, i, j, z, t, dt, key, id, step) -> z

Depth after the vertical diffusion of one time step (see the top of the
file) for a particle at depth z in ocean column (i, j).
"""
@inline function vertical_diffusion(d::ModelDiffusivity, i, j, z, t, dt, key, id, step)
    n = round(Int, static_at(d.nwet, i, j, 1))
    n == 0 && return z
    H = zw_level(d, i, j, n + 1)
    0 <= z <= H || return z                                # outside the water column: boundary conditions
    τmax = d.mixing_ratio * abs(dt)
    a, b = column_block(d, i, j, n, t, τmax, column_cell(d, i, j, n, z))
    elapsed, jumped, s = 0.0, false, 0
    while s < MAX_KV_JUMPS
        L = zw_level(d, i, j, b + 1) - zw_level(d, i, j, a)
        up = a > 1 ? conductance(d, i, j, a, t) / L : 0.0
        down = b < n ? conductance(d, i, j, b + 1, t) / L : 0.0
        λ = up + down
        λ > 0 || break
        elapsed += -log(uniform_number(key, id, step, JUMP_COMPONENT + 2s)) / λ
        elapsed <= abs(dt) || break
        if uniform_number(key, id, step, JUMP_COMPONENT + 2s + 1) * λ <= up
            a, b = column_block(d, i, j, n, t, τmax, a - 1)
        else
            a, b = column_block(d, i, j, n, t, τmax, b + 1)
        end
        jumped = true
        s += 1
    end
    (jumped || b > a) || return z
    za, zb = zw_level(d, i, j, a), zw_level(d, i, j, b + 1)
    return za + (1 - uniform_number(key, id, step, UNIFORM_COMPONENT)) * (zb - za)
end

@inline function diffuse(rw::RandomWalk{<:ModelDiffusivity}, grid, x, id, step, t, dt)
    d = rw.diffusivity
    h = abs(dt)
    ξ1, ξ2 = normal_pair(rw.key, id, step, 0)
    sh = sqrt(2 * d.kh_m2_s * h)
    xn, yn = d.kh_m2_s > 0 ? horizontal_step(grid, x[1], x[2], sh * ξ1, sh * ξ2) : (x[1], x[2])
    # Vertical: in the T column of the position after the advective step.
    g = d.grid
    (isfinite(x[1]) && isfinite(x[2]) && isfinite(x[3])) || return (xn, yn, x[3])
    i = floor(Int, clamp(x[1] + 0.5, -1.0, g.nx + 1.0))
    j = floor(Int, clamp(x[2] + 0.5, -1.0, g.ny + 1.0))
    (1 <= i <= g.nx && 1 <= j <= g.ny) || return (xn, yn, x[3])
    @inbounds g.tmask[i, j, 1] == 1 || return (xn, yn, x[3])
    return (xn, yn, vertical_diffusion(d, i, j, x[3], t, dt, rw.key, id, step))
end

uses_vertical_diffusion(rw::RandomWalk{<:ModelDiffusivity}) = true

# Devices: Kv windows mirrored on the device (attach_device!), WindowView's in kernels.
# The random walk is a kernel argument: its arrays (device grid, WindowView's)
# must be reachable by map_arrays, through which the KernelAbstractions
# extension converts them for the kernel (CuArray -> CuDeviceArray, Adapt).
const DIFFUSION_STRUCTS = Union{RandomWalk, ModelDiffusivity}
map_arrays(f, x::DIFFUSION_STRUCTS) =
    Base.typename(typeof(x)).wrapper(map(k -> map_arrays(f, getfield(x, k)), fieldnames(typeof(x)))...)

kernel_diffusion(rw, grid) = rw
kernel_diffusion(rw::RandomWalk{<:ModelDiffusivity}, grid) =
    RandomWalk(ModelDiffusivity(grid, kernel_view(rw.diffusivity.kv), kernel_view(rw.diffusivity.zw),
                                kernel_view(rw.diffusivity.e3w), kernel_view(rw.diffusivity.nwet),
                                rw.diffusivity.kh_m2_s, rw.diffusivity.mixing_ratio), rw.key)
