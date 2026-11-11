# Flux-preserving C-grid interpolation (scheme "cgrid_flux") on CROCO grids,
# after the C-grid scheme of Parcels v2 (Delandmeter & van Sebille 2019,
# Geosci. Model Dev.), in the index space (ξ, η, κ) of the advection.
#
# Cell (i, j, k): ξ ∈ [i − ½, i + ½], η ∈ [j − ½, j + ½], κ ∈ [k − 1, k].
# Volume fluxes through its faces [m³ s⁻¹], with CROCO's own discrete
# definitions (those of its continuity equation):
#   U(i + ½, j, k) = u · Hz_u · on_u,  Hz_u = (Hz(i) + Hz(i+1))/2,  on_u = 2/(pn(i) + pn(i+1))
#   V(i, j + ½, k) = v · Hz_v · om_v,  Hz_v = (Hz(j) + Hz(j+1))/2,  om_v = 2/(pm(j) + pm(j+1))
#   W(i, j, k)     = ω(k) / (pm pn)     at w level k (0 at the bottom and at the surface)
# and its volume J = Hz / (pm pn), where Hz = z_w(k) − z_w(k − 1) for the
# bathymetry h and the free surface ζ of the record. Fluxes through faces
# with a land side are 0 (masks).
# Velocity in the cell (index space), with a, b, c ∈ [0, 1] the position in
# the cell:
#   dξ/dt = [(1 − a) U(i − ½) + a U(i + ½)] / J
#   dη/dt = [(1 − b) V(j − ½) + b V(j + ½)] / J
#   dκ/dt = [(1 − c) W(k − 1) + c W(k)] / J
# Each component is linear along its own direction and constant across;
# the normal flux is continuous across faces. If the fluxes satisfy the
# discrete continuity equation (residual ≈ 10⁻⁵ of the face fluxes on the
# SWIO daily means, report-INSTRUCT10c), the velocity is divergence-free in
# index space with the density J: a uniform distribution stays uniform, and
# no particle crosses a land face, the bottom or the surface (in exact
# integration; time stepping can still overshoot).
# Fluxes and volumes are interpolated linearly in time (ratio formed at
# the particle). The free surface is interpolated as with "linear" (depth of
# the particles, surface boundary).

"""
    ThicknessCache()

Work arrays shared by the four flux record sources of a velocity: the layer
thicknesses Hz of the last record used (each record then reads ζ and
computes Hz once), ζ, and the raw record as read. Allocated once, at the
first load, and reused for every record (no temporary arrays per record).
A load holds the lock for its whole duration, so the sources may be read in
the background (they are then loaded one at a time; their files are read
one at a time anyway).
"""
mutable struct ThicknessCache
    record :: Int
    Hz :: Array{Float64, 3}
    zeta :: Array{Float64, 3}
    raw :: Vector{Float64}
    lock :: ReentrantLock
end
ThicknessCache() = ThicknessCache(0, zeros(0, 0, 0), zeros(0, 0, 0), Float64[], ReentrantLock())

"""
    CrocoFluxRecords(kind, source, zeta, grid, cache = ThicknessCache())

Records of the face fluxes (`kind` = :u, :v, :w; `source` = u, v or omega
records as read) or of the cell volumes (`kind` = :volume; `source` = zeta),
on (nx, ny, N) arrays (N + 1 levels for :w), computed with the free surface
of the same record (see the top of the file).
"""
struct CrocoFluxRecords{S1 <: AbstractRecordSource, S2 <: AbstractRecordSource, G <: CrocoGrid} <: AbstractRecordSource
    kind :: Symbol
    source :: S1
    zeta :: S2
    grid :: G
    size3 :: NTuple{3, Int}
    cache :: ThicknessCache
end

function CrocoFluxRecords(kind::Symbol, source, zeta, grid::CrocoGrid, cache = ThicknessCache())
    nx, ny, N = grid.nx, grid.ny, grid.nz
    expected = Dict(:u => (nx - 1, ny, N), :v => (nx, ny - 1, N), :w => (nx, ny, N + 1), :volume => (nx, ny, 1))
    haskey(expected, kind) || throw(ArgumentError("unknown flux record kind $kind"))
    record_size(source) == expected[kind] ||
        throw(DimensionMismatch("$kind records must have size $(expected[kind])"))
    record_size(zeta) == (nx, ny, 1) || throw(DimensionMismatch("zeta records must have size $((nx, ny, 1))"))
    record_times(source) == record_times(zeta) ||
        throw(ArgumentError("$kind and zeta records must have the same times"))
    size3 = kind == :w ? (nx, ny, N + 1) : (nx, ny, N)
    return CrocoFluxRecords(kind, source, zeta, grid, size3, cache)
end

Base.close(s::CrocoFluxRecords) = (close(s.source); close(s.zeta))
record_times(s::CrocoFluxRecords) = record_times(s.source)
record_size(s::CrocoFluxRecords) = s.size3

# Layer thicknesses Hz (nx, ny, N) [m] for the free surface ζ (0 on land).
layer_thickness(g::CrocoGrid, ζ) = layer_thickness!(zeros(g.nx, g.ny, g.nz), g, ζ)

function layer_thickness!(Hz, g::CrocoGrid, ζ)
    Threads.@threads for j in 1:g.ny
        for i in 1:g.nx
            if g.tmask[i, j, 1] != 1
                Hz[i, j, :] .= 0
                continue
            end
            h, z = g.h[i, j], ζ[i, j]
            for k in 1:g.nz
                Hz[i, j, k] = z_w(g, k, h, z) - z_w(g, k - 1, h, z)
            end
        end
    end
    return Hz
end

function load_record!(dest, s::CrocoFluxRecords, n)
    lock(s.cache.lock) do
        load_flux_record!(dest, s, n)
    end
    return dest
end

# Called with the cache lock held.
function load_flux_record!(dest, s::CrocoFluxRecords, n)
    g, c = s.grid, s.cache
    nx, ny, N = g.nx, g.ny, g.nz
    if size(c.Hz) != (nx, ny, N)
        c.Hz, c.zeta, c.raw, c.record = zeros(nx, ny, N), zeros(nx, ny, 1), zeros(nx * ny * (N + 1)), 0
    end
    if s.kind != :w && c.record != n
        c.record = 0                                   # Hz invalid if the computation fails
        load_record!(c.zeta, s.zeta, n)
        layer_thickness!(c.Hz, g, view(c.zeta, :, :, 1))
        c.record = n
    end
    Hz = c.Hz
    m = g.tmask
    e1, e2 = g.horizontal.e1.t, g.horizontal.e2.t      # pm = 1/e1, pn = 1/e2
    fill!(dest, 0)
    if s.kind == :volume
        Threads.@threads for k in 1:N
            for j in 1:ny, i in 1:nx
                dest[i, j, k] = m[i, j, 1] * Hz[i, j, k] / ((1 / e1[i, j]) * (1 / e2[i, j]))
            end
        end
        return dest
    end
    sz = record_size(s.source)
    raw = reshape(view(c.raw, 1:prod(sz)), sz)
    load_record!(raw, s.source, n)
    if s.kind == :u
        Threads.@threads for k in 1:N
            for j in 1:ny, i in 1:nx-1
                m[i, j, 1] * m[i+1, j, 1] == 1 || continue
                dest[i, j, k] = raw[i, j, k] * (Hz[i, j, k] + Hz[i+1, j, k]) / (1 / e2[i, j] + 1 / e2[i+1, j])
            end
        end
    elseif s.kind == :v
        Threads.@threads for k in 1:N
            for j in 1:ny-1, i in 1:nx
                m[i, j, 1] * m[i, j+1, 1] == 1 || continue
                dest[i, j, k] = raw[i, j, k] * (Hz[i, j, k] + Hz[i, j+1, k]) / (1 / e1[i, j] + 1 / e1[i, j+1])
            end
        end
    else                                   # :w, levels 0..N at k + 1; 0 at the bottom and the surface
        Threads.@threads for k in 1:N-1
            for j in 1:ny, i in 1:nx
                dest[i, j, k+1] = m[i, j, 1] * raw[i, j, k+1] / ((1 / e1[i, j]) * (1 / e2[i, j]))
            end
        end
    end
    # Non-finite values (fill values of the files on land) cannot remain.
    replace!(x -> isfinite(x) ? x : zero(x), dest)
    return dest
end

struct CrocoFluxVelocity{G <: CrocoGrid, U, V, W, J, Z}
    grid :: G
    u :: U              # U fluxes at u points (nx, ny, N; last column 0)
    v :: V              # V fluxes at v points
    w :: W              # W fluxes at w levels (nx, ny, N + 1)
    volume :: J         # cell volumes (nx, ny, N)
    zeta :: Z
end

"""
    CrocoFluxVelocity(grid, u_source, v_source, omega_source, zeta_source; nslots = 3,
                      eltype = Float64, prefetch = false)

Flux-preserving scheme ("cgrid_flux") from the CROCO records as read (same
sources as `CrocoVelocity`).
"""
function CrocoFluxVelocity(grid::CrocoGrid, u_source, v_source, omega_source, zeta_source;
                           nslots = 3, eltype = Float64, prefetch = false)
    window(s) = FieldWindow(s; nslots, eltype, prefetch)
    cache = ThicknessCache()
    return CrocoFluxVelocity(grid, window(CrocoFluxRecords(:u, u_source, zeta_source, grid, cache)),
                             window(CrocoFluxRecords(:v, v_source, zeta_source, grid, cache)),
                             window(CrocoFluxRecords(:w, omega_source, zeta_source, grid, cache)),
                             window(CrocoFluxRecords(:volume, zeta_source, zeta_source, grid, cache)),
                             window(zeta_source))
end

"""
    croco_velocity(grid, u, v, omega, zeta; interpolation = "linear", kwargs...)

`CrocoVelocity` ("linear") or `CrocoFluxVelocity` ("cgrid_flux").
"""
function croco_velocity(grid::CrocoGrid, sources...; interpolation = "linear", kwargs...)
    interpolation == "cgrid_flux" && return CrocoFluxVelocity(grid, sources...; kwargs...)
    return CrocoVelocity(grid, sources...; interpolation, kwargs...)
end

windows(vel::CrocoFluxVelocity) = (vel.u, vel.v, vel.w, vel.volume, vel.zeta)

function ensure_window!(vel::CrocoFluxVelocity, ta, tb)
    foreach(w -> ensure_window!(w, ta, tb), windows(vel))
    return vel
end

covers_time(vel::CrocoFluxVelocity, t) = all(w -> covers_time(w, t), windows(vel))

@inline free_surface(vel::CrocoFluxVelocity, ξ, η, t) = free_surface(vel.grid, vel.zeta, ξ, η, t)

# Value of a window at array index (i, j, k), linear in time.
@inline function at_time(w, i, j, k, t)
    s0, s1, a = time_weights(w, t)
    @inbounds f0 = w.data[i, j, k, s0]
    a == 0 && return Float64(f0)
    @inbounds return (1 - a) * f0 + a * w.data[i, j, k, s1]
end

@inline function velocity_at(vel::CrocoFluxVelocity, ξ, η, κ, t)
    g = vel.grid
    i = clamp(floor(Int, clamp(ξ + 0.5, -1e9, 1e9)), 2, g.nx - 1)
    j = clamp(floor(Int, clamp(η + 0.5, -1e9, 1e9)), 2, g.ny - 1)
    k = clamp(floor(Int, clamp(κ, -1e9, 1e9)) + 1, 1, g.nz)
    a = clamp(ξ - (i - 0.5), 0.0, 1.0)
    b = clamp(η - (j - 0.5), 0.0, 1.0)
    c = clamp(κ - (k - 1), 0.0, 1.0)
    J = at_time(vel.volume, i, j, k, t)
    J > 0 || return 0.0, 0.0, 0.0                    # land cell (intermediate stages only)
    dξ = ((1 - a) * at_time(vel.u, i - 1, j, k, t) + a * at_time(vel.u, i, j, k, t)) / J
    dη = ((1 - b) * at_time(vel.v, i, j - 1, k, t) + b * at_time(vel.v, i, j, k, t)) / J
    dκ = ((1 - c) * at_time(vel.w, i, j, k, t) + c * at_time(vel.w, i, j, k + 1, t)) / J
    return dξ, dη, dκ
end

@inline function state_tendency(g::CrocoGrid, velocity::CrocoFluxVelocity, three_d::Bool, ξ, η, κ, t)
    dξ, dη, dκ = velocity_at(velocity, ξ, η, κ, t)
    return (dξ, dη, three_d ? dκ : 0.0)
end
