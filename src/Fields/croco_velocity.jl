# Velocity of CROCO output on its s-coordinate grid (see src/Grids/croco_grid.jl).
#
# State tendency of a particle at (ξ, η, κ):
#   dξ/dt = u · pm,   dη/dt = v · pn,   dκ/dt = ω / (∂z/∂κ)
# u, v: grid-oriented components (along ξ, η) at u, v points on ρ levels;
# ω ("omega"): velocity through the moving s-surfaces [m s⁻¹] at w levels
# (ω = 0 at the bottom and at the surface). ω is read from the files, not
# reconstructed from continuity. The ratios are formed when a record is
# loaded: u·umask·pm_u, v·vmask·pn_v (pm_u, pn_v: averages of the
# neighbouring ρ values), and ω / (∂z/∂κ) with ∂z/∂κ computed from the ζ of
# the same record. All are interpolated with the `linear` scheme in index
# space (ξ, η, κ), linearly in time. The free surface ζ is interpolated
# (ocean ρ points only) for the depth of particles and the surface boundary.

"""
    PaddedRecords(source, size3)

Records of `source` placed at the start of arrays of size `size3`, padded
with zeros (CROCO u, v arrays are one point shorter than ρ arrays).
"""
struct PaddedRecords{S <: AbstractRecordSource} <: AbstractRecordSource
    source :: S
    size3 :: NTuple{3, Int}
end

Base.close(s::PaddedRecords) = close(s.source)
record_times(s::PaddedRecords) = record_times(s.source)
record_size(s::PaddedRecords) = s.size3
function load_record!(dest, s::PaddedRecords, n)
    fill!(dest, 0)
    nx, ny, nz = record_size(s.source)
    load_record!(view(dest, 1:nx, 1:ny, 1:nz), s.source, n)
    return dest
end

"""
    CrocoOmegaRecords(omega, zeta, grid)

Records of dκ/dt = ω / (∂z/∂κ) [s⁻¹] at w levels (0 on land), computed with
the free surface of the same record.
"""
struct CrocoOmegaRecords{S1 <: AbstractRecordSource, S2 <: AbstractRecordSource, G <: CrocoGrid} <: AbstractRecordSource
    omega :: S1
    zeta :: S2
    grid :: G
    function CrocoOmegaRecords(omega::S1, zeta::S2, grid::G) where {S1, S2, G <: CrocoGrid}
        record_size(omega) == (grid.nx, grid.ny, grid.nz + 1) ||
            throw(DimensionMismatch("omega records must have size $((grid.nx, grid.ny, grid.nz + 1))"))
        record_size(zeta) == (grid.nx, grid.ny, 1) ||
            throw(DimensionMismatch("zeta records must have size $((grid.nx, grid.ny, 1))"))
        record_times(omega) == record_times(zeta) ||
            throw(ArgumentError("omega and zeta must have the same time records"))
        return new{S1, S2, G}(omega, zeta, grid)
    end
end

Base.close(s::CrocoOmegaRecords) = (close(s.omega); close(s.zeta))
record_times(s::CrocoOmegaRecords) = record_times(s.omega)
record_size(s::CrocoOmegaRecords) = record_size(s.omega)
function load_record!(dest, s::CrocoOmegaRecords, n)
    g = s.grid
    load_record!(dest, s.omega, n)
    ζ = zeros(g.nx, g.ny, 1)
    load_record!(ζ, s.zeta, n)
    Threads.@threads for j in 1:g.ny
        for i in 1:g.nx
            if g.tmask[i, j, 1] == 0
                dest[i, j, :] .= 0
                continue
            end
            h, z = g.h[i, j], ζ[i, j, 1]
            for k in 0:g.nz
                dest[i, j, k+1] /= dz_dkappa_w(g, k, h, z)
            end
        end
    end
    return dest
end

struct CrocoVelocity{G <: CrocoGrid, U, V, W, Z, I}
    grid :: G
    u :: U
    v :: V
    w :: W              # dκ/dt at w levels
    zeta :: Z
    scheme :: I
end

"""
    CrocoVelocity(grid, u_source, v_source, omega_source, zeta_source; nslots = 3,
                  interpolation = "linear", eltype = Float64, prefetch = false)

Sources as read from CROCO files: u (nx − 1, ny, N), v (nx, ny − 1, N),
omega (nx, ny, N + 1), zeta (nx, ny, 1).
"""
function CrocoVelocity(grid::CrocoGrid, u_source, v_source, omega_source, zeta_source;
                       nslots = 3, interpolation = "linear", eltype = Float64, prefetch = false)
    nx, ny, N = grid.nx, grid.ny, grid.nz
    record_size(u_source) == (nx - 1, ny, N) ||
        throw(DimensionMismatch("u records must have size $((nx - 1, ny, N))"))
    record_size(v_source) == (nx, ny - 1, N) ||
        throw(DimensionMismatch("v records must have size $((nx, ny - 1, N))"))
    umask, vmask = point_mask(grid, :u), point_mask(grid, :v)
    hz = grid.horizontal
    fu = [umask[i, j, k] / hz.e1.u[i, j] for i in 1:nx, j in 1:ny, k in 1:N]     # umask · pm_u
    fv = [vmask[i, j, k] / hz.e2.v[i, j] for i in 1:nx, j in 1:ny, k in 1:N]     # vmask · pn_v
    u = ScaledRecords(PaddedRecords(u_source, (nx, ny, N)), fu)
    v = ScaledRecords(PaddedRecords(v_source, (nx, ny, N)), fv)
    w = CrocoOmegaRecords(omega_source, zeta_source, grid)
    window(s) = FieldWindow(s; nslots, eltype, prefetch)
    return CrocoVelocity(grid, window(u), window(v), window(w), window(zeta_source),
                         interpolation_scheme(interpolation))
end

function ensure_window!(vel::CrocoVelocity, ta, tb)
    foreach(w -> ensure_window!(w, ta, tb), (vel.u, vel.v, vel.w, vel.zeta))
    return vel
end

windows(vel::CrocoVelocity) = (vel.u, vel.v, vel.w, vel.zeta)

covers_time(vel::CrocoVelocity, t) = all(w -> covers_time(w, t), (vel.u, vel.v, vel.w, vel.zeta))

@inline function velocity_at(vel::CrocoVelocity, ξ, η, κ, t)
    g = vel.grid
    u = interpolate_component(vel.u, g, (0.5, 0.0), g.depth_t_m, false, ξ, η, κ, t)
    v = interpolate_component(vel.v, g, (0.0, 0.5), g.depth_t_m, false, ξ, η, κ, t)
    w = interpolate_component(vel.w, g, (0.0, 0.0), g.depth_w_m, false, ξ, η, κ, t)
    return u, v, w
end

"""Free surface ζ [m] at (ξ, η, t), from ocean ρ points only (0 if none)."""
@inline free_surface(vel::CrocoVelocity, ξ, η, t) = free_surface(vel.grid, vel.zeta, ξ, η, t)

"""
    free_surface(grid, zeta_window, ξ, η, t)

Same, from a time window of the ζ records (bilinear on ocean ρ points,
linear in time).
"""
@inline function free_surface(g::CrocoGrid, zeta, ξ, η, t)
    i0, fx, j0, fy = horizontal_index(g, (0.0, 0.0), ξ, η)
    s0, s1, a = time_weights(zeta, t)
    z0 = masked_trilinear(zeta.data, s0, g.tmask, i0, fx, j0, fy, 1, 0.0)
    z = a == 0 ? z0 : (1 - a) * z0 + a * masked_trilinear(zeta.data, s1, g.tmask, i0, fx, j0, fy, 1, 0.0)
    return isfinite(z) ? z : 0.0
end

@inline function state_tendency(g::CrocoGrid, velocity::CrocoVelocity, three_d::Bool, ξ, η, κ, t)
    dξ, dη, dκ = velocity_at(velocity, ξ, η, κ, t)
    return (dξ, dη, three_d ? dκ : 0.0)
end
