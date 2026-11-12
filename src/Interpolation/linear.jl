# "linear" interpolation scheme: each velocity component is interpolated
# trilinearly (longitude, latitude, depth) from its own C-grid points, then
# linearly in time:
#   u from U points on T levels, v from V points on T levels,
#   w from W levels, with w = 0 at the bottom face (depth_bottom_m).
# Land values are used as stored (0 in NEMO output), so velocities decrease
# linearly to 0 towards land points. This scheme is not flux-consistent;
# the flux-preserving scheme "cgrid_flux" exists for CROCO and NEMO
# curvilinear grids (src/Fields/croco_flux_velocity.jl,
# src/Fields/nemo_flux_velocity.jl).
#
# To add a scheme: define `struct MyScheme end`, a method
# `interpolation_scheme(::Val{:myscheme}) = MyScheme()` and
# `velocity_at(::MyScheme, vel, lon, lat, depth, t)`.

struct LinearInterpolation end

interpolation_scheme(name::AbstractString) = interpolation_scheme(Val(Symbol(name)))
interpolation_scheme(::Val{:linear}) = LinearInterpolation()
interpolation_scheme(::Val{:cgrid_flux}) =
    throw(ArgumentError("interpolation \"cgrid_flux\" is implemented for CROCO and NEMO curvilinear grids only " *
                        "(src/Fields/croco_flux_velocity.jl, src/Fields/nemo_flux_velocity.jl)"))
interpolation_scheme(::Val{S}) where {S} =
    throw(ArgumentError("unknown interpolation scheme '$S'"))

# Trilinear interpolation of data[:, :, :, slot]. Level index k0 + 1 == nz + 1
# (only possible for W fields) designates the bottom, where the value is 0.
@inline function trilinear(data, slot, i0, fx, j0, fy, k0, fz)
    nz = size(data, 3)
    k1 = min(k0 + 1, nz + 1)
    value = 0.0
    for (k, wz) in ((k0, 1 - fz), (k1, fz))
        (wz == 0 || k > nz) && continue
        @inbounds value += wz * ((1 - fx) * (1 - fy) * data[i0, j0, k, slot] +
                                 fx * (1 - fy) * data[i0+1, j0, k, slot] +
                                 (1 - fx) * fy * data[i0, j0+1, k, slot] +
                                 fx * fy * data[i0+1, j0+1, k, slot])
    end
    return value
end

# `window`: a FieldWindow, or its WindowView in device code.
@inline function interpolate_component(window, g::CGrid, offset,
                                       levels, bottom_zero, lon, lat, depth, t)
    i0, fx, j0, fy = horizontal_index(g, offset, lon, lat)
    if bottom_zero
        # W levels extended with the bottom face, where w = 0.
        k0, fz = depth >= g.depth_bottom_m ? (g.nz, 1.0) :
                 depth >= levels[end] ? (g.nz, (depth - levels[end]) / (g.depth_bottom_m - levels[end])) :
                 vertical_index(levels, depth)
    else
        k0, fz = vertical_index(levels, depth)
    end
    s0, s1, a = time_weights(window, t)
    f0 = trilinear(window.data, s0, i0, fx, j0, fy, k0, fz)
    a == 0 && return f0
    return (1 - a) * f0 + a * trilinear(window.data, s1, i0, fx, j0, fy, k0, fz)
end

@inline velocity_at(vel::GriddedVelocity, lon, lat, depth, t) =
    velocity_at(vel.scheme, vel, lon, lat, depth, t)

@inline function velocity_at(::LinearInterpolation, vel::GriddedVelocity, lon, lat, depth, t)
    g = vel.grid
    u = interpolate_component(vel.u, g, (0.5, 0.0), g.depth_t_m, false, lon, lat, depth, t)
    v = interpolate_component(vel.v, g, (0.0, 0.5), g.depth_t_m, false, lon, lat, depth, t)
    w = interpolate_component(vel.w, g, (0.0, 0.0), g.depth_w_m, true, lon, lat, depth, t)
    return u, v, w
end
