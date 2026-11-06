# Analytic axisymmetric vortex on the sphere (test case for interpolation and
# advection).
#
# Let c be the unit vector of the vortex centre, p the unit vector of a point,
# α = angle(c, p) its angular distance to the centre [rad] and R the Earth
# radius [m]. The velocity field is a rotation about the axis c,
#
#     v(p) = s ω(α) R (c × p),        |v| = V(α) = |ω(α)| R sin α,
#
# with angular velocity ω(α) [rad s-1] depending on α only and s = +1 for a
# counterclockwise rotation seen from above the sea surface (cyclonic in the
# northern hemisphere), s = -1 for clockwise. Consequences (exact):
# - zero radial velocity (v · ∇α = 0) and zero vertical velocity;
# - horizontally non-divergent;
# - every particle stays on the small circle α = α0, at the constant speed
#   V(α0), and comes back to its starting point after the period
#       T(α0) = 2π / |ω(α0)|.
# - Position at time t: p(t) = rotation of p(0) about c by angle s ω(α0) t.
#
# The velocity is independent of depth and time.
#
# Angular velocity profiles:
# - SolidBodyRotation(period_s):  ω = 2π / period_s, same period everywhere.
# - GaussianVortex(max_speed_m_s, radius_max_deg):
#       V(α) = Vmax (α/αm) exp((1 - (α/αm)²)/2),
#   maximal speed Vmax at α = αm, V → 0 at the centre and far away;
#   ω(α) = V(α) / (R sin α), finite at α = 0.
# Note: neither profile gives velocity components that are linear in
# (λ, φ), so interpolation on the lon-lat grid is not exact for either.

abstract type AbstractVortexProfile end

struct SolidBodyRotation <: AbstractVortexProfile
    period_s :: Float64
end

struct GaussianVortex <: AbstractVortexProfile
    max_speed_m_s :: Float64
    radius_max_deg :: Float64
end

struct AxisymmetricVortex{P <: AbstractVortexProfile}
    center_lon_deg :: Float64
    center_lat_deg :: Float64
    center :: Vec3
    profile :: P
    sense :: Int          # +1 counterclockwise, -1 clockwise
    earth_radius_m :: Float64
end

"""
    AxisymmetricVortex(; center_lon_deg, center_lat_deg, profile,
                         rotation = "counterclockwise",
                         earth_radius_m = DEFAULT_EARTH_RADIUS_M)
"""
function AxisymmetricVortex(; center_lon_deg, center_lat_deg, profile::AbstractVortexProfile,
                              rotation = "counterclockwise",
                              earth_radius_m = DEFAULT_EARTH_RADIUS_M)
    -90 <= center_lat_deg <= 90 || throw(ArgumentError("center_lat_deg must be in [-90, 90]"))
    sense = rotation == "counterclockwise" ? 1 :
            rotation == "clockwise" ? -1 :
            throw(ArgumentError("rotation must be \"counterclockwise\" or \"clockwise\""))
    earth_radius_m > 0 || throw(ArgumentError("earth_radius_m must be positive"))
    check_profile(profile)
    return AxisymmetricVortex(Float64(center_lon_deg), Float64(center_lat_deg),
                              lonlat_to_xyz(center_lon_deg, center_lat_deg),
                              profile, sense, Float64(earth_radius_m))
end

check_profile(p::SolidBodyRotation) =
    p.period_s > 0 || throw(ArgumentError("period_s must be positive"))
check_profile(p::GaussianVortex) =
    p.max_speed_m_s > 0 && 0 < p.radius_max_deg < 90 ||
        throw(ArgumentError("max_speed_m_s must be > 0 and radius_max_deg in (0, 90)"))

"""
    angular_velocity(profile, α, R) -> ω ≥ 0 [rad s-1]

Magnitude of the angular velocity at angular distance `α` [rad] from the centre.
"""
angular_velocity(p::SolidBodyRotation, α, R) = 2π / p.period_s

function angular_velocity(p::GaussianVortex, α, R)
    αm = deg2rad(p.radius_max_deg)
    s = α / αm
    # V / (R sin α) written with α / sin α to remain finite at α = 0.
    return p.max_speed_m_s / (R * αm) * exp((1 - s^2) / 2) * alpha_over_sin(α)
end

@inline alpha_over_sin(α) = abs(α) < 1e-6 ? 1 + α^2 / 6 : α / sin(α)

"""Angular distance [rad] of (`lon_deg`, `lat_deg`) to the vortex centre."""
angular_distance(v::AxisymmetricVortex, lon_deg, lat_deg) =
    angular_distance(v.center, lonlat_to_xyz(lon_deg, lat_deg))

"""Signed angular velocity s ω [rad s-1] at (`lon_deg`, `lat_deg`)."""
signed_angular_velocity(v::AxisymmetricVortex, lon_deg, lat_deg) =
    v.sense * angular_velocity(v.profile, angular_distance(v, lon_deg, lat_deg), v.earth_radius_m)

"""
    velocity(v, lon_deg, lat_deg) -> (u_east, v_north) [m s-1]
"""
function velocity(v::AxisymmetricVortex, lon_deg, lat_deg)
    vel = velocity_vector(v, lonlat_to_xyz(lon_deg, lat_deg))
    e_east, e_north = east_north_basis(lon_deg, lat_deg)
    return dot3(vel, e_east), dot3(vel, e_north)
end

"""
    velocity_vector(v, p) -> Vec3 [m s-1]

Velocity at the unit vector `p`, in geographic Cartesian components.
"""
function velocity_vector(v::AxisymmetricVortex, p)
    ω = v.sense * angular_velocity(v.profile, angular_distance(v.center, p), v.earth_radius_m)
    return scale3(ω * v.earth_radius_m, cross3(v.center, p))
end

"""Speed V(α) [m s-1] at (`lon_deg`, `lat_deg`)."""
function speed(v::AxisymmetricVortex, lon_deg, lat_deg)
    α = angular_distance(v, lon_deg, lat_deg)
    return angular_velocity(v.profile, α, v.earth_radius_m) * v.earth_radius_m * sin(α)
end

"""
    rotation_period(v, lon_deg, lat_deg) -> T [s]

Time for a particle starting at (`lon_deg`, `lat_deg`) to complete one circle.
"""
rotation_period(v::AxisymmetricVortex, lon_deg, lat_deg) =
    2π / angular_velocity(v.profile, angular_distance(v, lon_deg, lat_deg), v.earth_radius_m)

"""
    analytic_position(v, lon0_deg, lat0_deg, t_s) -> (lon_deg, lat_deg)

Exact position at time `t_s` [s] (negative for backward in time) of the
particle located at (`lon0_deg`, `lat0_deg`) at t = 0. Longitude is returned
within ±180° of `lon0_deg`.
"""
function analytic_position(v::AxisymmetricVortex, lon0_deg, lat0_deg, t_s)
    p0 = lonlat_to_xyz(lon0_deg, lat0_deg)
    θ = signed_angular_velocity(v, lon0_deg, lat0_deg) * t_s
    return xyz_to_lonlat(rotate_about_axis(p0, v.center, θ); lon_reference = lon0_deg)
end

"""
    vortex_profile(name, params) -> AbstractVortexProfile

Build a profile from its name and the `[vortex]` parameter section.
Add a method `vortex_profile(::Val{:newname}, params)` for a new profile.
"""
vortex_profile(name::AbstractString, params) = vortex_profile(Val(Symbol(name)), params)
vortex_profile(::Val{:solid_body}, params) = SolidBodyRotation(params["period_s"])
vortex_profile(::Val{:gaussian}, params) =
    GaussianVortex(params["max_speed_m_s"], params["radius_max_deg"])
vortex_profile(::Val{P}, params) where {P} =
    throw(ArgumentError("unknown vortex profile '$P'"))
