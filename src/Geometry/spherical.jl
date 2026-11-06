# Geometry on the sphere, using Cartesian unit vectors as an intermediate.
#
# Conventions:
# - longitude λ and latitude φ in degrees;
# - unit vector p = (cos φ cos λ, cos φ sin λ, sin φ);
# - local basis at p: east  e_λ = (-sin λ, cos λ, 0),
#                     north e_φ = (-sin φ cos λ, -sin φ sin λ, cos φ).
# Vectors are plain 3-tuples (no dependency, usable later in GPU kernels).

const Vec3 = NTuple{3, Float64}

@inline dot3(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
@inline cross3(a, b) = (a[2] * b[3] - a[3] * b[2],
                        a[3] * b[1] - a[1] * b[3],
                        a[1] * b[2] - a[2] * b[1])
@inline norm3(a) = sqrt(dot3(a, a))
@inline scale3(s, a) = (s * a[1], s * a[2], s * a[3])
@inline add3(a, b) = (a[1] + b[1], a[2] + b[2], a[3] + b[3])

"""
    lonlat_to_xyz(lon_deg, lat_deg) -> Vec3

Unit vector of the point (`lon_deg`, `lat_deg`).
"""
@inline function lonlat_to_xyz(lon_deg, lat_deg)
    sλ, cλ = sincosd(lon_deg)
    sφ, cφ = sincosd(lat_deg)
    return (cφ * cλ, cφ * sλ, sφ)
end

"""
    xyz_to_lonlat(p; lon_reference=0) -> (lon_deg, lat_deg)

Longitude and latitude of the (not necessarily normalised) vector `p`.
Longitude is returned in `[lon_reference - 180, lon_reference + 180)`.
"""
function xyz_to_lonlat(p; lon_reference = 0.0)
    lon = atand(p[2], p[1])
    lat = atand(p[3], hypot(p[1], p[2]))
    lon = lon_reference + mod(lon - lon_reference + 180, 360) - 180
    return lon, lat
end

"""
    east_north_basis(lon_deg, lat_deg) -> (e_east, e_north)
"""
@inline function east_north_basis(lon_deg, lat_deg)
    sλ, cλ = sincosd(lon_deg)
    sφ, cφ = sincosd(lat_deg)
    return (-sλ, cλ, 0.0), (-sφ * cλ, -sφ * sλ, cφ)
end

"""
    angular_distance(p, q) -> α [rad]

Angle between unit vectors `p` and `q`, accurate for all separations
(atan2 formulation, unlike acos of the dot product near 0 and π).
"""
@inline angular_distance(p, q) = atan(norm3(cross3(p, q)), dot3(p, q))

"""
    rotate_about_axis(p, axis, θ) -> Vec3

Rotate `p` by angle `θ` [rad] about the unit vector `axis`, counterclockwise
when looking from the tip of `axis` towards the origin (Rodrigues' formula).
"""
@inline function rotate_about_axis(p, axis, θ)
    s, c = sincos(θ)
    k_cross_p = cross3(axis, p)
    k_dot_p = dot3(axis, p)
    return add3(add3(scale3(c, p), scale3(s, k_cross_p)), scale3(k_dot_p * (1 - c), axis))
end

"""
    great_circle_distance(R, lon1, lat1, lon2, lat2) -> distance [m]

Distance along the sphere of radius `R` [m] between two points [deg].
"""
great_circle_distance(R, lon1, lat1, lon2, lat2) =
    R * angular_distance(lonlat_to_xyz(lon1, lat1), lonlat_to_xyz(lon2, lat2))

"""
    tangent_to_sphere(lon0, lat0, ξ, η) -> (lon, lat)

Exponential map at (lon0, lat0): the point reached by moving along a great
circle by the angle ρ = √(ξ² + η²) [rad] in the direction of the tangent
vector ξ e_east + η e_north (ξ, η in radians). Longitude is returned within
±180° of lon0.
"""
function tangent_to_sphere(lon0, lat0, ξ, η)
    ρ = hypot(ξ, η)
    ρ == 0 && return Float64(lon0), Float64(lat0)
    c = lonlat_to_xyz(lon0, lat0)
    e, n = east_north_basis(lon0, lat0)
    direction = add3(scale3(ξ / ρ, e), scale3(η / ρ, n))
    p = add3(scale3(cos(ρ), c), scale3(sin(ρ), direction))
    return xyz_to_lonlat(p; lon_reference = lon0)
end

"""
    sphere_to_tangent(lon0, lat0, lon, lat) -> (ξ, η) [rad]

Inverse of `tangent_to_sphere` (logarithmic map), for points closer than π.
"""
function sphere_to_tangent(lon0, lat0, lon, lat)
    c, p = lonlat_to_xyz(lon0, lat0), lonlat_to_xyz(lon, lat)
    ρ = angular_distance(c, p)
    ρ == 0 && return 0.0, 0.0
    t = add3(p, scale3(-dot3(c, p), c))            # component of p tangent at c
    e, n = east_north_basis(lon0, lat0)
    return ρ * dot3(t, e) / norm3(t), ρ * dot3(t, n) / norm3(t)
end
