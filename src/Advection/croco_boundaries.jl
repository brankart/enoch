# Bottom boundary on CROCO grids (included after boundaries.jl).

# Bottom = bathymetry at the particle position (terrain-following grid: no
# land cells below the ocean surface).
@inline function apply_bottom(bc::BoundaryConditions, g::CrocoGrid, ξ, η, depth)
    bc.bottom === :reflect || return depth
    (isfinite(ξ) && isfinite(η) && isfinite(depth)) || return depth
    H = bathymetry(g, ξ, η)
    depth < H && return depth
    return clamp(2H - depth, 0.0, prevfloat(H))
end
