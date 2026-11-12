# Uniformity diagnostic (validation of the advection scheme, CROCO and NEMO grids).
#
# Particles seeded uniformly per unit volume of water (seeding "uniform"
# with depth_reference = "free_surface") must stay uniform in an
# incompressible flow: the number of particles in a cell stays a Poisson
# variable of mean λ = ρ₀ V(t), with V(t) the water volume of the cell
# (it varies with the free surface) and ρ₀ the initial number per unit
# volume. Spurious convergence or divergence of the interpolated velocity
# appears as a departure of Σn / Σλ from 1 over groups of cells (classes:
# distance to the coast, top / bottom / interior layers), or as a variance
# of n − λ larger than λ (index of dispersion > 1).
# Only cells of a "core" region are used, far enough inside the seeded
# region that all the water found there at time t came from the seeded
# region (margin larger than the largest displacement, checked).
#
# Cells: ρ cells in index space, (i ± 1/2, j ± 1/2) horizontally and
# κ ∈ [k − 1, k] vertically; volume e1 e2 Hz at the ρ point, with
# Hz = z_w(k) − z_w(k − 1) for the bathymetry h and free surface ζ there.
# A particle is in the cell of its fractional indices (ξ, η, κ), with κ
# obtained from its depth with the interpolated h and ζ (as in the
# advection).

"""
    cell_volumes(grid::CrocoGrid, zeta) -> Array{Float64, 3}

Water volume [m³] of the ρ cells (nx, ny, N) for the free surface `zeta`
(nx, ny) [m]; 0 on land.
"""
function cell_volumes(g::CrocoGrid, zeta)
    e1, e2 = g.horizontal.e1.t, g.horizontal.e2.t
    V = zeros(g.nx, g.ny, g.nz)
    for j in 1:g.ny, i in 1:g.nx
        g.tmask[i, j, 1] == 1 || continue
        h, ζ = g.h[i, j], zeta[i, j]
        for k in 1:g.nz
            V[i, j, k] = e1[i, j] * e2[i, j] * (z_w(g, k, h, ζ) - z_w(g, k - 1, h, ζ))
        end
    end
    return V
end

"""
    particle_cell(grid::CrocoGrid, zeta_window, lon, lat, depth, t) -> (i, j, k, κ)

Cell of a particle (i = 0 outside the grid or on land); κ its vertical
index coordinate (0 at the bottom, N at the surface).
"""
function particle_cell(g::CrocoGrid, zeta, lon, lat, depth, t)
    (isfinite(lon) && isfinite(lat) && isfinite(depth)) || return 0, 0, 0, NaN
    ξ, η = grid_state(g, lon, lat)
    i, j, _ = tcell_index(g, ξ, η, 0.0)
    (1 <= i <= g.nx && 1 <= j <= g.ny && g.tmask[i, j, 1] == 1) || return 0, 0, 0, NaN
    κ = kappa_of_z(g, -depth, bathymetry(g, ξ, η), free_surface(g, zeta, ξ, η, t))
    return i, j, clamp(floor(Int, κ) + 1, 1, g.nz), κ
end

"""
    particle_cell(grid::CurvilinearCGrid, velocity::NemoFluxVelocity, lon, lat, depth) -> (i, j, k, κ)

Cell of a particle on a NEMO grid with the vertical coordinate of the
flux-preserving scheme (i = 0 outside the grid or on land); volumes:
`velocity.volume` (e1t e2t e3t_0).
"""
function particle_cell(g::CurvilinearCGrid, vel::NemoFluxVelocity, lon, lat, depth)
    (isfinite(lon) && isfinite(lat) && isfinite(depth)) || return 0, 0, 0, NaN
    ξ, η = grid_state(g, lon, lat)
    i, j, _ = tcell_index(g, ξ, η, 0.0)
    (1 <= i <= g.nx && 1 <= j <= g.ny && g.tmask[i, j, 1] == 1) || return 0, 0, 0, NaN
    κ = nemo_kappa(vel, ξ, η, depth)
    return i, j, clamp(floor(Int, κ) + 1, 1, g.nz), κ
end

"""
    coast_distance(mask) -> Matrix{Int}

Distance in cells (Chebyshev: diagonal neighbours at distance 1) from each
ocean cell to the nearest land cell (mask 0); 0 on land, typemax(Int) if
there is no land.
"""
function coast_distance(mask)
    nx, ny = size(mask)
    d = fill(typemax(Int), nx, ny)
    queue = Tuple{Int, Int}[]
    for j in 1:ny, i in 1:nx
        mask[i, j] == 0 && (d[i, j] = 0; push!(queue, (i, j)))
    end
    head = 1
    while head <= length(queue)
        i, j = queue[head]; head += 1
        for dj in -1:1, di in -1:1
            a, b = i + di, j + dj
            (1 <= a <= nx && 1 <= b <= ny && d[a, b] == typemax(Int)) || continue
            d[a, b] = d[i, j] + 1
            push!(queue, (a, b))
        end
    end
    return d
end

"""
    UniformityStats

Sums over the cells of one class: particles Σn, expected Σλ, Σ(n − λ)²
and Σλ over the cells with λ ≥ `min_lambda` (index of dispersion), and
number of cells.
"""
mutable struct UniformityStats
    n :: Float64
    expected :: Float64
    sq :: Float64
    lambda_disp :: Float64
    cells :: Int
end
UniformityStats() = UniformityStats(0.0, 0.0, 0.0, 0.0, 0)

"""Ratio Σn / Σλ (1 for a uniform distribution) and its Poisson standard error."""
density_ratio(s::UniformityStats) = (s.n / s.expected, sqrt(s.n) / s.expected)
"""Index of dispersion Σ(n − λ)² / Σλ over the cells with λ ≥ min_lambda (1 for Poisson)."""
dispersion(s::UniformityStats) = s.sq / s.lambda_disp

"""
    uniformity_stats(counts, volumes, rho0, classes, nclasses; min_lambda = 5) -> Vector{UniformityStats}

Statistics per class: `classes[i, j, k]` ∈ 1..nclasses (0: cell not used).
"""
function uniformity_stats(counts, volumes, rho0, classes, nclasses; min_lambda = 5)
    stats = [UniformityStats() for _ in 1:nclasses]
    for I in eachindex(counts)
        c = classes[I]
        (c == 0 || volumes[I] <= 0) && continue
        λ, n = rho0 * volumes[I], counts[I]
        s = stats[c]
        s.n += n; s.expected += λ; s.cells += 1
        if λ >= min_lambda
            s.sq += (n - λ)^2; s.lambda_disp += λ
        end
    end
    return stats
end
