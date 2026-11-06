# Numerical methods: interpolation, time stepping, boundaries

Code: `src/Fields`, `src/Interpolation`, `src/Advection`.

## Equations of motion

Positions: longitude λ, latitude φ [deg], depth z [m, positive downward].
Velocities: u eastward, v northward, w upward [m s-1].

    dλ/dt = (180/π) u / (R cos φ)
    dφ/dt = (180/π) v / R
    dz/dt = −w        (mode "3d")      dz/dt = 0   (mode "2d": constant depth)

R is the sphere radius (grid parameter, default 6 371 229 m), with no
correction for depth (thin shell). The equations are singular at the poles;
grids must not include them.

## Velocity interpolation: scheme `linear`

Each component is interpolated from its own C-grid points:

| Component | Horizontal points | Vertical levels |
|---|---|---|
| u | U (λᵢ + Δλ/2, φⱼ) | T levels |
| v | V (λᵢ, φⱼ + Δφ/2) | T levels |
| w | T columns | W levels (top faces), plus w = 0 at the bottom face |

- Trilinear in (λ, φ, z), using fractional indices on the regular grid
  (no search needed). Constant extrapolation outside the outermost points
  (above the first T level, beyond the last U column, …).
- Land values are used as stored (0 in NEMO output): velocities decrease
  linearly to zero towards land points.
- Linear in time between the two records that bracket t; no extrapolation
  outside the record range (error); a single record means a steady field.
- Error: exact for fields linear in each direction (bilinear in λ, φ);
  2nd order in grid spacing otherwise (measured below).

This scheme is not flux-consistent with the C-grid (unlike Parcels' C-grid
scheme, Delandmeter & van Sebille 2019, GMD 12, 3571–3584): the interpolated
velocity is not exactly non-divergent and its normal component at a coast is
not exactly 0. Another scheme can be added as a new `interpolation_scheme`
(see `src/Interpolation/linear.jl`).

## Tracer interpolation: scheme `masked_linear` (`src/Interpolation/masked.jl`)

Tracers (T points, T levels) are sampled at the particle positions at every
output time. Trilinear weights of the 8 surrounding T points are set to 0 on
land (tmask = 0) and renormalised, f = Σ_ocean w_k f_k / Σ_ocean w_k, then
the result is interpolated linearly in time. Land values (0 in NEMO output)
therefore never bias the sample near coasts; the value is NaN if every point
with non-zero weight is land. Exact for fields linear in each direction away
from land.

Measured on the vortex example (`examples/vortex_ensemble`, 0.1° grid, RK4,
20 days): the conserved tracer `angdist` (angular distance to the centre)
varies along trajectories by 5e-4° (median) to 3.5e-3° (max, ≈ 0.4 km),
the sum of the interpolation error of the tracer and the radial drift.

## Time window

Each field keeps only the records needed by the current step
(`FieldWindow`), loaded from a record source. The number of slots is
2 + ceil(|dt| / min record interval), so one step never needs more. A file
source (NEMO reader, later step) will make reading progressive in time.

## Time stepping

Synchronous fixed steps, t_n = t₀ + n dt, dt < 0 for backward advection.

| Name | Scheme | Order |
|---|---|---|
| `euler` | x₁ = x₀ + dt f(x₀, t) | 1 |
| `rk2` | midpoint: k₂ = f(x₀ + dt/2 k₁, t + dt/2), x₁ = x₀ + dt k₂ | 2 |
| `rk4` | classical Runge-Kutta | 4 |

Particles become active at the start of the step at which t_n equals their
release time (release times must lie on the clock; releases before the
start of the run are rejected). A particle released on land or outside the
domain is lost immediately.

## Sub-grid diffusion (`[diffusion]`, `src/Advection/diffusion.jl`)

Random walk, Itô form, depth z positive downward:

    dX_h = u_h dt + √(2 Kh) dW_h
    dz   = (−w + ∂Kv/∂z) dt + √(2 Kv) dW_z

Kh, Kv in m² s⁻¹ (constant for now; `kv_m2_s = 0`, `kh_m2_s = 0` disable
them). The drift ∂Kv/∂z (Visser 1997, Mar. Ecol. Prog. Ser. 158, 275–281)
vanishes for constant Kv and is already part of the interface for Kv read
from model files (planned, `kv_source`).

Scheme: after each deterministic step, increments ΔE, ΔN = √(2 Kh |Δt|) ξ
(converted to degrees at the current latitude) and Δz = √(2 Kv |Δt|) ξ +
∂Kv/∂z |Δt| are added, then boundary conditions are applied. Exact in
distribution for constant K; O(Δt) splitting error with advection. The same
walk is used backward in time.

Random numbers are counter-based: ξ is a function of (seed, member, label,
particle id, step, component) only (SplitMix64 finaliser, Steele et al.
2014; Box-Muller). Runs are bit-reproducible whatever the threads, parts or
particle order. Members get independent noise unless
`same_noise_for_all_members = true`.

With Kv > 0 the surface is reflecting by default (`surface = "auto"`):
reflection keeps a well-mixed distribution, clamping accumulates particles
at z = 0 (a warning is issued if `clamp` is chosen explicitly). Particles
reaching the bottom by diffusion are lost unless `bottom = "reflect"`.
Measured with both boundaries reflecting (H = 100 m, Kv = 10⁻² m² s⁻¹,
27.5 h, 20 000 particles initially uniform): the distribution stays uniform
(mean within 1 % of H/2, variance within 3 % of H²/12).

Measured (`test/test_diffusion.jl`, 20 000 particles, no flow):
var(ΔE)/(2 Kh T) = 1.002, var(ΔN)/(2 Kh T) = 0.999 (Kh = 100 m² s⁻¹, T = 1 day);
reflected walk E[z²]/(z₀² + 2 Kv T) = 1.003 (exact relation for a reflected
Gaussian walk); with clamping 3.3 % of the particles sit exactly at z = 0.

## Boundary behaviour (applied after each complete step)

| Boundary | Option | Behaviour |
|---|---|---|
| surface | `auto` (default) / `clamp` / `reflect` | z < 0 replaced by 0 (clamp) or −z (reflect); `auto` = reflect if Kv > 0, clamp otherwise; never lost |
| coast | `lost` | particle in a land column (land at the surface) |
| bottom | `lost` (default) / `reflect` | lost: below the bottom H of its water column, or in a land T cell of a column that is ocean at the surface (includes lateral contact with a bathymetry step); reflect: z ≥ H replaced by clamp(2H − z, 0, H⁻), which also lifts a particle entering a shallower column |
| open boundary | `lost` | outside the grid, non-finite position, or in an ocean T cell of the outermost row (where stencils end) |

A lost particle keeps its detected position and the time of detection (end
of the step), and is not advected any more. Contact is only checked at the
end of each step, so dt should be such that |u| dt < grid spacing.

## Measured accuracy (axisymmetric vortex, `test/test_advection.jl`, `enoch vortex-check`)

Gaussian vortex, Vmax = 1 m/s, αm = 1°, particle at α₀ = 1° (T = 6.99e5 s),
error after half a period:

| Exact velocity | steps | error [m] | ratio |
|---|---|---|---|
| euler | 200 / 400 / 800 | 5133 / 2566 / 1283 | 2.0, 2.0 |
| rk2 | 50 / 100 / 200 | 53.9 / 14.6 / 3.78 | 3.7, 3.85 |
| rk4 | 10 / 20 / 40 | 39.7 / 2.72 / 0.178 | 14.6, 15.3 |

Gridded velocity, RK4 with 400 steps: error 2052 / 535 / 139 / 35.8 m for
Δ = 0.2° / 0.1° / 0.05° / 0.025° (ratios 3.84, 3.85, 3.88: 2nd order).

One full period, Gaussian vortex with αm = 2° on a 0.1° grid, RK4, dt = 1 h
(`validation/axisymmetric_vortex/check_gaussian.toml`): position errors
185–556 m for α₀ = 0.5°–4°, i.e. 1.6e-4 to 5.3e-4 of the path length;
max radial drift 7–43 m. On a 0.05° grid: 49–144 m. With the exact velocity:
≈ 1 mm. Solid-body rotation (`check_solid_body.toml`, 3 periods): 0.2–2 m.

Backward runs give the same errors as forward runs in these checks: the
start points lie on the symmetry axis of the field and the C-grid points are
symmetric about it, so backward advection is the mirror image of forward
advection. The independent check is the forward-then-backward return test.

Threads: results are bit-identical with 1 and 4 threads (100 000 particles,
240 RK4 steps: 4.7 s with 1 thread, 1.3 s with 4, Apple M2).
