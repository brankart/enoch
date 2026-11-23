# Numerical methods: interpolation, time stepping, boundaries

Code: `src/Fields`, `src/Interpolation`, `src/Advection`.

## Coordinates

For all grid types, particle positions are written to the files as longitude
λ, latitude φ [deg] and depth z [m, positive downward]. The motion is
integrated in the coordinates of the grid type:

| Grid type | Integrated coordinates | Section |
|---|---|---|
| `regular_lonlat` (the default; analytic test cases and model output on regular grids) | λ, φ, z | below |
| `curvilinear` (NEMO, e.g. MED12) | grid indices ξ, η, and z | "Curvilinear grids" |
| `croco` (s-coordinates) | grid indices ξ, η, and the fractional w-level index κ | "CROCO grids" |

## Regular lon-lat grids (`grid_type = "regular_lonlat"`)

Velocities: u eastward, v northward, w upward [m s-1].

    dλ/dt = (180/π) u / (R cos φ)
    dφ/dt = (180/π) v / R
    dz/dt = −w        (mode "3d")      dz/dt = 0   (mode "2d": constant depth)

R is the sphere radius (grid parameter, default 6 371 229 m), with no
correction for depth (thin shell). The equations are singular at the poles;
grids must not include them.

## Curvilinear grids (`grid_type = "curvilinear"`, `src/Grids/curvilinear_cgrid.jl`)

NEMO grids such as ORCA extractions (MED12) are orthogonal curvilinear grids:
longitude varies along j and latitude along i (up to 0.9° and 3.3° across
MED12), and NEMO's u, v are the components along the grid directions i, j,
not eastward/northward. Particles are therefore advected in index space:

    dξ/dt = u / e1u,   dη/dt = v / e2v,   dz/dt = −w

with (ξ, η) the fractional T-point indices (ξ = i at T(i, j)). The ratios
u·umask/e1u and v·vmask/e2v (s⁻¹) are formed when a record is loaded and
interpolated with the `linear` scheme in index space; no vector rotation is
involved. Masks are applied on load, so land values of the files (0, fill
values or NaN) never enter the interpolation.

- **Positions.** (lon, lat) at (ξ, η) is the bilinear interpolation of the
  T-point coordinates; the inverse (`locate`) solves the bilinear map in a
  cell by Newton iteration and walks across cells from a lookup table
  (round trip 6e-13 index units, 1.3 µs per point on MED12).
- **Diffusion.** Increments ΔE, ΔN [m] along i, j become Δξ = ΔE/e1t,
  Δη = ΔN/e2t (orthogonal grid; e1t, e2t interpolated at the position).
- **Vertical.** Reference z-levels (gdept_1d, gdepw_1d) are used for
  interpolation; each water column has its own bottom H = Σ tmask e3t_0
  (partial bottom cells) for the bottom boundary. In a partial bottom cell,
  w still vanishes at the reference depth of the next W level, slightly
  below H (approximation of the simple scheme). Fixed level depths are
  assumed (no variable volume, z*): to be confirmed for the MED12 runs.
- **Time.** 5-day mean fields are interpolated linearly between the centres
  of the averaging intervals (time_counter).

Validation on a rotated lon-lat grid (tilt 30°, curvilinear in geographic
coordinates, exact scale factors and grid directions), Gaussian vortex,
RK4, one period: position errors 66–835 m on a 0.1° grid and 9–212 m on a
0.05° grid (ratios 3.8–4.0: 2nd order), radial drift < 7 m;
diffusion variance 4 Kh T within 3 %; file-based runs bit-identical to
in-memory runs (`test/test_curvilinear.jl`).

Checks on the real MED12 fields (`examples/nemo_med12/checks.jl`, 6000
particles): one 60 s Euler step reproduces |(u, v)| dt with relative error
7e-5 (median, max 9e-4) and the direction of (u, v) relative to the grid
axis within 0.004° (median, max 0.04°); 5 days forward + 5 days backward
(RK4, Δt = 900 s) return within 2e-7 m (median, max 0.4 mm) for a median
net displacement of 28.5 km; members 001 and 002 separate by 0.7–5.9 km
(median per site) in 5 days. These files (27 June – 6 July 1979) start
just after the end of the ensemble perturbation, when the velocities of the
members are still very close: this separation is not a typical value of the
spread between members.

## CROCO grids (`grid_type = "croco"`, `src/Grids/croco_grid.jl`, `src/Fields/croco_velocity.jl`)

Horizontal: as for curvilinear grids, with ρ points as T points and
e1 = 1/pm, e2 = 1/pn; u, v are the grid-oriented components (along ξ, η).

Vertical: terrain-following s-coordinate, N levels, Vtransform 1 or 2:

    Vtransform 2:  z = ζ + (ζ + h) (hc s + h C(s)) / (hc + h)
    Vtransform 1:  z0 = hc (s − C) + h C,  z = z0 + ζ (1 + z0/h)

The vertical state of a particle is κ, the fractional w-level index
(κ = 0 at the bottom, N at the surface); z(κ) is linear between w levels,
with h and ζ interpolated at the particle position (ζ from ocean ρ points
only). Equations of motion in (ξ, η, κ):

    dξ/dt = u pm,   dη/dt = v pn,   dκ/dt = ω / (∂z/∂κ)

where ω (`omega` in CROCO output) is the velocity [m s⁻¹] through the
moving s-surfaces, read from the files (not reconstructed from continuity),
and ∂z/∂κ is the distance between the ρ levels around each w level,
computed with the ζ of the same record. The physical depth (−z, relative to
the geoid) is derived after each step; the surface boundary acts at depth
−ζ and the bottom at the interpolated bathymetry h. In 2d mode the depth
is kept constant (κ adjusts to the local s-levels). Tracers are
interpolated in (ξ, η, κ) on ρ levels.

Interpretation of `omega`, checked on the SWIO files: the true vertical
velocity `w` written by CROCO is reproduced by ω + u ∂z/∂x|s + v ∂z/∂y|s +
∂z/∂t|s with correlation 0.93 (ω alone: 0.47).

Validation on synthetic CROCO files (`test/test_croco.jl`; rotated grid
tilted 20°, bathymetry 200–1200 m, 20 levels): horizontal half-period
errors 3070 / 818 / 206 m for Δ = 0.2° / 0.1° / 0.05° (2nd order) with κ
conserved to 1e-12 when ω = 0 (the particle follows its s-surface: depth
100 → 89 m over the sloping bottom); exact displacement of s-levels by a
time-varying ζ; exact κ(t) = κ₀ + c t for ω = c ∂z/∂κ; file-based runs
bit-identical to in-memory runs; tracers sampled on s-levels.

Checks on the real SWIO fields (`examples/croco_swio/checks.jl`, 6000
particles at 20 m): one 60 s Euler step reproduces |(u, v)| dt with
relative error 7e-5 (median, max 3e-4) and the direction within 0.002°
(median, max 0.03°); the particle vertical velocity matches the true
vertical velocity `w` diagnosed by CROCO with correlation 0.997 and
regression slope 1.002 (rms difference 3.6e-6 m s⁻¹ for rms w 3.8e-5);
4 days forward + backward return within 2e-5 m (median, max 9 cm) for a
median displacement of 93 km.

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
not exactly 0. On CROCO and NEMO curvilinear grids, `cgrid_flux` (below) is.

### Measured: uniformity and coastal losses (SWIO, `validation/uniformity_swio`)

Particles seeded uniformly per unit volume of water (seeding `uniform`
relative to the free surface) were advected for 5 days with member 1
(RK4, dt = 1800 s).

- **Away from the coast:** the density of large groups of cells stays within
  0.3 %. At cell scale, the density deviation grows to about 4 % rms in
  5 days (index of dispersion 1.00 → 1.10). The bottom layer gains
  +1.5 %.
- **Surface and bottom:** no particle crosses them (ω = 0 at κ = 0 and N).
- **Coast, without diffusion:** 8.7 % of the particles starting in a cell
  next to the coast are lost within 5 days, against a few per million for
  those starting 5 cells away or more. The CROCO flow has no flux through
  land faces, so these losses are numerical. The interpolated normal
  velocity is not zero along whole land faces.
- **Coast, with diffusion** (Kh = 10, Kv = 10⁻³ m²/s): coastal losses reach
  18–22 %, because particles are lost on contact with the coast.

These results motivate a flux-preserving scheme and a reflecting coast; see
the validation README for the tables.

## Velocity interpolation: scheme `cgrid_flux` (CROCO and NEMO grids; `src/Fields/croco_flux_velocity.jl`, `src/Fields/nemo_flux_velocity.jl`)

Flux-preserving C-grid scheme, after Parcels v2 (Delandmeter & van Sebille
2019), in the index space (ξ, η, κ) of the advection.

**Cell and fluxes.** Cell (i, j, k) is ξ ∈ [i − ½, i + ½], η ∈ [j − ½, j + ½],
κ ∈ [k − 1, k]. Its face volume fluxes [m³ s⁻¹] and its volume use CROCO's
own discrete definitions (those of its continuity equation):

    U = u · (Hz(i) + Hz(i+1))/2 · 2/(pn(i) + pn(i+1))
    V = v · (Hz(j) + Hz(j+1))/2 · 2/(pm(j) + pm(j+1))
    W = ω / (pm pn)         (0 at the bottom and at the surface)
    J = Hz / (pm pn)

- **Layer thickness:** Hz = z_w(k) − z_w(k−1), computed with h and the ζ
  of the same record.
- **Land:** faces with a land side carry no flux.

**Velocity in the cell.** With a, b, c ∈ [0, 1] the position in the cell:

    dξ/dt = [(1 − a) U_west + a U_east] / J
    dη/dt = [(1 − b) V_south + b V_north] / J
    dκ/dt = [(1 − c) W_bottom + c W_top] / J

- **Structure:** each component is linear along its own direction and
  constant across it. The normal flux is continuous across faces.
- **Time:** fluxes and volumes are interpolated linearly in time.
- **Free surface:** interpolated as with `linear`, for the depth of the
  particles.

**Properties.**
- **Divergence-free:** the index-space divergence in a cell is
  (ΔU + ΔV + ΔW)/J, i.e. the model's continuity residual.
  - **On the SWIO daily means:** the residual is about 10⁻⁵ of the face
    fluxes (median; 10⁻³ at p99), and the free-surface term 5·10⁻⁷.
  - **Consequence:** a distribution uniform per unit volume stays uniform.
- **Boundaries:** no flux through land faces, the bottom or the surface, so
  no crossing in exact integration. Time stepping can still overshoot
  rarely.
- **Same results on the GPU code path** (`serial` device, tested).

**Measured on SWIO** (`validation/uniformity_swio`, 6·10⁶ particles, 5 days),
against `linear`:
- **Uniformity:** the index of dispersion stays at 1.00 ± 0.02 (`linear`:
  1.10).
- **Coastal losses** (`coast = "lost"`, no diffusion): 0.03–0.04 % of the
  particles starting next to the coast, against 8.7 %.
- **With the reflecting coast:** no accumulation in coastal cells (+0.3 to
  +2.5 %, against +9 to +11 %).
- **Trajectories:** they differ from `linear` by 0.4 km (median) after 1
  day on the SWIO example, less than a cell (9.2 km).
- **Cost:** stepping is 0.8–1.0 × that of `linear`. Reading costs more but
  is hidden by background reading.

**Trade-off: smoothness.** The tangential components jump at cell faces, and
within a cell the vertical velocity has no horizontal variation.
Trajectories are therefore less smooth than with `linear`, and RK4 loses its
high order across faces. Measured on SWIO (`examples/croco_swio/checks.jl`,
6000 particles, net displacement 93 km in 4 days):

| Forward + backward 4 days | `linear`, dt = 900 s | `cgrid_flux`, dt = 300 s | 900 s | 1800 s |
|---|---|---|---|---|
| Return error, median | 2·10⁻⁵ m | 6·10⁻³ m | 6·10⁻² m | 0.5 m |
| Return error, 95 % | 1.7·10⁻³ m | 64 m | 171 m | 411 m |
| Return error, max | 0.09 m | 6 km | 10 km | 26 km |

- **Order:** the median error decreases about as dt², i.e. second order.
- **Size:** at dt = 1800 s, 95 % of the errors stay below 0.4 % of the
  displacement. That is far below the spread from diffusion (Kh = 10 m² s⁻¹:
  about 2.6 km in 4 days) and below the ensemble spread.
- **Vertical velocity:** the particles' vertical velocity correlates at
  0.93 with the w diagnosed by CROCO (`linear`: 0.997).
- **Choice:**
  - `cgrid_flux` removes the systematic errors at the coast and in
    uniformity, which matters for connectivity statistics.
  - `linear` gives smoother individual trajectories.
  - A smaller time step reduces the error of `cgrid_flux`.

### NEMO curvilinear z-level grids (`src/Fields/nemo_flux_velocity.jl`, INSTRUCT11)

The same scheme with NEMO's discrete definitions (those of its continuity
equation), in the index space (ξ, η, κ) with κ = 0 at the surface,
increasing downward:

    U = u · e2u · e3u_0 · umask
    V = v · e1v · e3v_0 · vmask
    W = w · e1t · e2t · tmask       (top face of cell k; w upward)
    J = e1t · e2t · e3t_0 · tmask

    dκ/dt = −[(1 − c) W_top + c W_bottom] / J

- **Partial bottom cells:** through `e3t_0`, `e3u_0`, `e3v_0` of the
  mesh_mask (`e3u_0` is the smaller `e3t_0` of the two neighbours in MED12).
- **Bottom:** W = 0 below the deepest wet cell (tmask), so no flux through
  the sea floor.
- **Surface and rivers:** the model W is kept as read. On the MED12 5-day
  means the continuity residual is 3·10⁻⁸ of the face fluxes (median),
  except 3251 surface cells (0.13 %) of river runoff, which are volume
  sources (≈ 3.4 m³/s per coastal cell, 1323 m³/s at the Po mouth): these
  cells are physically divergent, and particles cannot enter them.
- **Fixed volumes:** continuity holds with the fixed `e3*_0`, as with a
  linear free surface (no time-varying e3 in the files).
- **Vertical coordinate:** in each column the cell faces are at the
  cumulated `e3t_0` (0, e3t(1), e3t(1) + e3t(2), ...), and the depth is
  linear in κ within a cell. A distribution uniform per unit volume then
  has the density J in index space, the invariant density of the scheme,
  and the bottom face is the column bottom used by the boundaries
  (Σ tmask e3t_0).
  - These face depths differ from `gdepw_1d` by at most 0.19 m on MED12:
    NEMO's `e3t_1d` are not exact differences of `gdepw_1d`.
  - The column is that of the T cell holding the particle. κ is continuous
    across columns; the depth jumps only in partial bottom cells.
  - Below the bottom (and above the surface) the map is extrapolated in the
    deepest wet (first) cell, so it is one to one; such particles are then
    handled by the boundary conditions.
- **Not included:** regular lon-lat grids (an explicit error).

**Measured on MED12** (`validation/uniformity_med12`, 2·10⁶ particles
seeded uniformly in volume within 300 km of 15.5°E 43°N, member 001, 5 days,
RK4 dt = 1800 s, no diffusion, coast lost), on the core (120 km):

| Day 5 | `linear` | `cgrid_flux` |
|---|---|---|
| Σn/Σλ, bottom cells (away from the coast) | 0.896 ± 0.007 | 1.004 ± 0.008 |
| Σn/Σλ, cells next to the coast | 0.964 ± 0.007 | 1.013 ± 0.007 (1.008 at day 0) |
| Σn/Σλ, whole core | 0.985 ± 0.002 | 1.000 ± 0.002 |
| Index of dispersion (0.980 at day 0) | 1.071 | 0.995 |
| Particles lost (of 2·10⁶) | 19 078 bottom, 1 831 coast | 11 bottom, 2 coast |
| Stepping time (8 threads) | 44.8 s | 33.8 s |

The `linear` scheme loses 0.7–2.2 % of the particles through the bottom in
5 days (w ≠ 0 interpolated across bathymetry steps and partial cells) and
2.2 % of those starting next to the coast.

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

**Tracking duration** (`[advection] tracking_duration_s` = D > 0): at the end
of the step at which its age t − release_time reaches D, a particle that is
still active gets the status `completed` and no longer moves. Its position
at that time is its last observation. A particle lost during that same step
keeps its loss status.

**Run interval:** each (label, member, part) is advected from the first
release of its particles to the end of tracking of its last release. That
interval lies within [start_time_s, start_time_s ± duration_s] and uses the
same clock t_n. The trajectory of a particle does not depend on this
interval, nor on the other particles of the part.

## Sub-grid diffusion (`[diffusion]`, `src/Advection/diffusion.jl`)

Random walk, Itô form, depth z positive downward:

    dX_h = u_h dt + √(2 Kh) dW_h
    dz   = (−w + ∂Kv/∂z) dt + √(2 Kv) dW_z

Kh, Kv in m² s⁻¹, constant with `kv_source = "constant"` (`kv_m2_s = 0`,
`kh_m2_s = 0` disable them). The drift ∂Kv/∂z (Visser 1997, Mar. Ecol.
Prog. Ser. 158, 275–281) vanishes for constant Kv. Kv read from the model:
`kv_source = "model"`, below.

Scheme: after each deterministic step, increments ΔE, ΔN = √(2 Kh |Δt|) ξ
(converted to degrees at the current latitude) and Δz = √(2 Kv |Δt|) ξ +
∂Kv/∂z |Δt| are added, then boundary conditions are applied. Exact in
distribution for constant K; O(Δt) splitting error with advection. The same
walk is used backward in time.

Random numbers are counter-based: ξ is a function of (seed, member, label,
particle id, step, component) only (SplitMix64 finaliser, Steele et al.
2014; Box-Muller). `step` is the index of the step on the clock starting at
`start_time_s`, whatever the run interval of a part. Runs are therefore
bit-reproducible whatever the threads, parts or particle order. Members get independent noise unless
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


### Kv from the model (`kv_source = "model"`, `src/Advection/model_diffusivity.jl`, INSTRUCT11)

NEMO curvilinear grids, forward runs. Kv is read from `kv_var` (default
`voavt`) in the w_files, at W points, linear in time between records. It
acts in the T column of the particle; Kh stays constant.

**Scheme: the Lagrangian counterpart of NEMO's finite-volume vertical
diffusion.** NEMO diffuses a tracer between the T cells k − 1 and k through
the W level k with the flux K_k (C_{k−1} − C_k)/e3w_k, and no flux through
the surface or the sea floor:

    e3t_k dC_k/dt = K_k (C_{k−1} − C_k)/e3w_k − K_{k+1} (C_k − C_{k+1})/e3w_{k+1}

A particle in cell k jumps to cell k ∓ 1 at the rates K_k/(e3w_k e3t_k) and
K_{k+1}/(e3w_{k+1} e3t_k), and is placed at a uniformly random depth in the
cell it reaches.
- **Exact counterpart:** the probability of finding the particle in each
  cell obeys the equation above exactly.
- **Well-mixed condition by construction:** the rates satisfy detailed
  balance with the cell volumes (e3t_k r(k → k+1) = K_{k+1}/e3w_{k+1} =
  e3t_{k+1} r(k+1 → k)), so a distribution uniform per unit volume stays
  uniform. No drift term or interpolation of K is needed.
- **No artificial grid-scale mixing:** a particle that does not jump keeps
  its depth.
- **Geometry:** face depths = cumulated e3t_0 (as in `cgrid_flux`), `e3w_0`
  of the mesh_mask. The surface and sea-floor values of Kv are not used
  (no flux; 0 at the sea floor in the MED12 files).

**Why not a continuous random walk.** INSTRUCT11 proposed the Visser walk
in a K interpolated linearly between W levels, with sub-steps. The model
profiles defeat it. At the base of a convective layer Kv drops from 10 to
10⁻⁵ m²/s between two W levels, so K'(z) is large and K → 0 within one
cell. Sub-steps sized on the cell thickness let particles jump across the
point where K ≈ 0, and they then pile up below it: in the 1-D test, the
density of the cell below the layer reached 7 times the uniform value, and
χ² = 85 626 for 19 degrees of freedom. Resolving that region would need
steps h ≲ K/K′², i.e. millions of sub-steps. Sharp alternations of K
between levels also failed (χ² = 104).

**Well-mixed treatment of strongly mixed layers.** Where the jump rates are
large compared to 1/Δt, the cells are merged into blocks, scanning the
column from the surface down. Each block is the longest run of cells a..b
starting after the previous block whose mixing time satisfies

    τ = L · Σ_{k=a+1..b} e3w_k / K_k = L² / K̄  ≤  c |Δt|

with L the block thickness, K̄ the harmonic mean of K, and c =
`kv_mixing_ratio` (default 1).
- **Inside a block of several cells:** the particle is placed at a
  uniformly random depth in the block at every step.
- **Between blocks:** it jumps across their edge W levels at the rate
  K_edge/(e3w_edge L_block), with the same detailed balance.
- **Approximation:** mixing within a block is instantaneous. The error is a
  timing error ≤ τ ≤ c|Δt|; the slowest diffusive mode decays as
  exp(−π²t/τ), so with c = 1 the residual after one step is ≤ 5·10⁻⁵.
- **No threshold on Kv:** a thin spike (e.g. Kv = 1.6 m²/s at one W level
  with 4·10⁻⁴ above and 5·10⁻⁵ below, as in the MED12 summer means) is
  merged when it mixes its two cells within c|Δt|, whatever its value.
- **Cost:** the number of jumps per step stays small. Two cells that could
  not be merged have K/e3w < (L₁ + L₂)/(c|Δt|) at their common level, i.e.
  ≲ 2/c jumps per step across it.

**Tested** (`test/test_model_kv.jl`, 20 000 particles uniform in a 1000-m
column of 30 stretched levels, 2 days, Δt = 1800 s): the distribution stays
uniform. χ² of 20 equal-volume bins (19 degrees of freedom; 99.9 % quantile
43.8):

| Kv profile | χ² |
|---|---|
| mixed layer 0.05 m²/s over 20 m, thermocline to 10⁻⁵ at 40 m, spike of 1.5 at 8 m | 17.2 |
| alternating 10⁻² / 10⁻⁴ every 7 m | 13.3 |
| convection: 10 m²/s down to 600 m, 10⁻⁵ below | 13.3 |
| moderate, 2·10⁻³ + 5·10⁻³ e^{−z/100} | 19.9 |
| mixed layer deepening from 20 m to 300 m between two records | 16.1 |
| partial bottom cell | passes |

Further tests:
- **Constant Kv on uniform levels:** the variance of the cell displacement is
  2Kt/e3² (within 5 %).
- **Convective event:** particles released at 0.5 m fill the convective
  layer uniformly in one step when it forms a single block (c = 25), and
  within 8 steps (4 h) with c = 1.
- **Reproducibility:** results are identical on the serial device, and in
  `enoch advect` from files.
- **Restrictions:** backward runs and 2-d mode are refused.

**Measured on MED12** (`validation/uniformity_med12`, `cgrid_flux`, 5 days):
- **Real `voavt`, Kh = 0** (2·10⁶ particles): the distribution stays uniform.
  Whole core 1.000 ± 0.002, bottom cells 1.004, index of dispersion 0.981
  (0.980 at day 0); 17 particles lost.
- **Cost:** stepping 73.5 s instead of 33.8 s without Kv. Each step rescans
  the column partition from the surface.
- **Synthetic convection** (Kv = 10 m²/s above 800 m in the South Adriatic
  Pit, 10⁶ particles): the distribution stays uniform (dispersion 1.018,
  1.012 at day 0).
  - The particles starting in the top 50 m are spread uniformly over the
    0–820 m layer within one day (depth percentiles 10/50/90 =
    82/388/736 m; uniform: 82/410/738 m). None goes below 900 m.

**Horizontal diffusion on z-level grids is not well-mixed near the bottom**
(this predates `kv_source = "model"`). A horizontal step that ends in a land
cell at the particle's depth (a bathymetry step) is handled by the bottom
rule:
- `reflect` lifts the particle into the shallower column. With Kh = 10 m²/s
  on MED12, the bottom cells lose 16 % in 5 days, and the index of
  dispersion grows to 1.73.
- `lost` loses it: 9 % of the particles in 5 days.

A reflection on the land faces at the particle's depth is needed.

## Boundary behaviour (applied after each complete step)

| Boundary | Option | Behaviour |
|---|---|---|
| surface | `auto` (default) / `clamp` / `reflect` | z < 0 replaced by 0 (clamp) or −z (reflect); `auto` = reflect if Kv > 0, clamp otherwise; never lost |
| coast | `reflect` (default) / `lost` | reflect: a displacement whose path enters a land column is mirrored on the first land face crossed (see below); lost: particle in a land column (land at the surface) |
| bottom | `lost` (default) / `reflect` | lost: below the bottom H of its water column, or in a land T cell of a column that is ocean at the surface (includes lateral contact with a bathymetry step); reflect: z ≥ H replaced by clamp(2H − z, 0, H⁻), which also lifts a particle entering a shallower column |
| open boundary | `lost` | outside the grid, non-finite position, or in an ocean T cell of the outermost row (where stencils end) |

A lost particle keeps its detected position and the time of detection (end
of the step), and is not advected any more. Contact is only checked at the
end of each step, so dt should be such that |u| dt < grid spacing (except
for the coast with `reflect`, which follows the path of the step).

**Coast reflection** (`coast = "reflect"`, default since INSTRUCT10b;
`src/Advection/boundaries.jl`):
- **Coordinates:** cell coordinates, i.e. T cell (i, j) = [i − ½, i + ½) ×
  [j − ½, j + ½) in fractional T indices (λ, φ scaled by Δλ, Δφ on regular
  grids).
- **Rule:** the displacement of the step is a straight segment. If it enters
  a land column, the part beyond the first land face crossed is mirrored
  across that face (specular reflection: the normal component changes
  sign).
  - The mirrored path is checked again, for corners and narrow passages, at
    most 4 times. If it still enters land, the particle stays at its start
    position for this step.
- **When:** after the deterministic step, then after the diffusion
  increment, each from an ocean position. On CROCO grids, and with
  `cgrid_flux` on NEMO grids, the depth is then computed at the reflected
  position (κ is kept).
- **Unchanged away from the coast:** a displacement that crosses no land face
  is unchanged, so results there are bit-identical to `coast = "lost"`.
- **Approximations:**
  - **Index space:** the mirror is taken in index space, i.e. normal to
    the grid line of the face. This is exact on orthogonal grids.
  - **Deterministic step:** reflection is not the motion of the fluid,
    which never crosses the coast. It only corrects the error of the
    interpolated velocity (non-zero normal velocity along land faces with
    the `linear` scheme).
  - **Diffusion:** it is the standard reflecting boundary of a random walk.
    It keeps a well-mixed distribution, whereas losing the particles
    depletes the coastal cells.
- **Why it is the default:** without diffusion, all coastal losses of the
  `linear` scheme are numerical (`validation/uniformity_swio`). Particles
  released on land remain lost at release. Use `coast = "lost"` for
  stranding (beaching) studies.
- **Measured on SWIO** (uniform seeding, 5 days):
  - **Losses:** none, against about 9 % (no diffusion) and 18–22 % (with
    diffusion) of the particles starting next to the coast with `lost`.
  - **Coastal accumulation:** the cells next to the coast now accumulate
    particles, +8 to +11 % in 5 days, about +2 % per day, still growing.
    The `linear` interpolation pushes particles into land along the coast;
    reflection keeps them within one step of it. A flux-preserving scheme
    is needed to remove this error.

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
