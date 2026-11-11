# Uniformity of a uniform seeding on SWIO (INSTRUCT10a)

**Purpose:** measure the spurious convergence of the current velocity
interpolation (`linear`) and the coastal losses it causes. This is the
baseline for a future flux-preserving scheme.

**Principle:** particles seeded uniformly per unit volume of water must stay
uniform in an incompressible flow. Departures measure the error of the
interpolation (`src/Diagnostics/uniformity.jl`).

## Setup

- **Seeding** (`seed.toml`, `seed_madagascar.toml`): method `uniform`,
  6·10⁶ particles per region.
  - **Area:** a circle of 400 km radius, over the whole water column,
    relative to the free surface of member 1 at the release time
    (2018-01-01 00:02:30).
  - **"mascarene":** centre 56.5°E 20.8°S; Réunion and Mauritius are in
    the core.
  - **"madagascar":** centre 50°E 18°S; the east coast of Madagascar is
    about 60 km from the centre.
- **Advection:** member 1, 5 days, RK4 with dt = 1800 s, daily output.
  - **`advect.toml`:** no diffusion; surface clamp, bottom lost, coast lost.
  - **`advect_diffusion.toml`:** Kh = 10 m²/s, Kv = 10⁻³ m²/s; surface
    and bottom reflected.
  - The coast is "lost" in both (the only option in INSTRUCT10a).
  - **`advect_reflect.toml`, `advect_diffusion_reflect.toml`:** the same
    with `coast = "reflect"` (INSTRUCT10b).
- **Diagnostic** (`analyse.jl`), on the **core** (T points within 150 km of
  the centre):
  - **Margin:** 250 km, larger than the largest displacement of the
    particles found in the core (232 km at day 5). All water in the core
    therefore comes from the seeded region.
  - **Ratio Σn / Σλ** by class, where λ = ρ₀ V(t) is the expected number
    of particles. V(t) is the water volume of the cell, with the free
    surface at t. The classes are:
    - distance to the coast (cells, Chebyshev): 1, 2, 3, 4, ≥ 5;
    - layer away from the coast: bottom, interior, top.
  - **Index of dispersion** Σ(n − λ)²/Σλ over the cells with λ ≥ 5
    (1 for Poisson).
  - **Clamping:** the fractions of particles exactly at the surface and at
    the bottom.
  - **Losses:** by distance to the coast of the release cell.

**Run:** `sh run.sh` from this directory, with the link `data` to the SWIO
files. It takes about 30 minutes on 8 threads and writes about 12 GB to
`output/`. The reports used below are in `results/`.

## Results (2026-11-11; full tables in `results/`)

| Quantity | No diffusion | With diffusion |
|---|---|---|
| Core, away from the coast (≥ 5 cells), interior layers: ratio after 5 days | 1.002 (Mascarene), 0.999 (Madagascar), ± 0.001 | 1.002, 0.999 |
| Bottom layer (away from the coast), change over 5 days | +1.3 % (Mascarene), +1.6 % (Madagascar), ± 0.8 % | +0.1 %, +0.3 % |
| Top layer | no change beyond ± 6 % noise | no change beyond noise |
| Particles clamped at the surface or at the bottom | 0 | 0 |
| Index of dispersion, day 0 → day 5 | 1.00 → 1.10 (both) | 1.00 → 1.07 (both) |
| Cell-scale rms density deviation implied at day 5 | ≈ 4.6 % (Mascarene), 3.5 % (Madagascar) | ≈ 3.8 %, 2.9 % |
| Cells next to the coast: ratio relative to day 0 | −0.1 % (Mascarene), −2.6 % (Madagascar) | −7 %, −12 % |
| Particles released in a cell next to the coast and lost in 5 days | 8.7 % (Mascarene), 8.8 % (Madagascar) | 18 %, 22 % |
| Released 2 / 3 / 4 cells from the coast, lost | 0.6–0.7 % / 0.1–0.2 % / 0.02–0.08 % | 1.3–1.5 % / 0.2–0.3 % / 0.05–0.14 % |
| Released ≥ 5 cells (≥ 46 km) from the coast, lost | 3–17 per million | 5–27 per million |

**Notes:**
- **Coastal cells start below 1** (0.95–0.96 at day 0). This comes from
  the definition of the cells, not from the seeding:
  - the volume of a cell uses h at its ρ point;
  - the bottom seen by the particles (seeding and advection) is h
    interpolated bilinearly, including land values, so it is shallower
    near the coast.
  - The coastal classes are therefore compared with their day-0 value.
- **Index of dispersion:** the excess D − 1 converts into a cell-scale
  density deviation √((D − 1)/λ_w), with λ_w = Σλ²/Σλ = 48 (Mascarene)
  and 81 (Madagascar).

## Results with coast reflection (INSTRUCT10b; `advect_*reflect.toml`)

Same seeds and runs as above, with `coast = "reflect"`. Coastal cells are
compared with day 0.

| Cells next to the coast, change over 5 days | Mascarene | Madagascar |
|---|---|---|
| No diffusion, `lost` | −0.1 % (8.7 % of their particles lost) | −2.6 % (8.8 % lost) |
| No diffusion, `reflect` | **+8.8 %** (no loss) | **+7.6 %** (no loss) |
| Diffusion, `lost` | −7 % (18 % lost) | −12 % (22 % lost) |
| Diffusion, `reflect` | **+10.8 %** (no loss) | **+9.2 %** (no loss) |

- **No loss:** no particle is lost anywhere (12·10⁶ particles per run).
- **Unchanged:** the interior, the bottom and top layers, and the index of
  dispersion are the same as with `lost`.
- **Coastal cells:** they now **accumulate** particles, about +2 % per day
  with no sign of saturation after 5 days. Cells 2–4 away from the coast
  change by less than 2 %.
- **Interpretation:** the interpolated velocity of the `linear` scheme has a
  normal component into land along the coast. With `lost`, this error
  removes particles; with `reflect`, it piles them up within one step of the
  coast.
  - The coastal error changes form but is not removed. Only a
    flux-preserving scheme (no normal flux through land faces) removes it.
  - With diffusion, reflection is the correct boundary condition of the
    random walk. The remaining accumulation comes from the advection error.

## Interpretation

1. **Away from the coast, the scheme is nearly conservative on average.**
   Large groups of cells keep their density within 0.3 %.
   - **Cell scale:** density fluctuations grow to about 4 % in 5 days. This
     is the signature of the non-divergence-free interpolated velocity,
     and it probably keeps growing with time.
   - **Bottom layer:** a mild accumulation, +1.5 % in 5 days without
     diffusion.
   - **Surface and bottom:** never crossed. In s-coordinates, ω = 0 at
     κ = 0 and κ = N.
2. **Coasts dominate the error.**
   - **Without diffusion,** a particle should never reach land: the CROCO
     flow has no flux through land faces. Every coastal loss in the
     no-diffusion runs is therefore numerical: 8.7 % in 5 days for
     particles starting in a coastal cell, about 1.7 % per day.
   - **Cause:** the interpolated normal velocity is not zero along the
     whole of a land face (near corners and along staircase coasts).
3. **With diffusion, coastal losses double** (18–22 %), and the coastal
   cells are depleted by 7–12 %. Losing a particle on contact with the
   coast removes particles that a well-mixed random walk should reflect.
   This is an effect of the boundary rule, not of the interpolation.

**Expected with a flux-preserving scheme:**
- **Without diffusion:** coastal losses near zero (only time-stepping
  overshoot), smaller cell-scale fluctuations, and no bottom accumulation.
- **With diffusion:** losses remain unless the coast reflects particles.
  Both changes are needed for the connectivity of coastal destinations.
