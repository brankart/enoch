# Uniformity of a uniform seeding on MED12 (INSTRUCT11, Part A)

**Purpose:** compare the `linear` and `cgrid_flux` interpolations on a NEMO
z-level grid with partial bottom cells (MED12), as
`validation/uniformity_swio` does for CROCO.

**Principle:** particles seeded uniformly per unit volume of water must stay
uniform in an incompressible flow (`src/Diagnostics/uniformity.jl`).

## Setup

- **Data:** link `data` to the MED12 files (member 001, 5-day means
  1979-06-27 to 1979-07-06, mesh_mask), as in `examples/nemo_med12`.
- **Seeding** (`seed.toml`): method `uniform`, 2·10⁶ particles within
  300 km of 15.5°E 43°N (central Adriatic and part of the Tyrrhenian), whole
  water column, at the first record centre.
- **Advection:** 5 days between the two record centres, RK4, dt = 1800 s,
  daily output; no diffusion; surface clamp, bottom lost, coast lost.
  `advect_linear.toml` and `advect_flux.toml` differ only by
  `interpolation`.
- **Diagnostic** (`analyse.jl`): the T cells of the core (columns within
  120 km of the centre; margin 180 km, larger than the largest
  displacement, 79 km at day 5), with the volumes e1t e2t e3t_0 and the
  vertical coordinate of the flux-preserving scheme (face depths =
  cumulated e3t_0). Ratio Σn/Σλ by class (distance to the coast in cells;
  first cell, interior, deepest wet cell of the column away from the
  coast), index of dispersion (cells with λ ≥ 5), losses by distance to the
  coast of the release cell.

```sh
./run.sh        # seeding 4 min, each advection 1 min, each analysis ≈ 1 min (Apple M2, 8 threads)
```

## Results (day 5)

| | `linear` | `cgrid_flux` |
|---|---|---|
| Σn/Σλ, cells next to the coast | 0.964 ± 0.007 | 1.013 ± 0.007 (1.008 at day 0) |
| Σn/Σλ, coast 2 / 3 / 4 cells | 0.979 / 0.997 / 0.986 | 1.004 / 1.009 / 0.996 |
| Σn/Σλ, first cell / interior / bottom cell (away from the coast) | 0.979 / 0.994 / **0.896** | 0.974 ± 0.025 / 0.996 / 1.004 |
| Σn/Σλ, whole core | 0.985 ± 0.002 | 1.000 ± 0.002 |
| Index of dispersion (0.980 at day 0) | 1.071 | 0.995 |
| Lost, bottom | 19 078 (0.7–2.2 % by distance to the coast) | 11 |
| Lost, coast | 1 831 (2.2 % of those starting next to the coast) | 2 |
| Stepping time | 44.8 s | 33.8 s |

- **`linear`:** the bottom cells lose 10 % of their particles in 5 days, and
  the particles leave through the sea floor: w interpolated linearly from
  the W levels is not 0 at the bottom of partial cells and across
  bathymetry steps. The coastal cells lose 3.6 %.
- **`cgrid_flux`:** every class stays at 1 within 2 standard errors; 13
  particles of 2·10⁶ are lost (overshoots of the time stepping).
- The full tables are written to `output/report_linear.md` and
  `output/report_flux.md`.

## Part B: Kv from the model (`kv_source = "model"`)

- **`advect_flux_kv.toml`:** `cgrid_flux`, Kv from `voavt` (the summer means
  of these files: Kv is mostly 10⁻⁵–10⁻³ m²/s, with thin near-surface
  spikes up to 10 m²/s), Kh = 0, coast lost.
- **`advect_flux_kv_kh.toml`:** the same with Kh = 10 m²/s, coast and bottom
  reflected.
  - The bottom must be reflecting with horizontal diffusion: with
    `bottom = "lost"` a first run lost 9 % of the particles in 5 days,
    through horizontal steps into shallower columns.
- **Convective test:** `make_convective_kv.jl` writes a W file with voavt =
  10 m²/s above 800 m in the South Adriatic Pit (17°E–19°E,
  41.3°N–42.3°N). `seed_pit.toml` seeds 10⁶ particles within 250 km of
  18°E 41.8°N, and `advect_flux_convective.toml` advects them (Kh = 0, coast
  lost); core of 100 km.

| Day 5 | Kv model, Kh = 0 | Kv model, Kh = 10 | convective Kv (pit) |
|---|---|---|---|
| Σn/Σλ, whole core | 1.000 ± 0.002 | 1.000 ± 0.002 | 1.000 ± 0.001 |
| Σn/Σλ, bottom cells away from the coast | 1.004 ± 0.008 | **0.835 ± 0.007** | 1.002 ± 0.006 |
| Σn/Σλ, cells next to the coast | 1.016 ± 0.007 (1.008 at day 0) | 1.072 ± 0.007 | 0.976 ± 0.024 (0.960 at day 0) |
| Index of dispersion (day 0) | 0.981 (0.980) | **1.734** (0.980) | 1.018 (1.012) |
| Lost | 8 bottom, 9 coast (of 2·10⁶) | 0 | 2 bottom, 1 coast (of 10⁶) |
| Stepping (8 threads) | 73.5 s (33.8 s without Kv) | 78.7 s | 68.5 s (10⁶ particles) |

- **Convective mixing:** the 4929 particles starting above 50 m in the
  centre of the pit (17.5°E–18.5°E, 41.6°N–42.0°N) are spread over the
  convective layer within one day. Their depth percentiles 10/50/90 are
  82/388/736 m at day 1 and 84/392/747 m at day 5, against 82/410/738 m for
  a uniform distribution over 0–820 m (the layer and the cell holding 800 m).
  None goes below 900 m.

- **Horizontal diffusion on z-levels (not Kv) breaks uniformity near the
  bottom:** with Kh = 10 m²/s, the bottom cells lose 16 % of their particles
  in 5 days and the index of dispersion grows to 1.73. Kv alone keeps
  uniformity (first column).
  - **Cause:** a horizontal step that ends in a land cell at the particle's
    depth (a bathymetry step) is handled by the bottom rule. `reflect` lifts
    the particle into the shallower column, and `lost` loses it (9 % in 5
    days).
  - **Needed for a well-mixed horizontal diffusion:** a reflection on the
    land faces at the particle's depth, like the coast reflection, which
    only sees land columns.
  - This limitation predates INSTRUCT11 and is not changed here
    (POSTPONED).
