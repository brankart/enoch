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
