# 0002 — Advection core (steps 3–5)

Date: 2026-11-06.

| Decision | Rationale | Status |
|---|---|---|
| Simple `linear` interpolation (per-component trilinear on own C-grid points, linear in time); Parcels-like C-grid scheme postponed | INSTRUCT3 | approved |
| Surface: never lost, `clamp` (default) or `reflect`; coast, bottom, open boundary: lost | INSTRUCT3 ("keep in ocean"; lost at coast, bottom, open boundaries) | approved (the choice of `clamp` as default is proposed) |
| Outermost row of T cells = boundary row: entering it is a loss (coast if land, open boundary if ocean) | Interpolation stencils end there; matches NEMO regional domains | proposed |
| Land cell under an ocean surface cell = bottom loss (also lateral contact with a bathymetry step) | Distinguishes coast and bottom with the T mask only | proposed |
| w = 0 at the bottom face of the last level | NEMO kinematic bottom condition with z-levels | proposed |
| No time extrapolation; one record = steady field | Avoid silent extrapolation | proposed |
| Boundary checks only at the end of complete steps | Simplicity; requires |u| dt < grid spacing | proposed |
| Release times must be on the time-step clock; releases before the start are errors | No silent shift of release times | proposed |
| Threads (`Threads.@threads`) over particles, synchronous stepping | Bit-reproducible, simple; MPI/GPU later | proposed |
| Test-only dependency `Random` (stdlib) | Random test points | — |
