# 0011 — Flux-preserving interpolation `cgrid_flux` (CROCO) (INSTRUCT10c)

Date: 2026-11-11.

| Decision | Rationale | Status |
|---|---|---|
| Scheme `interpolation = "cgrid_flux"`: face volume fluxes and cell volumes with CROCO's own discrete definitions; velocity in index space linear between the two faces of each direction, divided by the cell volume (after Parcels v2) | Divergence-free when the model fluxes satisfy continuity (residual ≈ 10⁻⁵ on SWIO daily means); no flux through land, bottom, surface | approved (INSTRUCT10c) |
| First implemented for CROCO grids only; error for other grids | Index space already used for CROCO (κ); NEMO z-levels need a vertical index coordinate with partial bottom cells | proposed |
| `linear` stays the default for now | No silent change of results; switching the default for CROCO is proposed (report-INSTRUCT10c) | proposed |
| Fluxes, volumes and layer thicknesses computed per record when loaded (shared thickness cache); stored in the same windows (Float32 storage allowed) | Same window machinery, background reading and devices as `linear` | proposed |
| Validation: uniformity diagnostic on SWIO (dispersion 1.10 → 1.00; coastal losses 8.7 % → 0.03 %; no coastal accumulation with reflection) | `validation/uniformity_swio` | measured |
