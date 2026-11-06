# 0006 — CROCO s-coordinate grids (request E)

Date: 2026-11-06.

| Decision | Rationale | Status |
|---|---|---|
| Vertical state κ = fractional w-level index; dκ/dt = ω / (∂z/∂κ) with ω read from the files | Standard ROMS/CROCO float approach; ω is relative to the moving s-surfaces; PROJECT.md: vertical velocity read, not reconstructed | proposed |
| `w` (true vertical velocity) not used for advection, but used to validate | Independent diagnostic of the s-coordinate treatment (corr 0.997) | proposed |
| z(κ) linear between w levels, h and ζ interpolated at the particle | Simple, exact inverse, consistent with linear interpolation in κ | proposed |
| Depth relative to the geoid (−z); surface boundary at −ζ, bottom at h | Free surface and terrain-following bottom | proposed |
| 2d mode keeps the depth (not κ) constant | Same meaning as on z-level grids | proposed |
| Daily means interpolated linearly between record times | As for NEMO | proposed |
| CROCO u, v arrays padded to ρ size; masks from mask_rho | Reuse of the C-grid machinery | proposed |
| Grid from `croco_grid_swio2.nc`, s-parameters from the output file | INSTRUCT7; consistent with the avg-file grid to Float32 round-off | approved |
