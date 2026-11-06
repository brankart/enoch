# 0005 — Curvilinear grids and NEMO MED12 (request D)

Date: 2026-11-06.

| Decision | Rationale | Status |
|---|---|---|
| Advection in index space (fractional T indices), velocities u/e1u, v/e2v formed on load | NEMO u, v are grid-oriented; no rotation, exact consistency with the C-grid metrics | proposed |
| Positions ↔ indices by the bilinear map of T-point coordinates (Newton inverse + cell walk) | Simple, exact inverse of the forward map | proposed |
| Reference 1-D z-levels for interpolation; per-column bottom from e3t_0 (partial steps) | Simple scheme; correct bottom for boundary rules | proposed (vvl/z* not handled: to confirm) |
| Masks applied on load; NaN and fill values → 0 | MED12 files have NaN and 1e20 on land | proposed |
| 5-day means interpolated linearly between interval centres | Simple; standard for mean outputs | proposed |
| Regular lon-lat grids keep lon/lat state (results unchanged) | No change of validated behaviour | proposed |
| Rotated lon-lat grids as analytic validation of the curvilinear path | Exact geometry and grid directions | proposed |
| NEMO data stay outside the repository (local link `examples/nemo_med12/data`) | Size; data ownership | proposed |
