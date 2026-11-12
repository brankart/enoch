# 0012 — Flux-preserving interpolation `cgrid_flux` on NEMO grids (INSTRUCT11, Part A)

Date: 2026-11-12.

| Decision | Rationale | Status |
|---|---|---|
| `interpolation = "cgrid_flux"` on NEMO curvilinear z-level grids (`NemoFluxVelocity`): face fluxes U = u e2u e3u_0 umask, V = v e1v e3v_0 vmask, W = w e1t e2t tmask (top faces; 0 below the deepest wet cell), volumes J = e1t e2t e3t_0 tmask; same cell formula as on CROCO grids (dκ/dt with κ downward) | NEMO's own discrete continuity; on the MED12 5-day means the residual is 3·10⁻⁸ of the face fluxes (median) | approved principle (INSTRUCT11) |
| Model W kept as read, including the surface W and the runoff sources | Continuity holds to single-precision round-off except in the 3251 surface cells (0.13 %) of river runoff (≈ 3.4 m³/s per coastal cell; 1323 m³/s at the Po mouth), which are physical volume sources: no recomputation of W needed | measured (report-INSTRUCT11) |
| Fixed cell volumes (no time variation) | Continuity holds with the fixed e3*_0 to round-off: consistent with a linear free surface (vvl/z* would leave residuals of order η/H) | inferred from the residual, not from the model namelist |
| Vertical index coordinate κ: face depths = cumulated e3t_0 per column; depth linear in κ within a cell; column of the T cell holding the particle; extrapolated in the deepest wet cell below the bottom | Makes a distribution uniform per unit volume the invariant density of the scheme (J dκ), and the bottom face equal to the column bottom used by the boundaries (Σ tmask e3t_0). Differs from gdepw_1d by ≤ 0.19 m on MED12 (NEMO's e3t_1d are not exact differences of gdepw_1d) | proposed |
| Regular lon-lat grids not included | Not needed by the applications; an explicit error remains | proposed |
| `linear` stays the default | No silent change of results | proposed |
