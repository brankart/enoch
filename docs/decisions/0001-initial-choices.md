# 0001 — Initial choices (steps 0–2)

Date: 2026-11-06. Status: approved by the project owner where stated,
otherwise proposed.

| Decision | Rationale | Status |
|---|---|---|
| Licence CeCILL v2.1, English (`LICENSE`) and French (`LICENSE-fr.txt`) texts, downloaded verbatim from cecill.info | PROJECT.md requires CeCILL; both versions are authoritative | approved |
| NetCDF via NCDatasets.jl (only non-standard Julia dependency so far) | NetCDF required for model inputs and particle storage (PROJECT.md) | approved |
| Parameters in TOML (Julia stdlib), declarative schemas, unknown keys are errors | No dependency; single source for validation, defaults, docs, templates | proposed |
| Float64 everywhere | Precision of positions and time accumulation; GPU Float32 policy undecided | proposed |
| Earth radius default 6 371 229 m (NEMO `ra`), user parameter, stored in output | Consistency with NEMO; value to verify against the NEMO version used | proposed |
| Test case on the sphere (lon/lat, degrees) rather than a flat plane | PROJECT.md: everything specified in degrees on the sphere; tests metric terms | proposed |
| Test fields written in NEMO-like layout (mesh_mask + grid_U/V/W/T, NEMO staggering and mask definitions) | The future NEMO reader is tested on the analytic case | proposed |
| Land border (outer T row) by default in the test case, fields 0 on land | Mimics closed NEMO regional domains and model output | proposed |
| Existing output files are never overwritten unless `overwrite = true` | Protect results | proposed |
| Manifest committed as `Manifest-v1.13.toml` (renamed from Manifest.toml) | Reproducible package versions with the development Julia; other Julia versions resolve their own manifest (a 1.13 manifest breaks Julia 1.10: Zstd_jll is a stdlib from 1.12 on, so 1.10 does not install it) | accepted |
