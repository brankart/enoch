# Validation case: axisymmetric vortex on the sphere

Equations and conventions: [docs/src/test_cases.md](../../docs/src/test_cases.md).

## Generate the input files

From the repository root:

```sh
julia bin/enoch.jl vortex validation/axisymmetric_vortex/gaussian.toml
julia bin/enoch.jl vortex validation/axisymmetric_vortex/solid_body.toml
```

Outputs go to `validation/axisymmetric_vortex/output/` (ignored by Git).
Each set contains a NEMO-like `*_mesh_mask.nc` and the fields `uo` (grid_U),
`vo` (grid_V), `wo` (grid_W, zero) and `angdist` (grid_T, angular distance to
the centre in degrees, a tracer conserved along exact trajectories).

## Status

| Check | Status |
|---|---|
| Analytic field: speed, zero radial velocity, period, closed circles | automated (`test/test_vortex.jl`) |
| Analytic trajectory vs independent RK4 integration of the velocity | automated (`test/test_vortex.jl`) |
| Discrete C-grid divergence → 0 at 2nd order | automated (`test/test_vortex.jl`) |
| File layout and values | automated (`test/test_vortex_files.jl`) |
| Accuracy of EnOCH interpolation and advection | **to do** (plan steps 4–5) |
| Tracer tagging (`angdist` constant along trajectories) | **to do** (plan step 11) |
