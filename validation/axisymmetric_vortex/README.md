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

## Accuracy check

```sh
julia bin/enoch.jl vortex-check validation/axisymmetric_vortex/check_gaussian.toml
julia bin/enoch.jl vortex-check validation/axisymmetric_vortex/check_solid_body.toml
```

Each start point (due north of the centre at α₀) is advected during a whole
number of periods; the table gives the position error vs the exact solution,
the maximal radial drift and the closure distance. Results are recorded in
`docs/src/numerics.md`.

## Status

| Check | Status |
|---|---|
| Analytic field: speed, zero radial velocity, period, closed circles | automated (`test/test_vortex.jl`) |
| Analytic trajectory vs independent RK4 integration of the velocity | automated (`test/test_vortex.jl`) |
| Discrete C-grid divergence → 0 at 2nd order | automated (`test/test_vortex.jl`) |
| File layout and values | automated (`test/test_vortex_files.jl`) |
| Interpolation exactness / 2nd-order convergence | automated (`test/test_interpolation.jl`) |
| Time-stepping orders 1, 2, 4; backward; 2nd-order total error with gridded fields | automated (`test/test_advection.jl`) |
| Accuracy over whole periods | `enoch vortex-check` (`check_*.toml`) |
| Tracer tagging (`angdist` constant along trajectories) | **to do** (plan step 11) |
