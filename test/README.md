# Tests

Unit and integration tests of the Julia package, run by `runtests.jl`
(about 1000 `@test` statements):

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

They use small synthetic grids and fields written to temporary files, so no
model data is needed.

- **`test_parameters.jl`:** parameter schemas:
  - templates, defaults, conversions;
  - errors reported together, cross-parameter checks;
  - `docs/src/parameter_files.md` is kept identical to the schemas.
- **`test_spherical.jl`:** spherical geometry: coordinate round trips, local basis, angular distance, rotations.
- **`test_grid.jl`:** regular lon-lat C-grid: sizes, staggering, scale factors, masks, invalid grids.
- **`test_vortex.jl`:** analytic axisymmetric vortex: velocity profiles, exact trajectories, discrete divergence.
- **`test_vortex_files.jl`:** generation of the vortex test-case files from the command line.
- **`test_particles_fields.jl`:** particle sets, vertical levels, field time windows (Float32 storage, background reading).
- **`test_interpolation.jl`:** interpolation: exact for linear fields, linear in time, second-order convergence on the vortex.
- **`test_advection.jl`:** time stepping:
  - order of the schemes, backward runs, vertical motion;
  - coast reflection, losses at coast, bottom and open boundary;
  - release times; the `vortex-check` tool.
- **`test_seeding.jl`:** seeding:
  - Gaussian clouds (statistics, reproducibility, release windows);
  - uniform per volume, truncation by the mask;
  - point lists, CSV, particle files.
- **`test_advect_run.jl`:** `enoch seed` and `enoch advect` workflows:
  - command line, progressive release, tracking duration;
  - trajectory writer.
- **`test_diffusion.jl`:** random walk:
  - counter-based random numbers, variance 2 K t;
  - reflection at the surface and the bottom, bottom losses;
  - reproducibility whatever the particle order.
- **`test_tracers.jl`:** tracer sampling along trajectories (masked interpolation, W levels).
- **`test_curvilinear.jl`:** curvilinear (rotated) grids:
  - position mapping, mesh_mask files, partial steps;
  - second-order advection, diffusion in metres.
- **`test_croco.jl`:** CROCO grids:
  - s-coordinates, free surface, ω, bottom and coast;
  - uniform seeding and uniformity diagnostic;
  - the `cgrid_flux` scheme.
- **`test_nemo_flux.jl`:** `cgrid_flux` on NEMO grids:
  - volumes, partial bottom cells;
  - zero divergence in index space, no flux through land;
  - uniformity and losses.
- **`test_model_kv.jl`:** vertical diffusivity read from the model:
  - variance for a constant Kv, well-mixed layers, partial bottom cells;
  - a convective event;
  - reproducibility.
- **`test_devices.jl`:** the device code path used on GPUs, run on the CPU (`serial` device). It must be bit-identical to the threaded CPU code on regular, curvilinear and CROCO grids.
- **`test_connectivity.jl`:** connectivity counts:
  - cells and segment traversal, bins;
  - counts of single particles and from trajectory files.
- **`test_conditions.jl`:** destinations defined by conditions:
  - parser, linear comparisons along segments, calendar;
  - resets by year and month;
  - counts from trajectory files.

- **`test_entropy.jl`:** entropy diagnostics:
  - entropy, relative entropy, Miller–Madow correction;
  - exact binomial and multinomial samplers (moments, chi-square), null level;
  - `enoch entropy` on synthetic connectivity files: the exact identities of the decomposition, identical and disjoint members, units, lost particles, climatology, incomplete windows.

The Python visualization tools have their own tests in
`visualization/tests` (`python -m unittest discover -s tests` from
`visualization/`).
