# Validation cases

Experiments that check the accuracy and the consistency of the advection
beyond the unit tests (`test/`). Each directory has a README with the
commands and the results; the main numbers are also in
`docs/src/numerics.md`.

| Directory | Purpose |
|---|---|
| `axisymmetric_vortex/` | **Accuracy** for an analytic flow: a vortex on the sphere with exact circular trajectories (Gaussian and solid-body profiles). It measures the position error, the radial drift and the convergence order of the interpolation and of the time stepping. No data needed. |
| `uniformity_swio/` | **Consistency with continuity** on a CROCO grid (SWIO): particles seeded uniformly per unit volume must stay uniform. It compares the `linear` and `cgrid_flux` interpolations (clustering, coastal losses), with and without diffusion and coast reflection. It also includes a forward–backward reversibility test. |
| `uniformity_med12/` | The same uniformity test on a NEMO grid with partial bottom cells (MED12). Also tested: the vertical diffusivity read from the model (well-mixed scheme), including a synthetic convective event. |
