# EnOCH documentation

EnOCH (Ensemble Ocean Connectivity Hub) computes Lagrangian connectivity from
ensemble ocean simulations (NEMO, CROCO).

Contents (to be extended with each implementation step):

- [User parameters](parameters.md): parameter files, validation, extension.
- [File formats](file_formats.md): NEMO-like grid and field files.
- [Numerical methods](numerics.md): equations of motion, interpolation,
  time stepping, boundary behaviour, measured accuracy.
- [Test cases](test_cases.md): analytic axisymmetric vortex (equations).
- [Decisions](../decisions/): recorded architectural and scientific decisions.

Planned: sub-grid diffusion, particle and connectivity output formats,
NEMO/CROCO readers, MPI/GPU execution.
