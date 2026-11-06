# EnOCH documentation

EnOCH (Ensemble Ocean Connectivity Hub) computes Lagrangian connectivity from
ensemble ocean simulations (NEMO, CROCO).

Contents (to be extended with each implementation step):

- [User parameters](parameters.md): parameter files, validation, extension.
- [Seeding](seeding.md): particle seeding methods (Gaussian on the sphere, lists).
- [Running an advection](running.md): members, labels, parallel execution.
- [File formats](file_formats.md): NEMO-like grid and field files, model
  file reading, particle files, CF trajectory output.
- [Numerical methods](numerics.md): equations of motion, interpolation,
  time stepping, boundary behaviour, measured accuracy.
- [Test cases](test_cases.md): analytic axisymmetric vortex (equations).
- [Decisions](../decisions/): recorded architectural and scientific decisions.

Planned: sub-grid diffusion, tracer tagging, connectivity diagnostics,
NEMO curvilinear and CROCO readers, MPI/GPU execution.
