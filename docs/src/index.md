# EnOCH documentation

EnOCH (Ensemble Ocean Connectivity Hub) computes Lagrangian connectivity from
ensemble ocean simulations (NEMO, CROCO).

Contents (to be extended with each implementation step):

- [User parameters](parameters.md): parameter files, validation, extension.
- [Parameter files: reference](parameter_files.md): structure of each `.toml`
  file, every parameter with its default, units and allowed values.
- [Seeding](seeding.md): particle seeding methods (Gaussian on the sphere, lists).
- [Running an advection](running.md): members, labels, parallel execution,
  background reading, Float32 storage.
- [GPU execution](gpu.md): devices, installation of the GPU packages
  (validated on NVIDIA V100; AMD not yet run).
- [File formats](file_formats.md): NEMO-like grid and field files, model
  file reading, particle files, CF trajectory output.
- [Connectivity](connectivity.md): `enoch connectivity`, first-arrival counts
  by release bin and delay bin in destination cells.
- [Entropy diagnostics](entropy.md): `enoch entropy`, information on the
  position of the particles given by the forcing and by the member
  (entropy, relative entropy, null level).
- [Numerical methods](numerics.md): equations of motion, interpolation,
  time stepping, boundary behaviour, measured accuracy.
- [Test cases](test_cases.md): analytic axisymmetric vortex (equations).
- [Decisions](../decisions/): recorded architectural and scientific decisions.

Planned: other ensemble diagnostics, online connectivity, transition matrices,
MPI (one member over several nodes).
