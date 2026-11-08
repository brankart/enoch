# 0007 — Parallel execution: distribution, background reading, storage, devices (request F)

Date: 2026-11-08.

| Decision | Rationale | Status |
|---|---|---|
| One parallel launch without MPI: `--distribute` shares the (member, part) units round robin among the Slurm tasks (`SLURM_PROCID`, `SLURM_NTASKS`; or `--task K/N`) | Units are independent; no MPI.jl to bind to Cray MPICH; any number of nodes (report-INSTRUCT8 §1.4) | approved (INSTRUCT8a) |
| MPI (one member over several nodes with a shared field read) postponed | Not needed for current applications | approved (INSTRUCT8a) |
| Background reading (`[input] prefetch`, default true) only with an interactive thread (`julia -t N,1`); the time loop then runs on the default pool | Otherwise the reading takes a thread from the particle loop, or blocks the main task during long C calls; results bit-identical | proposed |
| All NetCDF/HDF5 calls serialised by one lock | The libraries are not thread-safe, even across files | proposed |
| `[input] storage = "float32"` optional, default `"float64"` | Halves memory; exact for Float32 files; changes results at round-off level, so not the default | approved (INSTRUCT8a: option) |
| Devices: per-particle functions shared by CPU loops and kernels; reference `SerialDevice`; GPU through KernelAbstractions in package extensions | One code for the physics; CPU users need no GPU package; the device path is testable without a GPU | proposed |
| GPU packages (KernelAbstractions, Adapt, CUDA, AMDGPU) as weak dependencies in a separate environment (`ENOCH_PROJECT`) | Approved packages, but optional: the CPU installation stays unchanged | proposed |
| Float64 on the GPU | V100 and MI250X have fast Float64; no change of the numerical scheme | approved (report-INSTRUCT8 §1.7) |
| GPU vs CPU agreement: within 10⁻⁶ of a grid cell after one step, statistical afterwards | GPU arithmetic differs at round-off; trajectories are chaotic | proposed (report-INSTRUCT8 §4) |
