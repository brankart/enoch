# GPU execution

`[compute] device = "cuda"` (NVIDIA, e.g. V100 on Jean-Zay) or `"amdgpu"`
(AMD, e.g. MI250X on Adastra) advects the particles on a GPU.

**Status:**
- **NVIDIA (`cuda`): validated** on Jean Zay V100 GPUs. The first test
  (`examples/jeanzay_po/`, job 138584) agreed with the CPU at every output,
  and the full Po experiment then ran on 30 members, one V100 per member
  (`examples/jeanzay_po_full/`).
- **AMD (`amdgpu`):** implemented with the same kernels, but not yet run on
  an AMD GPU.

## What runs where

- **CPU:** reading and converting the velocity records (as for
  `device = "cpu"`, with background reading if enabled), tracer sampling and
  trajectory output.
- **GPU:** the time stepping, boundaries, diffusion and releases of all the
  particles of one (member, label, part): one kernel per time step.
- **Copies:**
  - the grid and the particles are copied to the GPU once per label;
  - every record is copied to the GPU once, after it is read;
  - particles are copied back to the CPU only at the steps where some
    particle has an observation, and only the range of particles in flight
    (with a progressive release on the time-step clock, this is every
    step).
- **Precision:** Float64 positions and arithmetic, as on the CPU (both V100
  and MI250X have fast Float64). `[input] storage = "float32"` halves the
  GPU memory used by the records.
- **Memory on the GPU:** about (number of slots × 4 fields × one record)
  plus 80 bytes per particle. For example, the CROCO SWIO grid (10.8 M
  points per record, Float64, 4 slots) needs about 1.4 GB, and 10⁷
  particles need 0.8 GB.

## Expected agreement with the CPU

The same per-particle functions run on the CPU and on the GPU, so the
arithmetic is the same. The results are still not bit-identical:
- GPU compilers fuse multiplications and additions;
- `log`, `sin`, `cos` come from the GPU's own math library.

**Agreement criterion** (proposed before the first GPU run; on V100, the
agreement was closer than this, see "Verification"):
- after one time step, positions agree within 10⁻⁶ of a grid cell;
- afterwards, single trajectories diverge where the flow is chaotic, so
  longer runs are compared statistically (spread, losses, connectivity).

## Installation (once, on a login node with internet access)

The GPU packages are optional dependencies of EnOCH. Install them in a
separate environment, e.g. `envs/cuda` or `envs/amdgpu` in the repository,
which git ignores:

```sh
cd enoch
# NVIDIA (Jean-Zay):
julia --project=envs/cuda -e 'using Pkg; Pkg.develop(path="."); Pkg.add(["CUDA", "KernelAbstractions", "Adapt"]); Pkg.precompile()'
# AMD (Adastra):
julia --project=envs/amdgpu -e 'using Pkg; Pkg.develop(path="."); Pkg.add(["AMDGPU", "KernelAbstractions", "Adapt"]); Pkg.precompile()'
```

Then run EnOCH with that environment:

```sh
export ENOCH_PROJECT=$PWD/envs/cuda        # used by bin/enoch.jl
julia bin/enoch.jl advect advect.toml      # with [compute] device = "cuda"
```

- CUDA.jl downloads its own CUDA toolkit at installation. On compute nodes
  without internet, it must find it in the depot (`JULIA_DEPOT_PATH`).
- AMDGPU.jl uses the ROCm libraries of the system: load the site ROCm
  module before installing and in job scripts (on Adastra, e.g.
  `module load rocm`; to check with the CINES documentation).
- To check an installation without a GPU, use `[compute] device =
  "ka_cpu"`: the same kernels run on the CPU backend of
  KernelAbstractions. It needs only KernelAbstractions and Adapt in the
  environment.

First test on Jean Zay (one V100, CPU and GPU runs compared):
`examples/jeanzay_po/`.

## Several GPUs: one member per GPU

Combine with `--distribute` (see `examples/slurm/`):

```sh
srun --ntasks=8 --gpus-per-task=1 --cpus-per-task=8 \
     julia -t 7,1 bin/enoch.jl advect advect.toml --distribute
```

- Slurm gives each task its own GPU (`CUDA_VISIBLE_DEVICES` or
  `ROCR_VISIBLE_DEVICES`).
- Each task advects its members on that GPU and reads their records on its
  CPU cores.
- No MPI is involved.

## Verification

Checked on this Mac (no GPU):
- **Reference device `"serial"`:** runs the device code path (kernel bodies,
  views of the time windows, copies, synchronisation, output only at
  synchronised steps) on CPU arrays. Results are bit-identical to the CPU
  code in the tests (regular, rotated-curvilinear and CROCO grids;
  diffusion, releases, losses; forward and backward; Float32 storage;
  background reading) and on the CROCO SWIO example.

Checked on Jean Zay (one NVIDIA V100, CUDA toolkit 12.6, Julia 1.12.5;
`examples/jeanzay_po/`, job 138584):
- NEMO MED12 Adriatic, 10⁶ particles, 30 days, `cgrid_flux`, RK4, Kv from
  the model (well-mixed scheme), daily output.
- **Agreement with the CPU** (9 threads): all positions identical within
  1 m horizontally and 1 cm vertically at every daily output (31 outputs),
  and the same final status for every particle (85 lost at the bottom).
- **Speed:** time stepping 42.7 s on the GPU vs 404.2 s on the 9 CPU
  threads (9.5 times faster); advection 54.6 s vs 415.7 s.
- **Full Po experiment** (`examples/jeanzay_po_full/`): 4 686 333 particles
  per member, 5-year tracking, 5.8 h per member on one V100, 30 members.

Not checked:
- `amdgpu` and `ka_cpu`: not run.
- In `[compat]`, only the CUDA.jl version installed on Jean Zay was used;
  the other versions (CUDA 5–6, AMDGPU 1–2, KernelAbstractions 0.9–0.10,
  Adapt 4) are not tested.

## Limits

- One process drives one GPU; the particles of one member are not split
  between GPUs (use `--parts` with `--distribute` for that).
- Reading stays on the CPU. With a GPU, it is usually the slowest part:
  use background reading (`julia -t N,1`), Float32 storage and enough
  particles per GPU.
