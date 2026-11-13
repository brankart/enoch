# Example: first GPU test on Jean Zay (NEMO MED12, Po release)

A short test (a few minutes) of EnOCH on one V100 GPU of Jean Zay, with the
Adriatic extraction of the MED12 ensemble:

- **Seeding** (`seed_po.toml`): 10⁶ particles, uniform in a disc of 10 km
  radius centred at 12.85°E, 44.95°N (about 20 km east of the Po delta tip,
  away from the river runoff cells; water depth 30–35 m), over the whole water
  column, released at the first record of the files (centre of the first
  5-day mean, 1979-06-29 12:00).
- **Advection** (`advect_po.toml`): member 001, 30 days, RK4, Δt = 30 min,
  `cgrid_flux`, Kv from the model (`voavt`, well-mixed treatment), Kh = 0,
  daily output in float32.
- **Tracers** along the trajectories, at every output: temperature and
  salinity (T points, grid_T files) and Kv (W points, grid_W files).
- **Two runs of the same advection** (`run_po_test.sbatch`): on the 10 CPU
  cores of the task (9 threads + 1 reading thread; reference), then on the
  GPU. `compare_po.jl` compares the two trajectory files.

## Data

Run directory with a `data/` directory holding the extraction
(`ncks -d x,269,370 -d y,157,262`, as `extract_region.bash`):

    data/mesh_mask_MED12_adriatic.nc              # same indices as the grid files
    data/001ENS04_5d_<start>_<end>_grid{T,U,V,W}_.nc

The mesh_mask must be cut with the same indices:

    ncks -O -d x,269,370 -d y,157,262 mesh_mask_MED12_v75_full.nc data/mesh_mask_MED12_adriatic.nc

The file patterns use `*` for the dates: the files of a member are joined in
the order of their names (i.e. of their dates).

## Run

1. Once, on a login node: `sh setup_cuda_env.sh` (EnOCH + CUDA,
   KernelAbstractions, Adapt, NCDatasets in `envs/cuda`, Julia depot in
   `$HOME/.julia`). CUDA.jl uses the toolkit of the module `cuda/12.6.3`
   (V100: a 12.x version, CUDA 13 dropped compute capability 7.0) instead of
   downloading its own (≈ 2–3 GB), so the depot stays near 1 GB.
2. From the run directory:
   `sbatch $HOME/github/enoch/examples/jeanzay_po/run_po_test.sbatch`.
   The script reads the time of the first record, writes the configurations
   to `work/` (`@T0@` and `@DEVICE@` replaced), seeds, advects on the GPU
   (`work/cuda/`, first, so that a CUDA failure stops the job early) and on
   the CPU (`work/cpu/`), and compares the two.

## What to look at

- **Timing:** the last line of each advection gives the reading, stepping
  and output times; `/usr/bin/time` gives the elapsed time and the memory.
- **Agreement GPU/CPU** (criterion of docs/src/gpu.md): the comparison table
  gives, per day, the fraction of identical positions and the separations.
  The arithmetic is the same, but the GPU fuses multiply-adds, so single
  trajectories may separate where the flow is chaotic or where a vertical
  jump of the Kv scheme is decided near a threshold; the clouds (mean depth,
  spreads, losses) must agree statistically.

## Checked on a Mac (no GPU)

With the 10-day MED12 files of members 001–002 cut with the same indices
(5 days instead of 30): seeding, advection on the threaded CPU path and on
the `serial` device (the device code path on one thread) give bit-identical
trajectories, statistics and losses (14 lost at the bottom of 10⁶); the
stepping takes 25 s on 7 threads. Kv sampled at W points along the
trajectories; trajectories identical with and without tracers. Not checked
there: grid_T tracers (no grid_T files), the CUDA kernels.

## First run on Jean Zay (job 135476, 2026-11-13)

- CUDA: local toolkit 12.6 of the module, V100 (sm_70), Julia 1.12.5: works.
- Seeding: 11 min, because `depth_max_m = 10000` made 99.7 % of the depth
  draws fall below the bottom (now 100 m, which is deeper than the local
  bottom, 36 m; same distribution).
- CPU, 9 threads: 30 days in 434 s (stepping 422 s, reading 1.5 s, output
  10 s), 2.8 GB resident; 79 of 10⁶ lost at the bottom.
- GPU: kernel compilation failed: the random walk with model Kv kept its
  `CuArray`s (no Adapt rule for `RandomWalk`/`ModelDiffusivity`). Fixed in
  `a1bec98`.

## Second run on Jean Zay (job 138584, 2026-11-13, commit `78b6e65`)

| | GPU (1 V100) | CPU (9 threads) |
|---|---|---|
| advection, 30 days, 10⁶ particles | 54.6 s (stepping 42.7 s, output 9.8 s) | 415.7 s (stepping 404.2 s, output 10.2 s) |
| elapsed (with Julia start and compilation) | 111.5 s | 454.9 s |
| host memory (max resident) | 3.8 GB | 2.7 GB |
| final status | 999 915 active, 85 lost at the bottom | same |

- Stepping is 9.5 times faster on the GPU than on 9 CPU threads.
- CPU and GPU agree at every daily output: all positions are identical
  within 1 m horizontally and 1 cm vertically, and the final status is
  the same for every particle. No Kv jump decision flipped in this run.
- Seeding: 30 s, including Julia start (11 min before).
- Trajectory file: 1.13 GB per run (31 daily outputs, with T, S and Kv).
