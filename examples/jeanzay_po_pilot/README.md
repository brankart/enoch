# Example: Po pilots on Jean Zay (one member with 10⁶ particles; 8 members with 10⁵)

Pilot run of the Po study (SIMUMED2), to design the 40-year × 30-member
ensemble. It measures the probability that Po water reaches deep water, the
losses over time, and the cost of a multi-year run.

- **Seeding** (`seed_pilot.toml`): 10⁶ particles in the Po disc of
  `examples/jeanzay_po` (12.85°E, 44.95°N, 10 km radius, whole water column).
  Release times are uniform over one year on the 30-min clock (about 83 000 per
  month), from the first record of the files at or after `RELEASE_START`
  (default 1999-01-01).
- **Advection** (`advect_pilot.toml`): member 001, each particle tracked for
  1826 days (5 years, a whole number of daily outputs).
  - RK4, Δt = 30 min, `cgrid_flux`, Kv from the model (`voavt`, well-mixed treatment), Kh = 0.
  - Coast reflect, bottom lost, open boundary lost.
  - Daily output of positions, T, S and Kv (float32), on the GPU.
  - The physics is the same as `examples/jeanzay_po`, where CPU and GPU agreed (Jean Zay job 138584).
- **Analysis** (`analyse_pilot.jl`, run at the end of the job): candidate measures of the transfer to deep water. No definition of "deep water" is fixed (see below).

## Files

| File | Role |
|---|---|
| `run_pilot.sbatch` | Slurm job: times from the files, seeding, GPU advection (GPU memory logged every minute), analysis |
| `start_time.jl` | Start time = first record at or after `RELEASE_START`. Checks the units, the calendar and that the files cover the whole run. |
| `seed_pilot.toml`, `advect_pilot.toml` | Templates; the filled configurations are written to `work/` |
| `analyse_pilot.jl` | Analysis of the trajectory file (one pass, by blocks of 10 000 particles) |
| `plot_first_passage.py` | Maps of the first passage below each depth (Python: numpy, matplotlib, netCDF4) |
| `run_ensemble.sbatch` | Ensemble pilot: Slurm array, members 001–008, 10⁵ particles each, otherwise `run_pilot.sbatch` unchanged |
| `ensemble_spread.jl` | Spread between members against the counting noise, from the `events.nc` of each member |

## Run

The directory is self-contained: copy it anywhere and add a link `data` to the extracted MED12 files:

    data/mesh_mask_MED12_adriatic.nc            (ncks -d x,269,370 -d y,157,262, as the grid files)
    data/001ENS04_5d_*_grid{U,V,W,T}_.nc

The files must cover the run: from the first record at or after 1999-01-01 to about 2005-01-05 (start + 365 + 1826 days). `start_time.jl` stops the job otherwise. All years may stay in `data/`: only the needed records are read.

    sbatch run_pilot.sbatch

Outputs:
- `work/`: filled configurations and the particle file.
- `work/output/`: trajectories, about 58 GB. `work` can therefore be a link to SCRATCH.
- `analysis/`: tables and maps, small.
- `gpu_memory.log` and the Slurm files `enoch_pilot.o*`, `enoch_pilot.e*`.

Settings are environment variables, for example `RELEASE_START=2001-01-01 sbatch run_pilot.sbatch`:

| Variable | Default | Meaning |
|---|---|---|
| `RELEASE_START` | 1999-01-01 | first release: first record at or after this date |
| `RELEASE_DAYS` | 365 | release period |
| `TRACK_DAYS` | 1826 | tracking duration of each particle |
| `NPART` | 1000000 | particles released over the period |
| `MEMBER` | 1 | ensemble member |
| `DEVICE` | cuda | `cpu` for a local test |
| `ANALYSE` | 1 | 0: advection only |
| `ENOCH_DIR` | `$HOME/github/enoch` | EnOCH repository |
| `ENOCH_PROJECT` | `$ENOCH_DIR/envs/cuda` | Julia environment (see `examples/jeanzay_po/setup_cuda_env.sh`) |
| `PILOT_WORK` | `work` | configurations, particle file, `output/` (trajectories) |
| `PILOT_ANALYSIS` | `analysis` | analysis results |
| `PILOT_GPULOG` | `gpu_memory.log` | GPU memory, sampled every minute |

The period 1987–1995 covers the Eastern Mediterranean Transient, when Adriatic deep-water formation was not typical; 1999 is after it.

Maps, on any machine with the Python packages (the map file is small):

    python plot_first_passage.py analysis/first_passage_map.nc -o analysis/first_passage.png

### Local test (no GPU, no Slurm)

With a few days of files in `data/`, for example the 10-day files of 1979:

    RELEASE_START=1979-06-29 RELEASE_DAYS=2 TRACK_DAYS=2 NPART=20000 DEVICE=cpu \
        ENOCH_PROJECT=$HOME/github/enoch bash run_pilot.sbatch

## Measured cost (Jean Zay job 147056, 10⁶ particles, member 001, 1999 releases)

| | |
|---|---|
| Whole job (seeding to analysis) | 1 h 42 min, i.e. about 1.7 GPU-hours |
| Advection | 5638 s: stepping 3367 s, output 2200 s, field reading 2 s (28 s hidden) |
| Analysis | 425 s (378 s to read the 59 GB) |
| Memory | GPU 1.1 GB; host 5.0 GB (advection), 1.9 GB (analysis) |
| Trajectory file | 59.1 GB |

- **Lost particles are not free.** A particle stays in the stepping range from its release to the end of its tracking, lost or not.
  - With 10⁶ particles in range, the stepping fell only from 2.12 to 1.51 s per model day while the active fraction fell from 62 % to 13 % (yearly means 2000–2003).
  - The cost follows the particles in range (release rate × tracking duration) more than the active ones.
- **Output (2200 s):** mostly the sampling of T, S and Kv, not the file writing.
  - In that version, the tracers were sampled once per group of particles released at the same time step, at a fixed cost of about 50 µs per group.
  - Here there were up to 365 groups per time step, i.e. about 1.2 s per model day whatever the number of particles; with releases spread over 5 years in range, about 5 s.
  - **Fixed since (SIMUMED3b):** one sampling per output step, with identical values. Local benchmark, 10⁶ particles in range: 1.26 → 0.14 s per model day (1-year releases), 5.3 → 0.17 s (5-year releases).
- **Splitting a run:** `--part K/N` splits the particles, sorted by release time, into N consecutive blocks, i.e. release periods. Each part runs from its first release to the end of its tracking.
  - The random walk is counter-based (particle id, step), so the parts together are identical to a single run. Checked bitwise on a local run with 2 parts.
  - Each part writes its own file with the same layout, holding a subset of the particles.
- EnOCH cannot resume an advection from a saved state, so a run must fit in one job.

### Ensemble pilot (`run_ensemble.sbatch`)

Members 001–008, the same releases and settings as the first pilot (1999, 5-year tracking, daily output, same seeding: all members release the same particles at the same times), 10⁵ particles each. One array task per member, one V100 each.

    sbatch run_ensemble.sbatch
    # when all tasks are done (a few seconds, CPU):
    julia --project=$HOME/github/enoch/envs/cuda ensemble_spread.jl analysis/ensemble analysis/m0*/events.nc

- **Expected cost:** about 20 min per member, about 3 GPU-hours in total (estimate, with the sampling fix).
  - The stepping has a fixed part of roughly 0.25 s per model day, uncertain, that this run will measure (about 10 of the 20 min).
- **Outputs:**
  - `work/mNNN/output/traj_po_mNNN.nc` (about 6 GB each);
  - `analysis/mNNN/` (the analysis of the first pilot, `gpu_memory.log`), `enoch_ens.o<job>_<member>`;
  - `analysis/ensemble/summary_ensemble.md` and `indicators.csv`.
- **Input files:** `data/00{1..8}ENS04_5d_*_grid{U,V,W,T}_.nc` covering 1999-01-05 to 2005-01-04, i.e. the files of the years 1999 to 2005 (from the one holding the first record at or after 1999-01-01) for each member. `start_time.jl` checks the U files of each member; V, W and T must cover the same period.
- **`ensemble_spread.jl` indicators:** reached each depth (all releases, by release season), first passage below each depth per winter (December–April; also with a first stay > 30 days), and southward Otranto crossings per year (all, and below 400 m).
- **Statistics:** for each indicator, the mean, the counting noise of one member (binomial), the spread between members after removing it (with a 95 % interval), F = observed variance / counting variance and its 95 % point without spread, and the particles needed for a counting noise of a third of the spread.
- With 8 members, a spread is known within about ±50 % in variance: this run gives an order of magnitude, enough to choose the particle number.

## Analysis outputs (`analysis/`)

- `summary.md`, also printed in the job output:
  - final status and losses by age (coast, bottom, open boundary);
  - mean time in flight;
  - fraction of particles that reached 100, 200, 400 and 600 m at least once, by age and by release month;
  - for each depth, where the first passage happened (latitude bands), the Kv at the passage, and the length of the first stay below the depth (a measure of whether daily sampling is enough);
  - southward crossings of the Strait of Otranto: T, S and depth by depth class and by season, and the fraction that had been below 200 m before crossing;
  - expected counting error of the full study (per member and season, per member and year, per season over 30 members), and the release rate that keeps about 10⁶ particles in flight.
- `events.nc`: per particle, release, status, loss, first passage below each depth (age, position, Kv, first stay) and the Otranto crossing.
  - Other definitions of deep water can be explored from this file without reading the trajectories again.
- `first_passage_map.nc`: first passages per model cell, split by Kv at the passage (≥ or < 0.01 m²/s). Plotted by `plot_first_passage.py`.
- `daily_depth_fractions.csv`: per day of the run, the particles released, those with a position, and those below each depth.

**Conventions:**
- Everything comes from the daily outputs. An excursion below a depth that starts and ends between two outputs is not seen.
- Kv at a first passage is the larger of the values at that output and at the previous one.
- The Otranto section is the straight line from 18.45°E, 40.078°N (Salento, just inland of Capo d'Otranto) to 19.30°E, 40.43°N (Karaburun).
- "Lost at the open boundary" means leaving through the south edge of the extraction (39.9–40.2°N, Ionian Sea). It is south of the strait; the western part of that edge (Tyrrhenian Sea) cannot be reached from the Adriatic.
