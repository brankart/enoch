# Example: Po pilot on Jean Zay (one member, 6 years, one V100)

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

The period 1987–1995 covers the Eastern Mediterranean Transient, when Adriatic deep-water formation was not typical; 1999 is after it.

Maps, on any machine with the Python packages (the map file is small):

    python plot_first_passage.py analysis/first_passage_map.nc -o analysis/first_passage.png

### Local test (no GPU, no Slurm)

With a few days of files in `data/`, for example the 10-day files of 1979:

    RELEASE_START=1979-06-29 RELEASE_DAYS=2 TRACK_DAYS=2 NPART=20000 DEVICE=cpu \
        ENOCH_PROJECT=$HOME/github/enoch bash run_pilot.sbatch

## Expected cost

These are estimates from job 138584 (30 days, 10⁶ particles: GPU stepping 42.7 s), not measured.

- **Stepping:** about 5·10⁶ particle-years in flight (10⁶ particles × 5 years). That is about 45–60 min on one V100.
  - The ramps at the start and at the end have fewer particles, so the GPU is used less efficiently there.
  - Lost particles cost only a status test.
- **Output:** 58 GB. Each particle has 1827 observations of time (float64) and of lon, lat, depth, T, S, Kv (float32), and particles lost early are filled with NaN. Writing it takes about 10 min at the rate of job 138584.
- **Reading the inputs:** about 440 records of each grid, mostly hidden behind the stepping.
- **Analysis:** reads the 58 GB once; mostly I/O, about 5–15 min.
- **Total:** about 1.5 h. The limit is set to 4 h in `qos_gpu-t3` (whose limit is 20 h). Charged as 1 GPU for the elapsed time.

EnOCH cannot resume an advection from a saved state. A run must therefore fit in one job. This one should, with a wide margin.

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
