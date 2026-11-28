# Example: full Po experiment on Jean Zay (MED12 ensemble, 1979–2020)

Lagrangian study of the Po water in the Adriatic (SIMUMED4a): continuous releases off the Po delta over about 38.5 years, each particle tracked for 5 years, one V100 per ensemble member. Same physics and seeding as the pilots (`examples/jeanzay_po_pilot`, Jean Zay jobs 147056 and 160977).

- **Releases** (`seed_full.toml`): uniform seeding in the Po disc (12.85°E, 44.95°N, 10 km radius, whole water column).
  - Release times are uniform on the 30-min clock, at **10 000 particles per 30 days** on average (`RATE`), from the first record of the files to 3 years before their last record (`TAIL_DAYS` = 1096).
  - It is a continuous release at that rate, not a pulse every 30 days.
  - With the MED12 files (1979-06-29 to 2020-12-25): releases 1979-06-29 to 2017-12-25, **4 686 333 particles per member** (about 10 150 per month).
  - The random seed is the same for all members, so every member releases the same particles at the same places and times.
- **Advection** (`advect_full.toml`): RK4, Δt = 30 min, `cgrid_flux`, Kv from the model (`voavt`, well-mixed treatment), Kh = 0; coast reflect, bottom lost, open boundary lost.
  - Daily output of positions, T, S and Kv (float32).
  - Each particle is tracked for 1826 days, or until the end of the files.
- **Tracking:** releases until about 2015-12-26 are tracked for the full 5 years. Those of the last two years (2016–2017) are tracked for 3 to 5 years and keep the status `active` at the end of the run.
  - For 5-year diagnostics, use the releases until 2015-12; the last two years serve 3-year diagnostics.
- **No analysis in the job:** trajectories are analysed afterwards (other indicators and figures: POSTPONED).

## Files

| File | Role |
|---|---|
| `run_full.sbatch` | Slurm array, one task per member (default members 1–10): times and checks, free space, seeding, GPU advection |
| `full_times.jl` | Times of the run and number of particles from the files of the member. It checks the four grids U, V, W, T over the whole run before anything is run. |
| `seed_full.toml`, `advect_full.toml` | Templates; the filled configurations are written to `work/mNNN/` |
| `otranto_binary_entropy.py` | Forced and chaotic information on the crossing of Otranto within 2 years (binary state), from `conn_po_mNNN.nc` (see below) |

## Run

Copy this directory anywhere and add two links:

    data -> the extracted MED12 files:
            data/mesh_mask_MED12_adriatic.nc
            data/NNNENS04_5d_*_grid{U,V,W,T}_.nc     (all years of each member)
    work -> a directory on SCRATCH (about 270 GB per member)

Then:

    sbatch run_full.sbatch                   # members 1-10
    sbatch --array=11-30 run_full.sbatch     # the other members, when ready
    sbatch --array=4 run_full.sbatch         # rerun one member

Use EnOCH from commit `891d327` on (tracer sampling once per output step): before it, the output alone would take about 20 h per member.

### Checks before anything is run

Each one stops the task with a message in `enoch_full.e<job>_<N>`.

- **Input files** (`full_times.jl`), for each of the grids U, V, W, T of the member:
  - time units "seconds since 1949-12-01 00:00:00", Gregorian calendar;
  - record times increasing over the files;
  - U records regular over the run (a gap means a missing file);
  - V, W and T with the same records as U, and the same last record.
- **Output:**
  - not in HOME (`work` must be a link to SCRATCH; `ALLOW_HOME=1` overrides);
  - the file system has enough free space for the trajectory file. The project quota may be lower: check it with `idr_quota_user` before submitting.

### Outputs, per member N (three digits)

- `work/mNNN/output/traj_po_mNNN.nc`: trajectories, about **274 GB** (4 686 333 particles × 1827 observations × 32 B; lost particles hold NaN).
- `work/mNNN/`: `seed_full.toml`, `advect_full.toml`, `particles_po.nc` (about 200 MB), `gpu_memory.log`.
- `enoch_full.o<job>_<N>`, `enoch_full.e<job>_<N>`: times, progress every minute, final status, memory.

For 10 members: about 2.7 TB. Files on Jean Zay's SCRATCH that are not accessed for some time are deleted (IDRIS policy: check the current delay). Copy what you keep to STORE, or analyse soon after the runs.

## Settings

Environment variables, for example `RATE=5000 sbatch --array=1 run_full.sbatch`:

| Variable | Default | Meaning |
|---|---|---|
| `RELEASE_START` | `first` | first release: first record of the files, or the first record at or after a date YYYY-MM-DD |
| `TAIL_DAYS` | 1096 | no release in the last TAIL_DAYS days of the files (3 years) |
| `TRACK_DAYS` | 1826 | tracking of each particle (5 years, whole days) |
| `RATE` | 10000 | particles per 30 days |
| `DEVICE` | cuda | `cpu` for a local test |
| `ENOCH_DIR` | `$HOME/github/enoch` | EnOCH repository |
| `ENOCH_PROJECT` | `$ENOCH_DIR/envs/cuda` | Julia environment (see `examples/jeanzay_po/setup_cuda_env.sh`) |

The working directory of a member is always `work/mNNN`. It cannot be overridden: an inherited value would make members share files, as `$WORK` did in job 160530.

## Expected cost (estimate, not measured at this size)

Cost model fitted on jobs 147056 (10⁶ particles) and 160977 (8 × 10⁵), after the sampling fix:
- stepping: 0.13 s per model day + 1.19 s per model day per 10⁶ particles in range + 1.35 per 10⁶ active;
- output: 0.03 s + 0.15 s per model day per 10⁶ in range.

| | per member |
|---|---|
| Run | 15 155 model days (41.5 years) |
| GPU stepping + output | about 5 h |
| Seeding, start-up | about 3–4 min |
| GPU memory | about 1.1 GB (mostly the fields) |
| Host memory | about 12 GB (extrapolated from 3.3 GB at 10⁵ and 5.0 GB at 10⁶ particles) |

- 10 members: about 50 GPU-hours; 30 members: about 150.
- `qos_gpu-t3` (20 h) with a 12 h limit per task.
- EnOCH cannot resume an advection: a failed member is rerun from the start.
- `enoch advect … --part K/N` splits a member into release periods with identical results (`examples/jeanzay_po_pilot/README.md`), if ever needed.

## Local test (no GPU, no Slurm)

With the 10-day 1979 files in `data/` (5 model days):

    TAIL_DAYS=2 TRACK_DAYS=4 RATE=40000 DEVICE=cpu ENOCH_PROJECT=$HOME/github/enoch \
        SLURM_ARRAY_TASK_ID=1 bash run_full.sbatch

This gives 4000 particles. Those released in the last 2 days of releases end `active`, observed until the end of the files.

## Connectivity by condition (after the runs)

`connectivity_full.toml` counts, from the trajectory files of each member,
destinations defined by conditions (`docs/src/connectivity.md`,
ICONNECT2a): first passage into the depth bands 80–200, 200–400,
400–600 m and below 600 m (with the map of where it happens and the
fraction of particles in each band by age), below 600 m in each winter
(December–April, winters from 1 August), Kv > 1 m²/s (fraction by age),
Kv > 1 m²/s below 200 m (with its map), and the Otranto area (first entry;
first entry below 400 m, `otranto_deep`, with its map and the fraction there
by age; entries below 400 m by year, `otranto_deep_entries`). The thresholds and the Otranto polygon
(`otranto.txt`) are examples to adjust.

    sbatch run_connectivity.sbatch                 # members 1-10, CPU, 40 cores each
    sbatch --array=4 run_connectivity.sbatch       # one member

- **Output:** `work/connectivity/conn_po_mNNN.nc` (on SCRATCH through the
  `work` link; the job stops if this directory is in HOME):
  - `event_<name>` (release, delay) with 5-day bins;
  - for `deep600_winter` and `otranto_deep_entries`, `event_period_<name>`
    by winter;
  - `holds_<name>`, the particles for which the condition holds by age
    (depth bands, `mixing`, `deep_mixing`, `otranto_deep`);
  - `map_first_<name>_b1` (depth bands, `deep_mixing`, `otranto_deep`), the cell of
    the first event, by release bin;
  - a per-particle table of the first event of each destination except
    `mixing` (time, lon, lat, depth; per winter with the reset), with
    `particle_followed_until` for the releases of 2016–2017 tracked less
    than 5 years.
- **No cell maps** (`destination = "none"`): at 5-day bins over 41 years
  they would need 48 GB per member.
- **Cost (measured, job 184978, member 1, 40 cores):** 1908 s for the
  whole step, reading lon, lat, depth and voavt (Float32, about 137 GB per
  member; `time` is not read); counts by destination cell 0.66 GB, one
  pass. Time limit 2 h.
- **Local check:** `connectivity_full.toml` with the 5-day local test run
  (above), by setting `max_delay_s` to the tracking of that test.

### Cell maps with yearly bins (`connectivity_yearly.toml`)

The connectivity to the model cells (the default destinations, every
particle whatever its depth), with blocks of 1 and 3 × 3 cells, release bins
and delay bins of 365 days (5 delay bins up to 1825 days), in a separate run:

    CONFIG=connectivity_yearly.toml sbatch run_connectivity.sbatch

- **Output:** `work/connectivity_yearly/conn_yearly_po_mNNN.nc`, apart from
  the 5-day files (one directory per configuration, so that the Python tools
  find one file per member and label). Standard `first_arrival_b1`,
  `first_arrival_b3` (delay, release, y, x): `enoch_viz.connectivity` and
  `enoch_viz.connectivity_series --locations` read them.
- **Memory:** 0.24 MB per release bin, about 10 MB for the 42 bins. The
  same maps at 5-day bins would take about 53 GB per member, hence
  `destination = "none"` in `connectivity_full.toml`.
- **Bins:** 365 days from the start of the run (1979-06-29 12:00), not
  calendar years (about 10 days of drift over 41 years). The connectivity of
  one release bin is that of all the particles released in those 365 days
  (Σ arrivals / Σ released).
- **Cost:** a second reading of the trajectory files (lon, lat), not
  measured; the 2 h limit of `run_connectivity.sbatch` is expected to be
  enough (the 5-day run with 4 variables took 1908 s).

## Entropy of the crossing of Otranto (`otranto_binary_entropy.py`)

`enoch entropy` works on occupancy maps only. Until it can use the counts
of one destination, this script applies the same diagnostics
(`docs/src/entropy.md`) to a binary state: a particle crossed the Otranto
area within 2 years (`event_otranto`, any depth; `event_otranto_deep`,
below 400 m), or not.

    python otranto_binary_entropy.py work/connectivity    # numpy, xarray

- Members 1–30; climatology: the 35 years of releases from 1980-06-28
  (5-day release bins); windows of 1 year, 30 days and 5 days.
- Output (printed): fraction p of the particles that crossed, entropy of the
  climatology, I_forced, I_chaotic and its null level (members drawn from
  the synoptic probability, 20 draws), relative gains.
- Result (30-day windows): any depth, I_forced = 0.011 nat and
  I_chaotic = 0.0017 nat; below 400 m, 0.051 and 0.0039 nat (null level
  5·10⁻⁵ nat): the crossing is mostly forced. Run time: 1.4 s on a laptop (it
  reads only two small variables of each 0.5 GB file).
