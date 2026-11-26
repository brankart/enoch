# Example: Tromelin experiment on Adastra (CROCO SWIO ensemble, 2017–2019)

Ecological connectivity from Tromelin Island in the 30 members of the CROCO
South West Indian Ocean (SWIO) ensemble, on the AMD Genoa CPUs of Adastra
(CINES). This is the CPU counterpart of `examples/jeanzay_po_full` (NEMO,
GPU).

- **Seeding** (`seed_tromelin.toml`):
  - a Gaussian cloud centred at 54.525°E, 15.892°S, σ = 0.05° (about 5 km), at 10 m depth;
  - continuous release from 2017-01-03 to 2020-01-01, uniform on the 30-min clock;
  - 36 462 480 particles, about 10⁶ per 30 days;
  - the same particles for all members.
- **Advection** (`advect.toml`):
  - `cgrid_flux` interpolation, RK4 with Δt = 30 min, no diffusion;
  - daily output; 180 days per particle (or until the end of the 2019 files).
- **Connectivity**, cells (`connectivity_cells.toml`):
  - first arrival in the model cells and in blocks of 3 × 3 and 5 × 5 cells;
  - 5-day release and delay bins, up to 180 days, with the occupancy.
- **Connectivity**, areas (`connectivity_areas.toml`):
  - first entry into boxes around the Glorieuses Islands, Juan de Nova and Reunion;
  - with the per-particle table, for the arrival time and depth figures (`enoch_viz.arrival`).

- **Entropy diagnostics** (`entropy.toml`):
  - entropy and relative entropy of the occupancy distributions (blocks of 5 × 5 cells, 30-day release windows);
  - the split of the information into a forced and a chaotic part (`enoch entropy`, after the cells connectivity);
  - about 1.5 min on 8 threads.

## Run directory

    grid/croco_grid_swio2.nc
    data/run_swio2_stoens30_{2017,2018,2019}_ini/<member>swiose_avg.nc   # members 001-030
    work/                                                               # outputs (large: use the work space)

## Run

From the run directory, with the `.toml` files copied there:

```sh
sbatch $HOME/github/enoch/examples/adastra_tromelin/run_seed.sbatch          # particle file
sbatch $HOME/github/enoch/examples/adastra_tromelin/run_advect.sbatch        # 30 members x 64 parts
sbatch $HOME/github/enoch/examples/adastra_tromelin/run_connectivity.sbatch  # counts by cell
CONFIG=connectivity_areas.toml sbatch $HOME/github/enoch/examples/adastra_tromelin/run_connectivity.sbatch
julia -t 8 $HOME/github/enoch/bin/enoch.jl entropy entropy.toml               # small: a login node or a short job
```

Set the project account in the `#SBATCH --account` lines. For the
installation of Julia and EnOCH on Adastra, see the main README.

## Cost (measured, members 4–30)

- **Advection:**
  - 64 parts per member, one core per part;
  - 27 members (1728 tasks) on 9 nodes, in 2.9 h elapsed;
  - 146–154 core-hours per member;
  - `run_advect.sbatch` runs the 30 members on 10 nodes (1920 tasks).
- **Trajectories:** 64 files of about 0.6 GB per member, about 38 GB per member.
- **Connectivity files:** about 0.55 GB per member (cells) and 0.28 GB per member (areas).
