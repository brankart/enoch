# Example: CROCO SWIO ensemble (s-coordinates)

Advects three Gaussian clouds (Mozambique Channel, south of Madagascar,
Mascarene basin; 2000 particles each, 20 m) for 9 days in members 001 and
002 of the South West Indian Ocean CROCO ensemble (432 × 502 points,
50 s-levels, Vtransform = 2, daily means), samples the temperature along
the trajectories and makes maps.

## Data

The CROCO files are not in the repository. Create a link `data` in this
directory to the directory holding them:

```sh
ln -s /path/to/Croco data
```

Files used: `croco_grid_swio2.nc` (horizontal grid, bathymetry, mask) and
`{001,002}swio_test_avg.nc` (variables `u`, `v`, `omega`, `zeta`, `temp`,
s-coordinate parameters `Vtransform`, `hc`, `s_rho`, `Cs_rho`, `s_w`,
`Cs_w`; time `seconds since 2017-01-01 00:00:00`, 10 daily means).

## Run

```sh
sh run.sh                                   # seed, advect, connectivity, figures in work/
julia -t auto --project=../.. checks.jl     # consistency checks
```

Arrival time and arrival depth at areas (after `run.sh`):

```sh
julia -t auto --project=../.. ../../bin/enoch.jl connectivity connectivity_areas.toml
cd ../../visualization && python -m enoch_viz.arrival ../examples/croco_swio/work/connectivity_areas \
    --destination south_box --release-time 2018-01-01 --max-delay 8 --plots time depth joint --depth-step 2
```

`connectivity_areas.toml` defines three example boxes next to the Mascarene
release site (destinations `in <area>` with `table = true`; no cell maps).
`--max-delay 8`: the release bin of 1 day is complete for 8 days only (the
run lasts 9 days).

`checks.jl` verifies, on the real fields: one-step horizontal speed and
direction against the interpolated (u, v); the particle vertical velocity
against the true vertical velocity `w` diagnosed by CROCO (independent of
`omega`); forward-backward reversibility; member separation, losses and
temperature. Results are recorded in `docs/src/numerics.md`.

## Full ensemble

For 30 members × 3 years: one process per member, all started by one
`srun` with `--distribute` (see `examples/slurm/`),
`load = "progressive"` and file patterns with `*` for the sequence of
output files (sorted by name: make sure names sort chronologically).
One record of one 3-D variable takes 87 MB in memory (432 × 502 × 50 × 8
bytes); the example run needs 3.3 GB per process.
