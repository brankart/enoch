# Example: NEMO MED12 ensemble (curvilinear grid)

Advects three Gaussian clouds (Gulf of Lion, Strait of Sicily, Cretan
Passage; 2000 particles each, 10 m) for 5 days in members 001 and 002 of
the MED12 ensemble (1/12°, 75 z-levels with partial bottom cells, 5-day
mean outputs), then makes trajectory maps.

## Data

The NEMO files are not in the repository. Create a link `data` in this
directory to the directory holding them:

```sh
ln -s /path/to/Nemo data
```

Files used: `mesh_mask_MED12_v75_full.nc` and
`{001,002}ENS04_5d_19790627_19790706_grid{U,V,W}_.nc` (variables
`vozocrtx`, `vomecrty`, `vovecrtz`; time `seconds since 1949-12-01 00:00:00`).
Each file holds two 5-day means (centred on 1979-06-29 12:00 and
1979-07-04 12:00): the run covers the 5 days between the two centres
(no extrapolation in time).

## Run

```sh
sh run.sh                                   # seed, advect, figures in work/
julia -t auto --project=../.. checks.jl     # consistency checks
```

`checks.jl` verifies, on the real fields: one-step displacement speed and
direction against the interpolated grid-oriented (u, v); forward-backward
reversibility over 5 + 5 days; separation between the two members; vertical
motion. Results are recorded in `docs/src/numerics.md`.

## Full ensemble

For 30 members × 40 years use one process per member (`--member M`), file
patterns with `*` (e.g. `data/{member}ENS04_5d_*_gridU_.nc`, files sorted by
name, i.e. by date) and `load = "progressive"`: one record of one variable
takes 90 MB in memory (567 × 264 × 75 × 8 bytes), so a yearly file
(73 records × 3 variables ≈ 20 GB) cannot be loaded at once.
