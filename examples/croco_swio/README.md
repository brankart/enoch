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

## Consistency with the model velocities (checks 1 and 2 of `checks.jl`)

There is no analytic solution for real model output, so these checks
compare the displacement of the particles over one short step with the
model fields themselves.

**Setting.** File `001swio_test_avg.nc` (member 001), at an interior record
(exact field, no time interpolation). The 6000 particles of
`seed_sites.toml` (three sites, 20 m depth) are moved by one Euler step of
60 s.

**1. Horizontal: handling of the curvilinear grid.** The displacement of
each particle is compared with the raw CROCO (u, v) interpolated
independently at its starting point, for particles with |(u, v)| > 2 cm/s:
- speed: relative error 7·10⁻⁵ (median), 3·10⁻⁴ (max);
- direction relative to the grid ξ axis: error 0.002° (median), 0.03° (max).

This is a code check: it shows that the transformations between
geographical and grid coordinates (positions, scale factors, orientation
of the grid) are correct on a real curvilinear grid, which the analytic
tests check on synthetic grids only.

**2. Vertical: use of `omega`.** The particle vertical velocity over the
step, −Δdepth/Δt, comes from ω/(∂z/∂κ) (velocity through the moving
s-surfaces) plus the motion of the s-surfaces with ζ and the horizontal
displacement across sloping s-surfaces. It is compared with the vertical
velocity `w` written by CROCO, which EnOCH does not use (independent
output):
- `linear`: correlation 0.997, regression slope 1.002, rms difference
  3.6·10⁻⁶ m/s for an rms `w` of 3.8·10⁻⁵ m/s;
- `cgrid_flux`: correlation 0.93, because within a cell its vertical
  velocity has no horizontal variation.

For comparison, ω alone correlates with `w` at 0.47 only: the motion of
the s-surfaces is an essential part of the vertical velocity, and the
check confirms that ω is interpreted correctly.

**Scheme.** `checks.jl` uses the default interpolation (`linear`): the
numbers of check 1 and the correlation 0.997 are for `linear`; only the
correlation 0.93 was measured with `cgrid_flux` (set
`interpolation = "cgrid_flux"` in the `CrocoVelocity` call to repeat it).
Check 1 has not been repeated with `cgrid_flux`; its error is expected to
be larger, because `cgrid_flux` does not reproduce the linearly
interpolated (u, v) used as reference.

## Full ensemble

For 30 members × 3 years: one process per member, all started by one
`srun` with `--distribute` (see `examples/slurm/`),
`load = "progressive"` and file patterns with `*` for the sequence of
output files (sorted by name: make sure names sort chronologically).
One record of one 3-D variable takes 87 MB in memory (432 × 502 × 50 × 8
bytes); the example run needs 3.3 GB per process.
