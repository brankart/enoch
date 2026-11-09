# File formats

## NEMO-like input files (written by `enoch vortex`)

Dimensions are listed as in `ncdump` (slowest first). In Julia arrays the
order is reversed: `uo[i, j, k, n]`.

### `<prefix>_mesh_mask.nc`

| Variable | Dimensions | Units | Content |
|---|---|---|---|
| `glamX`, `gphiX` (X = t, u, v, f) | (t, y, x) | degrees_east / degrees_north | longitude, latitude of X points |
| `e1X`, `e2X` | (t, y, x) | m | zonal, meridional scale factors |
| `e3t_0`, `e3u_0`, `e3v_0` | (t, z, y, x) | m | layer thickness |
| `gdept_0`, `gdepw_0` | (t, z, y, x) | m, positive down | depth of T and W points |
| `gdept_1d`, `gdepw_1d`, `e3t_1d` | (t, z) | m | same, 1D |
| `tmask`, `umask`, `vmask`, `fmask` | (t, z, y, x) | – | 1 ocean, 0 land |

Staggering (NEMO convention, same index for a cell and its east/north faces):
U(i, j) is half a cell east of T(i, j), V(i, j) half a cell north, F both;
W(k) is the top face of T cell k (k = 1 at the surface).

### Field files `<prefix>_grid_{U,V,W,T}[_NNNN].nc`

| File | Variable | Dimensions | Units |
|---|---|---|---|
| grid_U | `uo` eastward velocity | (time_counter, depthu, y, x) | m s-1 |
| grid_V | `vo` northward velocity | (time_counter, depthv, y, x) | m s-1 |
| grid_W | `wo` vertical velocity, positive upward | (time_counter, depthw, y, x) | m s-1 |
| grid_T | `angdist` tracer | (time_counter, deptht, y, x) | degree |

Each file also holds `nav_lon`, `nav_lat` (y, x), its depth coordinate and
`time_counter` in `seconds since <time_origin>` (calendar `standard`).
With `records_per_file > 0` the time axis is split into a numbered sequence
of files (`_0001`, `_0002`, …).

Global attributes store every parameter as `<section>.<name>` (booleans as
strings), plus `title`, `source` (code version) and `comment`.

**Compatibility note.** The layout follows NEMO / XIOS conventions as known
to the authors. Variable names and dimensions differ between NEMO versions
and output configurations; the NEMO reader (plan step 9) will make them
configurable and must be checked against real files.

## Reading model files (`enoch advect`)

- **Grid** (`[input] grid_file`, `grid_type = "regular_lonlat"`): NEMO-like
  mesh_mask with `glamt`, `gphit`, `glamu`, `gphiv`, `gdept_1d`, `gdepw_1d`,
  `e3t_1d`, `tmask`. The grid must be a regular lon-lat grid (checked to
  1e-6°) with U/V points half a cell east/north of T points. Bottom face =
  `gdepw_1d[nz] + e3t_1d[nz]`. The sphere radius is a parameter (not in NEMO files).
- **Curvilinear grid** (`grid_type = "curvilinear"`): NEMO mesh_mask with
  `glam*`, `gphi*`, `e1*`, `e2*` at T, U, V, F points, `gdept_1d`,
  `gdepw_1d`, `e3t_1d`, `tmask`, and `e3t_0` (partial bottom cells; full
  cells assumed if absent). Tested with `mesh_mask_MED12_v75_full.nc`.
  Velocities must be the grid-oriented components written by NEMO
  (e.g. `vozocrtx`, `vomecrty`, `vovecrtz`).
- **CROCO grid** (`grid_type = "croco"`): `lon_rho`, `lat_rho`, `pm`, `pn`,
  `mask_rho`, `h` from the grid file; s-coordinate parameters (`Vtransform`
  and `hc` as variables or global attributes, `s_rho`, `Cs_rho`, `s_w`,
  `Cs_w`) from `vertical_file` (default: first `w_files` file). Velocity
  files: `u` (xi_u, eta_rho, s_rho, time), `v` (xi_rho, eta_v, s_rho, time),
  `omega` (`w_var`, at s_w levels) and `zeta` (`zeta_var`) in the `w_files`.
  Tested with the SWIO files (`croco_grid_swio2.nc`, `*swio_test_avg.nc`).
- **Velocity** (`u_files`, `v_files`, `w_files`): path patterns where
  `{member}` is replaced by the member number (zero-padded to
  `member_digits`) and `*` (file names only) matches a sequence of files,
  taken in name order. `{timetag}` is replaced in turn by each tag of
  `time_tags`, and the files of the tags are joined in the order of the
  list (see below). Variables `u_var`, `v_var`, `w_var` with dimensions
  (x, y, z, time) in Julia order, i.e. (time, z, y, x) in ncdump; 2-D
  variables (x, y, time) such as `zeta` are also read.
- **Files split in time** (`{timetag}`): model output is often one file
  per member and per period, e.g. `001file2017.nc`, `001file2018.nc`,
  `002file2017.nc`, … Write the pattern with both tags and list the tags
  in time order:

  ```toml
  [input]
  u_files   = "data/{member}file{timetag}.nc"
  time_tags = ["2017", "2018"]

  [ensemble]
  members = [1, 2]
  member_digits = 3
  ```

  - Member 1 then reads `data/001file2017.nc`, then `data/001file2018.nc`,
    as one time axis, and particles cross from one file to the next.
  - The list gives the order, not the names: tags such as
    `["jan", "feb", "mar"]` are taken in that order.
  - A `*` may follow the tag (`{timetag}_*.nc`): the files of one tag are
    then taken in name order.
  - Tags apply to every pattern that contains `{timetag}` (velocity and
    tracers); a pattern without it is read as before. The tags must be
    non-empty and distinct; a `{timetag}` without tags, or tags with no
    `{timetag}`, is an error.
  - The file of every tag must exist, and times must increase from one
    file to the next; otherwise the error names the two files.
- **Time**: `time_var` with CF units `<seconds|minutes|hours|days> since
  <origin>`; converted to seconds since origin; times must increase strictly
  across the sequence. u, v and w must have the same records and origin.
  Calendars are not interpreted (only offsets are used).
- **Values**: CF-decoded (scale_factor/add_offset); missing and non-finite
  values (NaN occur on land in the MED12 files) → 0; on curvilinear grids
  the model masks are also applied.
- `load = "progressive"` (default) keeps only the records needed by the
  current time step; `"all"` reads every record of the files at the start.
  Both give identical results.

## Particle file (`enoch seed` → `enoch advect`)

One file per label, dimension `trajectory`:

| Variable | Type | Units / meaning |
|---|---|---|
| `trajectory` | Int64 | particle id, `cf_role = trajectory_id` |
| `lon`, `lat` | Float64 | degrees_east, degrees_north |
| `depth` | Float64 | m, positive down |
| `release_time` | Float64 | `seconds since <time_origin>` |
| `source` | Int32 | release site (Gaussian centre index; 0 = undefined) |

Global attributes: `label`, seeding method and all its parameters. The time
origin must be identical (same string) to that of the velocity files,
otherwise `enoch advect` stops.

## Trajectory file (`enoch advect` output)

One file per label and ensemble member (and per particle part with
`--part K/N`): `<directory>/<prefix>_<label>_m<member>[_p<K>of<N>].nc`.
Layout: CF discrete sampling geometry *trajectory*, multidimensional array
representation (`featureType = "trajectory"`, `Conventions = "CF-1.8"`).
`obs` counts the output intervals since the release of each particle:

    time(i, k) = release_time(i) + (k − 1) · obs_interval_s,   k = 1 … nobs,

where `obs_interval_s` = ± `output_interval_s` (negative backward) is a
global attribute. Observation 1 is the release, at the seed position.

The number of observations is the same for every particle:
- with `[advection] tracking_duration_s` = D > 0: nobs = D / `output_interval_s` + 1;
- with D = 0: nobs = `duration_s` / `output_interval_s` + 1.

Particles released less than D before the end of the run are tracked until
the end only; their last observations are empty.

(Before INSTRUCT9c, `time(obs)` was shared by all particles and `obs` was
the common output clock; the Python tools still read those files.)

| Variable | Dimensions (ncdump) | Content |
|---|---|---|
| `trajectory` | (trajectory) | particle id (`cf_role = trajectory_id`) |
| `time` | (trajectory, obs) | observation time, `seconds since <origin>` (NaN where no position) |
| `lon`, `lat`, `depth` | (trajectory, obs) | positions (Float64 or Float32: `precision`) |
| `<tracer>` | (trajectory, obs) | tracer values sampled at the positions (`[tracers] names`; units and long_name copied from the input files; NaN where no position) |
| `release_time`, `source` | (trajectory) | from the particle file |
| `status` | (trajectory) | final status, `flag_values` 0–5, `flag_meanings` not_released active lost_coast lost_bottom lost_open_boundary completed (`completed`: tracked for the whole tracking duration; `active`: still tracked at the end of the run) |
| `time_lost`, `lon_lost`, `lat_lost`, `depth_lost` | (trajectory) | time and position where the particle was lost |

A value is present (time, positions and tracers) when the particle is
active at that time, or was lost or completed exactly then. Otherwise the
values are the fill value NaN (`_FillValue = NaN`).

Global attributes: label, member, part, `obs_interval_s` and all run
parameters. Tracer variables carry `coordinates = "time lon lat depth"`.

**Size:** nobs × particles × (8 bytes for time + 3 positions + tracers).
A particle released late in the run still has nobs observations, so the
tracking duration keeps the files small for progressive releases.
