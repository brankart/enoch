# Parameter files: reference

Every EnOCH command reads one TOML parameter file. This page describes the
structure of each file and lists **every parameter**, with its type, default,
units and admissible values.

- **The tables are generated from the code.** They come from the parameter
  schemas (`src/Parameters/parameter_specs.jl` and the `*_SCHEMA` definitions),
  the same ones that validate the files.
  - Regenerate them with `julia --project=. docs/generate_parameter_reference.jl`.
  - `test/test_parameters.jl` fails if they are out of date.
- **The text around the tables is written by hand.** It explains the
  sections and the constraints between parameters.
- **General rules** (validation, types, units in names): see
  [parameters.md](parameters.md).
- **Template:** `julia bin/enoch.jl params <schema>` prints a commented
  template with all defaults, as valid TOML.

## Overview

| File (example name) | Command | Schema | Reads | Writes |
|---|---|---|---|---|
| `seed.toml` | `enoch seed seed.toml` | `seed` | model grid (and, for CROCO, a model output file) | one particle file per label |
| `advect.toml` | `enoch advect advect.toml [--member M] [--part K/N \| --distribute --parts N]` | `advect` | model grid, velocity (and tracer) files, particle files | trajectory files, one per (label, member[, part]) |
| `connectivity.toml` | `enoch connectivity connectivity.toml [--member M] [--label L] [--distribute]` | `connectivity` | trajectory files, model grid | connectivity counts, one file per (label, member) |
| `entropy.toml` | `enoch entropy entropy.toml [--label L]` | `entropy` | connectivity files of all members (occupancy) | entropy diagnostics, one file per label |
| `vortex.toml` | `enoch vortex vortex.toml` | `vortex` | — | analytic test case (grid, velocity, tracer files) |
| `vortex_check.toml` | `enoch vortex-check vortex_check.toml` | `vortex_check` | — | accuracy report on the analytic vortex |

**Validation applies to all files:**
- A missing parameter takes its default.
- **required** parameters have no default and must be given.
- Unknown sections or names (typos), wrong types, values outside the bounds
  or not among the allowed values are all reported together, before any
  computation.
- An integer is accepted where a real is expected, but not the reverse.

**How the files fit together** (the usual sequence is seed → advect →
connectivity):
- **Time:** release times in the particle file are in seconds since
  `[seeding] time_origin`. This origin must be the time origin of the
  velocity files; `enoch advect` checks it. `[advection] start_time_s` is on
  the same clock.
- **Labels:** the `[seeding] label` of each seed file must appear in
  `[particles] labels` of `advect.toml` and `connectivity.toml`. The
  particle file is found through `[particles] files`, where `{label}` is
  replaced.
- **Members:** `[ensemble] members` and `member_digits` must be the same in
  `advect.toml` and `connectivity.toml`. Trajectory file names contain the
  member number, padded with zeros to `member_digits`.
- **Trajectory files:** `enoch advect` writes
  `<directory>/<prefix>_<label>_m<member>.nc`, or
  `..._m<member>_p<K>of<N>.nc` when the particles are split into parts.
  `[input] trajectory_files` of `connectivity.toml` must match these names.
  - **Run settings:** the connectivity reads the time step, duration,
    direction, tracking duration and output interval of the advection from
    the trajectory files' global attributes. It doesn't need `advect.toml`.
  - **Consistency:** the files of one (label, member) must agree on these
    settings; this is checked.
- **File patterns:** `{member}` and `{label}` are replaced. In `advect.toml`,
  `{timetag}` is also replaced by each entry of `[input] time_tags`. A `*` in
  the file name matches several files, taken in name order.

## Seed file (`enoch seed`)

Creates the particle file of **one label**. Run it once per label.

**Structure:**
- **`[seeding]`** (always used): method, label, output file, time origin,
  model grid, random seed.
- **One method section:** `[gaussian]`, `[uniform]`, `[points]` or `[csv]`.
  Only the section named by `[seeding] method` is used; the others may be
  absent.

**Example** (progressive release of a Gaussian cloud, CROCO grid):

```toml
[seeding]
method = "gaussian"
label = "tromelin"
output_file = "work/particles_{label}.nc"
time_origin = "2017-01-01 00:00:00"
grid_file = "grid/croco_grid_swio2.nc"
grid_type = "croco"
vertical_file = "data/run_swio2_stoens30_2018_ini/001swiose_avg.nc"

[gaussian]
release = "uniform"
release_step_s = 1800.0
release_times_s = [172950.0, 94608150.0]
particles_per_center = 36462480
center_lon_deg = [54.525]
center_lat_deg = [-15.892]
sigma_deg = 0.05
depth_m = 10.0
```

**Methods** (details and equations in [seeding.md](seeding.md)):

| `method` | Particles | Needs |
|---|---|---|
| `"gaussian"` | Gaussian clouds on the sphere around each centre, at one depth; draws on land are drawn again | `grid_file` |
| `"uniform"` | uniform per unit volume of water in circular areas, over a depth range | `grid_file`; with `depth_reference = "free_surface"`: a CROCO grid and `vertical_file` (its ζ records) |
| `"points"` | the positions and release times listed in `[points]` | — |
| `"csv"` | the positions and release times of a text file (columns lon_deg, lat_deg, depth_m, release_time_s) | — |

**Release times** (`[gaussian]` and `[uniform]`):
- **`release = "instant"`:** `particles_per_center` particles per centre at
  each time of `release_times_s`.
- **`release = "uniform"`:** `release_times_s` gives the boundaries of
  consecutive windows, so at least two strictly increasing values.
  - Each particle's release time is drawn uniformly in its window, on a
    clock of step `release_step_s`. Use the advection time step.
  - Each window must be a multiple of `release_step_s`.
  - `particles_per_center` particles per centre and per window.
  - The particle file is sorted by release time, which keeps the advection
    efficient.

**Other constraints:**
- `center_lon_deg` and `center_lat_deg` must have the same, non-zero
  length.
- `[uniform] radius_km` has one value, or one per centre.
- `[uniform] depth_max_m` must be larger than `depth_min_m`.
- `[points]` lists must all have the same length.
- `label` may contain only letters, digits, `_`, `.` and `-`.
- **Depths** are positive downward from z = 0 and must be ≥ 0. One
  exception: with CROCO and `depth_reference = "free_surface"`, a particle
  above z = 0 (in the water, under a raised free surface) has a negative
  depth.

<!-- BEGIN GENERATED: seed -->

**`[seeding]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `method` | string | `"gaussian"` |  | `"gaussian"`, `"uniform"`, `"points"`, `"csv"` | seeding method (its parameters are in the section of the same name) |
| `label` | string | `"release"` |  |  | label of this particle set |
| `output_file` | string | `"particles_{label}.nc"` |  |  | particle file to write; {label} is replaced by the label |
| `time_origin` | string | `"2000-01-01 00:00:00"` |  |  | release times are in seconds since this date (must match the velocity files) |
| `grid_file` | string | `""` |  |  | mesh_mask of the model grid (required by gaussian: resampling on land) |
| `grid_type` | string | `"regular_lonlat"` |  | `"regular_lonlat"`, `"curvilinear"`, `"croco"` | type of model grid |
| `vertical_file` | string | `""` |  |  | croco only: file with the s-coordinate parameters (e.g. an output file); uniform with depth_reference = "free_surface": also its zeta records |
| `rng_seed` | integer | `1` |  | ≥ 0 | seed of the random number generator (Xoshiro) |
| `overwrite` | boolean | `false` |  |  | overwrite an existing file |

**`[gaussian]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `center_lon_deg` | list of reals | `[0.0]` | deg |  | longitudes of the cloud centres |
| `center_lat_deg` | list of reals | `[45.0]` | deg | -90 to 90 | latitudes of the cloud centres |
| `sigma_deg` | real | `0.1` | deg | 0 to 30 | standard deviation of each tangent-plane component (degrees of arc) |
| `particles_per_center` | integer | `100` |  | 1 to 1.0e9 | particles per centre and per release time (instant) or window (uniform) |
| `depth_m` | real | `10.0` | m | 0 to 100000 | depth of the particles (positive downward) |
| `release_times_s` | list of reals | `[0.0]` | s |  | release times (instant), or boundaries of consecutive release windows (uniform), in seconds since time_origin |
| `release` | string | `"instant"` |  | `"instant"`, `"uniform"` | instant: all particles at each release time; uniform: release times drawn uniformly in each window, on the release_step_s clock |
| `release_step_s` | real | `3600.0` | s | 1.0e-6 to 1.0e10 | uniform: resolution of the release times (the advection time step) |

**`[uniform]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `center_lon_deg` | list of reals | `[0.0]` | deg |  | longitudes of the centres of the circular areas |
| `center_lat_deg` | list of reals | `[45.0]` | deg | -90 to 90 | latitudes of the centres |
| `radius_km` | list of reals | `[10.0]` | km | 1.0e-6 to 20000 | radius of the circular areas (one value, or one per centre) |
| `depth_min_m` | real | `0.0` | m | 0 to 100000 | top of the depth range (positive downward) |
| `depth_max_m` | real | `10000.0` | m | 0 to 100000 | bottom of the depth range (beyond the bottom: the whole water column) |
| `depth_reference` | string | `"mean_sea_level"` |  | `"mean_sea_level"`, `"free_surface"` | depths below z = 0, or (croco) below the free surface at the release time (zeta from [seeding] vertical_file) |
| `zeta_var` | string | `"zeta"` |  |  | free_surface: name of the free-surface variable |
| `time_var` | string | `"time"` |  |  | free_surface: name of the time variable |
| `particles_per_center` | integer | `100` |  | 1 to 1.0e9 | particles per centre and per release time (instant) or window (uniform) |
| `release_times_s` | list of reals | `[0.0]` | s |  | release times (instant), or boundaries of consecutive release windows (uniform), in seconds since time_origin |
| `release` | string | `"instant"` |  | `"instant"`, `"uniform"` | instant: all particles at each release time; uniform: release times drawn uniformly in each window, on the release_step_s clock |
| `release_step_s` | real | `3600.0` | s | 1.0e-6 to 1.0e10 | uniform: resolution of the release times (the advection time step) |

**`[points]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `lon_deg` | list of reals | `[]` | deg |  | longitudes |
| `lat_deg` | list of reals | `[]` | deg | -90 to 90 | latitudes |
| `depth_m` | list of reals | `[]` | m | 0 to 100000 | depths (positive downward) |
| `release_time_s` | list of reals | `[]` | s |  | release times, in seconds since time_origin |

**`[csv]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `file` | string | `"particles.csv"` |  |  | text file with columns lon_deg, lat_deg, depth_m, release_time_s |

<!-- END GENERATED: seed -->

## Advection file (`enoch advect`)

Advects all labels for all members (or one member with `--member`, one part
with `--part K/N`, or one task's share with `--distribute --parts N`). See
[running.md](running.md).

**Structure:**

| Section | Content |
|---|---|
| `[input]` | model grid and velocity files, how they are read and held in memory |
| `[ensemble]` | member numbers, zero-padding in file names |
| `[particles]` | labels, particle file pattern |
| `[advection]` | time stepping, run period, direction, 2-D/3-D, interpolation, tracking duration |
| `[boundaries]` | behaviour at the surface, coast, bottom and open boundaries |
| `[diffusion]` | random walk (Kh, Kv) |
| `[tracers]` | model variables sampled along the trajectories (optional: leave out the section for none) |
| `[compute]` | CPU threads or GPU device |
| `[output]` | trajectory files |

**Example** (CROCO ensemble, yearly files, progressive release):

```toml
[input]
grid_file = "grid/croco_grid_swio2.nc"
grid_type = "croco"
u_files = "data/run_swio2_stoens30_{timetag}_ini/{member}swiose_avg.nc"
v_files = "data/run_swio2_stoens30_{timetag}_ini/{member}swiose_avg.nc"
w_files = "data/run_swio2_stoens30_{timetag}_ini/{member}swiose_avg.nc"
time_tags = ["2017", "2018", "2019"]
u_var = "u"
v_var = "v"
w_var = "omega"
zeta_var = "zeta"
time_var = "time"

[ensemble]
members = [1, 2, 3]
member_digits = 3

[particles]
labels = ["tromelin"]
files = "work/particles_{label}.nc"

[advection]
interpolation = "cgrid_flux"
timestep_s = 1800.0
start_time_s = 172950.0
duration_s = 94435200.0
tracking_duration_s = 15552000.0

[output]
directory = "work/fullrun"
output_interval_s = 86400.0
precision = "float32"
overwrite = true
```

**`[input]`:**
- **File patterns:** `u_files`, `v_files` and `w_files` may contain
  `{member}`, `{timetag}` and `*`.
  - `time_tags` is required if, and only if, a pattern contains `{timetag}`.
    Its tags must be non-empty and distinct; the files of each tag are
    joined in the order of the tags.
  - The u, v and w files of a member must have the same time records and
    time origin.
- **CROCO** (`grid_type = "croco"`): `w_var` is ω, the velocity through the
  s-surfaces. `w_files` also hold the free surface `zeta_var`.
  `vertical_file` defaults to the first w file of the first member.
- **Memory:**
  - `load = "progressive"` keeps a few records in memory;
    `"all"` reads every record at start.
  - `storage = "float32"` halves the memory of the records.
  - `prefetch` reads the next records in the background. It only works when
    Julia has an interactive thread (`julia -t N,1`).

**`[advection]`:**
- **Run period:** `duration_s` must be a multiple of `timestep_s`.
  `start_time_s` is in seconds since the time origin of the velocity files.
- **Tracking duration:** `tracking_duration_s > 0` stops each particle that
  long after its own release (status "completed"). It must be a multiple of
  `output_interval_s`.
  - With `0`, every particle is followed until the end of the run.
  - With progressive releases, set it: each part of the particles then runs
    only over its own release period plus the tracking duration.
- **Interpolation:** `"cgrid_flux"` works on CROCO and NEMO curvilinear
  grids (NEMO: the mesh_mask must hold `e3t_0`, `e3u_0`, `e3v_0`). It conserves
  volume, but trajectories are less smooth (see
  [numerics.md](numerics.md)).
- **2-D mode:** `mode = "2d"` doesn't allow vertical diffusion
  (`kv_m2_s` must be 0, `kv_source = "constant"`).

**`[diffusion]`:** `kv_source = "model"` reads Kv from `kv_var` (default
`voavt`) in the w_files.
- **Restrictions:** NEMO curvilinear grids and forward runs only.
  `kv_m2_s` must then be 0.
- **Other parameters:** `kh_m2_s` stays a constant; `kv_mixing_ratio` sets
  which layers are mixed instantly.
- **Scheme:** see [numerics.md](numerics.md), "Kv from the model".

**`[boundaries]`:** `surface = "auto"` reflects when there is vertical
diffusion (`kv_m2_s > 0` or `kv_source = "model"`) and clamps otherwise.

**`[tracers]`:** `names` and `files` must have the same length (one file
pattern per tracer, same rules as `u_files`). Tracer files must have the
same time origin as the velocity files.
- **Grid location:** `locations` gives `"t"` (default) or `"w"` per
  tracer. A W-point field (e.g. `voavt`, on `depthw`) is interpolated
  vertically between the W levels (top faces of the cells); a NEMO variable
  whose vertical dimension (`deptht`, `depthw`) contradicts its location is
  refused. Not available on CROCO grids.
- **Vertical position:** tracers are sampled at the particle depth (with
  `cgrid_flux` on NEMO grids, not at its vertical state κ).

**`[output]`:**
- `output_interval_s` must be a multiple of `timestep_s`. It must also
  divide `duration_s`, unless `tracking_duration_s` is set.
- `precision = "float32"` halves the size of the positions in the files and
  in memory.
- `prefix` may contain only letters, digits, `_`, `.` and `-`; the same
  holds for each label.

<!-- BEGIN GENERATED: advect -->

**`[input]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `grid_file` | string | **required** |  |  | mesh_mask file of the model grid |
| `grid_type` | string | `"regular_lonlat"` |  | `"regular_lonlat"`, `"curvilinear"`, `"croco"` | type of model grid |
| `earth_radius_m` | real | `6.371229e6` | m | 1 to 1.0e8 | radius of the sphere (default: NEMO value) |
| `u_files` | string | **required** |  |  | u files: path pattern with optional {member}, {timetag} and '\*' in the file name |
| `v_files` | string | **required** |  |  | v files (same rules) |
| `w_files` | string | **required** |  |  | w files (same rules); croco: files holding omega and zeta |
| `time_tags` | list of strings | `[]` |  |  | tags replacing {timetag} in the file patterns, in time order (e.g. ["2017", "2018"]): one file sequence per tag, joined in this order |
| `u_var` | string | `"uo"` |  |  | name of the eastward velocity variable |
| `v_var` | string | `"vo"` |  |  | name of the northward velocity variable |
| `w_var` | string | `"wo"` |  |  | name of the upward velocity variable (croco: omega, velocity through s-surfaces) |
| `time_var` | string | `"time_counter"` |  |  | name of the time variable |
| `zeta_var` | string | `"zeta"` |  |  | croco only: free-surface variable (in the w_files) |
| `vertical_file` | string | `""` |  |  | croco only: file with the s-coordinate parameters (default: first w file of the first member) |
| `load` | string | `"progressive"` |  | `"all"`, `"progressive"` | read velocity and tracer records progressively in time, or all at start |
| `storage` | string | `"float64"` |  | `"float64"`, `"float32"` | floating-point type of the records held in memory (float32: half the memory; exact for float32 files, computations stay float64) |
| `prefetch` | boolean | `true` |  |  | read the next records in the background during the advection (only when Julia has an interactive thread: julia -t N,1) |

**`[ensemble]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `members` | list of integers | `[1]` |  | 0 to 1.0e9 | ensemble member numbers |
| `member_digits` | integer | `0` |  | 0 to 9 | zero-padding of {member} in file names (0 = none) |

**`[particles]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `labels` | list of strings | `["release"]` |  |  | labels of the particle sets, run sequentially |
| `files` | string | `"particles_{label}.nc"` |  |  | particle file pattern; {label} is replaced by each label |

**`[advection]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `timestepper` | string | `"rk4"` |  | `"euler"`, `"rk2"`, `"rk4"` | time integration scheme |
| `timestep_s` | real | `3600.0` | s | 1.0e-6 to 1.0e10 | time step (positive; the sign follows the direction) |
| `duration_s` | real | `864000.0` | s | 0 to 1.0e12 | duration of the run (multiple of timestep_s) |
| `start_time_s` | real | `0.0` | s |  | start time, in seconds since the time origin of the fields |
| `direction` | string | `"forward"` |  | `"forward"`, `"backward"` | advection forward or backward in time |
| `mode` | string | `"3d"` |  | `"3d"`, `"2d"` | 3d: use w; 2d: horizontal advection at constant depth |
| `interpolation` | string | `"linear"` |  | `"linear"`, `"cgrid_flux"` | spatial interpolation of the velocity: linear (each component from its own C-grid points), or cgrid_flux (flux-preserving C-grid scheme; CROCO and NEMO curvilinear grids) |
| `tracking_duration_s` | real | `0.0` | s | 0 to 1.0e12 | tracking duration of every particle from its release (multiple of output_interval_s; the particle is then 'completed'); 0 = until the end of the run |

**`[boundaries]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `surface` | string | `"auto"` |  | `"auto"`, `"clamp"`, `"reflect"` | particles crossing the surface: clamp to depth 0, reflect, or auto (reflect if kv &gt; 0, else clamp) |
| `coast` | string | `"reflect"` |  | `"reflect"`, `"lost"` | particles whose step enters a land column: reflected on the coast (specular, in grid index space) or lost |
| `bottom` | string | `"lost"` |  | `"lost"`, `"reflect"` | particles reaching the bottom of the water column: lost or reflected |
| `open_boundary` | string | `"lost"` |  | `"lost"` | particles leaving the domain or entering its outermost row |

**`[diffusion]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `kh_m2_s` | real | `0.0` | m2 s-1 | 0 to 1.0e8 | horizontal diffusivity Kh (0 = no horizontal diffusion) |
| `kv_m2_s` | real | `0.0` | m2 s-1 | 0 to 10000 | vertical diffusivity Kv (0 = no vertical diffusion; 3d mode only) |
| `kv_source` | string | `"constant"` |  | `"constant"`, `"model"` | origin of Kv: constant (kv_m2_s), or model (variable kv_var of the w_files, NEMO curvilinear grids, forward runs; kv_m2_s must then be 0) |
| `kv_var` | string | `"voavt"` |  |  | kv_source = model: vertical diffusivity variable at W points in the w_files |
| `kv_mixing_ratio` | real | `1.0` |  | 0.001 to 1000000 | kv_source = model: c in the mixed-block criterion L²/K̄ ≤ c·timestep_s (blocks of cells mixing faster are mixed instantly: uniform redistribution) |
| `seed` | integer | `1` |  | ≥ 0 | seed of the random walk (counter-based, reproducible) |
| `same_noise_for_all_members` | boolean | `false` |  |  | use the same random increments in every member (else independent) |

**`[tracers]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `names` | list of strings | `[]` |  |  | tracer variables sampled at the particle positions at output times |
| `files` | list of strings | `[]` |  |  | file pattern of each tracer (same rules as u_files) |
| `locations` | list of strings | `[]` |  |  | grid location of each tracer: "t" (T points) or "w" (W points, e.g. vertical diffusivity; z-level grids); empty = all "t" |
| `interpolation` | string | `"masked_linear"` |  | `"masked_linear"` | interpolation of tracers (ocean points only) |

**`[compute]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `device` | string | `"cpu"` |  | `"cpu"`, `"serial"`, `"cuda"`, `"amdgpu"`, `"ka_cpu"` | where particles are advected: cpu (threads), cuda or amdgpu (GPU, see docs/src/gpu.md); for tests: serial (GPU code path on one CPU thread), ka_cpu (GPU kernels on the CPU backend of KernelAbstractions) |

**`[output]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `directory` | string | `"output"` |  |  | output directory |
| `prefix` | string | `"traj"` |  |  | prefix of trajectory file names |
| `output_interval_s` | real | `86400.0` | s | 1.0e-6 to 1.0e12 | interval between outputs (multiple of timestep_s, divides duration_s) |
| `precision` | string | `"float64"` |  | `"float64"`, `"float32"` | floating-point type of the positions in the output |
| `deflate_level` | integer | `0` |  | 0 to 9 | NetCDF compression level (0 = none) |
| `overwrite` | boolean | `false` |  |  | overwrite existing output files |
| `progress_interval_s` | real | `60.0` | s | 0 to 1.0e9 | wall-clock interval between progress lines during a run (0 = none) |

<!-- END GENERATED: advect -->

## Connectivity file (`enoch connectivity`)

Counts, for each (label, member), the particles of each release bin that
first reach each destination within each delay bin. See
[connectivity.md](connectivity.md).

**Structure:**

| Section | Content |
|---|---|
| `[input]` | trajectory file pattern, model grid |
| `[ensemble]` | member numbers, zero-padding (as in `advect.toml`) |
| `[particles]` | labels |
| `[connectivity]` | destinations, detection, release and delay bins, occupancy |
| `[output]` | count files |

**Example:**

```toml
[input]
trajectory_files = "work/fullrun/traj_{label}_m{member}_p*of64.nc"
grid_file = "grid/croco_grid_swio2.nc"
grid_type = "croco"
vertical_file = "data/run_swio2_stoens30_2018_ini/001swiose_avg.nc"

[ensemble]
members = [1, 2, 3]
member_digits = 3

[particles]
labels = ["tromelin"]

[connectivity]
cell_block = [1, 3, 5]
release_bin_s = 432000.0     # 5 days
delay_bin_s = 86400.0        # 1 day
max_delay_s = 15552000.0     # 180 days
occupancy = true

[output]
directory = "work/connectivity"
overwrite = true
```

**Constraints:**
- **Release bins:**
  - `release_bin_s` must be a multiple of the advection time step.
  - The bins start at `[advection] start_time_s` of the run and cover its
    duration.
- **Delay bins:**
  - `max_delay_s` must be a multiple of `delay_bin_s`.
  - `max_delay_s` must be at most the tracking duration of the
    trajectories (the run duration without tracking duration).
- **Occupancy:** `occupancy = true` needs `delay_bin_s` to be a multiple of
  the output interval of the trajectories.
- **Block sizes:** `cell_block` must be non-empty, with distinct values.
- **Memory of the counts:** they are dense arrays held in memory for the
  whole run.
  - **Formula:** destinations × release bins × delay bins × 4 bytes, summed
    over the block sizes (a block size n adds about 1/n² of the model-cell
    count), and doubled with `occupancy`.
  - **Example:** on SWIO (432 × 502 cells, blocks [1, 3, 5]) over 1093 days:
    - 1-day release bins and 1-day delays up to 180 days: 393 GB per member;
    - 5-day release bins: 79 GB per member;
    - 5-day release bins and 5-day delays: 16 GB per member.
  - **Choosing bins:** release bins (and first-arrival delay bins) can be
    summed afterwards but never split. Choose the finest resolution you
    need, not finer.

<!-- BEGIN GENERATED: connectivity -->

**`[input]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `trajectory_files` | string | **required** |  |  | trajectory file pattern: {label}, {member} replaced, '\*' allowed in the file name (e.g. "output/traj_{label}_m{member}_p\*.nc", or "output/traj_{label}_m{member}.nc" without parts) |
| `grid_file` | string | **required** |  |  | model grid file used by the advection |
| `grid_type` | string | `"regular_lonlat"` |  | `"regular_lonlat"`, `"curvilinear"`, `"croco"` | type of model grid |
| `vertical_file` | string | `""` |  |  | croco only: file with the s-coordinate parameters (needed to read the grid) |

**`[ensemble]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `members` | list of integers | `[1]` |  | 0 to 1.0e9 | ensemble member numbers |
| `member_digits` | integer | `0` |  | 0 to 9 | zero-padding of {member} in file names (0 = none) |

**`[particles]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `labels` | list of strings | `["release"]` |  |  | labels of the particle sets |

**`[connectivity]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `destination` | string | `"cells"` |  | `"cells"`, `"none"` | cell destinations: disjoint blocks of model cells (first_arrival_b&lt;n&gt;), or none (only the destinations of [destinations]) |
| `cell_block` | list of integers | `[1]` |  | 1 to 10000 | block sizes n, counted in one pass: destination = block of n × n model T cells (ocean cells only); e.g. [1, 3, 10]; output variables \*_b&lt;n&gt; (also the cells of the maps of [destinations]) |
| `detection` | string | `"segments"` |  | `"segments"`, `"points"` | segments: cells crossed between two observations (straight in grid index space, uniform in time); points: cells of the observed positions only |
| `release_bin_s` | real | `432000.0` | s | 1.0e-6 to 1.0e12 | width of the release bins (multiple of the advection time step) |
| `delay_bin_s` | real | `432000.0` | s | 1.0e-6 to 1.0e12 | width of the delay bins |
| `max_delay_s` | real | `1.5552e7` | s | 1.0e-6 to 1.0e12 | maximum delay (multiple of delay_bin_s, at most the tracking duration) |
| `occupancy` | boolean | `false` |  |  | also count the particles in each destination at ages k × delay_bin_s (delay_bin_s multiple of the output interval) |
| `max_segment_cells` | integer | `50` |  | 1 to 1000000 | segments crossing more cells are not followed (implausible jump: corrupted input), and counted |
| `max_memory_gb` | real | `16.0` | GB | 1.0e-6 to 1000000 | memory for the counts by destination cell (cells, occupancy, maps): the release bins are processed in groups that fit, each written when complete (error if one release bin does not fit) |
| `block_memory_mb` | integer | `512` | MB | 1 to 1000000 | memory of the particles read at once (positions and variables of all observations up to max_delay_s, as stored) |

**`[output]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `directory` | string | `"connectivity"` |  |  | output directory |
| `prefix` | string | `"conn"` |  |  | prefix of the output file names |
| `deflate_level` | integer | `1` |  | 0 to 9 | NetCDF compression level (counts are mostly zeros) |
| `overwrite` | boolean | `false` |  |  | overwrite existing output files |

**`[destinations]`** (optional; keys chosen by the user)

Destinations defined by a condition, one per name: name = "condition", or name = { condition = "...", map = "none"\|"arrival"\|"first", reset = "none"\|"year"\|"month", year_start = "MM-DD", count = "first"\|"entries", occupancy = false, table = true }.  
Condition: comparisons (&lt; &lt;= &gt; &gt;=) of lon, lat, depth, age_days, year, month, doy or a tracer of the trajectory files with a number; 'variable in [a, b]'; 'month in {12, 1, 2}'; 'in &lt;area&gt;'; combined with and, or, not, parentheses.  
Example: depth600 = "depth &gt; 600"; deep_winter = { condition = "depth &gt; 600 and month in {12, 1, 2, 3, 4}", reset = "year", year_start = "08-01" }.  

**`[areas]`** (optional; keys chosen by the user)

Areas for 'in &lt;area&gt;': name = "polygon file" (one 'lon lat' per line) or name = [[lon, lat], ...]; an area is the set of ocean cells whose T point is inside the polygon.  

<!-- END GENERATED: connectivity -->

## Entropy file (`enoch entropy`)

Entropy and relative entropy of the occupancy distributions of all members,
by release window and age, and the split of the information into a forced
and a chaotic part. See [entropy.md](entropy.md).

**Structure:**

| Section | Content |
|---|---|
| `[input]` | connectivity file pattern, count variable (`occupancy_b<n>`) |
| `[ensemble]` | member numbers, zero-padding (as in `connectivity.toml`) |
| `[particles]` | labels |
| `[entropy]` | release windows, climatology period, ages, lost particles, units, estimator, null level |
| `[output]` | output file |

**Example:**

```toml
[input]
connectivity_files = "work/connectivity/conn_{label}_m{member}.nc"
variable = "occupancy_b5"

[ensemble]
members = [1, 2, 3]
member_digits = 3

[particles]
labels = ["tromelin"]

[entropy]
window_s = 2592000.0          # 30-day release windows
window_step_s = 2592000.0     # adjacent windows
climatology = ["2017-07-01", "2019-07-01"]
null_draws = 20

[output]
file = "work/entropy/entropy_{label}_b5.nc"
overwrite = true
```

**Constraints:**
- **Input:** one connectivity file per member, computed with
  `occupancy = true` for the block size of `variable`. All members must
  have the same release bins, delays, ocean destinations and released
  particles (checked).
- **Windows:** `window_s` and `window_step_s` must be multiples of the
  release bin of the files.
- **Climatology:** the windows entirely inside the period; empty: all
  windows.
- **Ages:** `delays_s` must be ends of delay bins of the files.
- **Memory:** the counts of all members at one delay are held in memory:
  ocean destinations × release bins × members × 4 bytes (SWIO, 5 × 5
  blocks, 30 members: 0.16 GB; model cells: about 4 GB).

<!-- BEGIN GENERATED: entropy -->

**`[input]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `connectivity_files` | string | **required** |  |  | connectivity file pattern, {label} and {member} replaced (e.g. "connectivity/conn_{label}_m{member}.nc") |
| `variable` | string | `"occupancy_b1"` |  |  | count variable occupancy_b&lt;n&gt;(x, y, release, delay) of the files (block size n of the destinations) |

**`[ensemble]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `members` | list of integers | `[1]` |  | 0 to 1.0e9 | ensemble member numbers |
| `member_digits` | integer | `0` |  | 0 to 9 | zero-padding of {member} in file names (0 = none) |

**`[particles]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `labels` | list of strings | `["release"]` |  |  | labels of the particle sets |

**`[entropy]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `window_s` | real | `2.592e6` | s | 1.0e-6 to 1.0e12 | width of the release windows of the synoptic and member distributions (multiple of the release bin of the files) |
| `window_step_s` | real | `2.592e6` | s | 1.0e-6 to 1.0e12 | step between the starts of consecutive windows (multiple of the release bin; = window_s for adjacent windows) |
| `climatology` | list of strings | `[]` |  |  | release period ["YYYY-MM-DD", "YYYY-MM-DD"] of the climatological distribution and of the averages: the windows entirely inside it (empty: all windows) |
| `delays_s` | list of reals | `[]` | s | 0 to 1.0e12 | ages of the particles (ends of delay bins of the files); empty: all |
| `lost` | string | `"state"` |  | `"state"`, `"exclude"` | state: the particles lost before the age form one more state of the distribution; exclude: distribution of the particles still in the domain |
| `units` | string | `"nat"` |  | `"nat"`, `"bit"` | units of entropy and relative entropy (natural or base-2 logarithm) |
| `bias_correction` | string | `"none"` |  | `"none"`, `"miller_madow"` | entropy estimator: plug-in, or with the Miller–Madow correction (K − 1)/(2N) (relative entropies are always plug-in) |
| `null_draws` | integer | `20` |  | 0 to 1000000 | multinomial samples for the null level of the chaotic information (members drawn from the synoptic distribution); 0: none |
| `rng_seed` | integer | `1` |  | ≥ 0 | random seed of the null samples (results independent of the threads) |
| `max_memory_gb` | real | `16.0` | GB | 1.0e-6 to 1000000 | maximum memory for the counts of all members at one delay |

**`[output]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `file` | string | `"entropy/entropy_{label}.nc"` |  |  | output file ({label} replaced) |
| `overwrite` | boolean | `false` |  |  | overwrite an existing output file |

<!-- END GENERATED: entropy -->

## Analytic vortex files (`enoch vortex`, `enoch vortex-check`)

Test case only: an axisymmetric vortex on the sphere with known exact
trajectories (equations in [test_cases.md](test_cases.md)).
- **`enoch vortex`:** writes its grid, velocity and tracer as NEMO-like
  files, for testing the whole chain.
- **`enoch vortex-check`:** measures interpolation and advection errors
  directly. Its `[advection]` and `[boundaries]` sections are a subset of
  those of `advect.toml`.
- **Grid constraint, in both:** `lon_max_deg > lon_min_deg` and
  `lat_max_deg > lat_min_deg`.
- **Rotated grid:** with `[grid] type = "rotated"`, the grid bounds are in
  rotated coordinates.

### `vortex`

<!-- BEGIN GENERATED: vortex -->

**`[vortex]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `profile` | string | `"gaussian"` |  | `"gaussian"`, `"solid_body"` | angular velocity profile ω(α) |
| `rotation` | string | `"counterclockwise"` |  | `"counterclockwise"`, `"clockwise"` | sense of rotation seen from above the sea surface |
| `center_lon_deg` | real | `0.0` | deg |  | longitude of the vortex centre |
| `center_lat_deg` | real | `45.0` | deg | -90 to 90 | latitude of the vortex centre |
| `period_s` | real | `864000.0` | s | 1 to 1.0e12 | solid_body only: rotation period, identical for all particles |
| `max_speed_m_s` | real | `1.0` | m s-1 | 1.0e-12 to 1000 | gaussian only: maximum speed Vmax |
| `radius_max_deg` | real | `2.0` | deg | 1.0e-6 to 89 | gaussian only: angular distance αm of maximum speed |

**`[grid]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `type` | string | `"regular"` |  | `"regular"`, `"rotated"` | regular lon-lat grid, or grid regular in rotated coordinates (curvilinear) |
| `rotation_center_lon_deg` | real | `0.0` | deg |  | rotated only: geographic longitude of the rotated origin (0, 0) |
| `rotation_center_lat_deg` | real | `0.0` | deg | -90 to 90 | rotated only: geographic latitude of the rotated origin (0, 0) |
| `rotation_tilt_deg` | real | `0.0` | deg |  | rotated only: tilt of the grid lines about the rotated origin |
| `lon_min_deg` | real | `-10.0` | deg |  | longitude of the westernmost T points (rotated coordinates if rotated) |
| `lon_max_deg` | real | `10.0` | deg |  | longitude of the easternmost T points |
| `lat_min_deg` | real | `35.0` | deg | -90 to 90 | latitude of the southernmost T points |
| `lat_max_deg` | real | `55.0` | deg | -90 to 90 | latitude of the northernmost T points |
| `dlon_deg` | real | `0.1` | deg | 1.0e-6 to 90 | longitude spacing |
| `dlat_deg` | real | `0.1` | deg | 1.0e-6 to 90 | latitude spacing |
| `nz` | integer | `3` |  | 1 to 10000 | number of vertical levels |
| `depth_max_m` | real | `300.0` | m | 1.0e-6 to 100000 | depth of the bottom (uniform layers) |
| `land_border` | boolean | `true` |  |  | outermost row of T cells is land (closed domain) |
| `earth_radius_m` | real | `6.371229e6` | m | 1 to 1.0e8 | radius of the sphere (default: NEMO value) |

**`[time]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `nt` | integer | `11` |  | 1 to 1.0e8 | number of time records (the field is steady) |
| `dt_s` | real | `259200.0` | s | 1.0e-6 to 1.0e12 | interval between time records |
| `time_origin` | string | `"2000-01-01 00:00:00"` |  |  | origin of the time axis, written as 'seconds since &lt;time_origin&gt;' |

**`[output]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `directory` | string | `"vortex_output"` |  |  | output directory (relative paths: from the current working directory) |
| `prefix` | string | `"vortex"` |  |  | prefix of output file names |
| `records_per_file` | integer | `0` |  | 0 to 1.0e8 | time records per field file; 0 = all records in one file |
| `overwrite` | boolean | `false` |  |  | overwrite existing output files |

<!-- END GENERATED: vortex -->

### `vortex_check`

<!-- BEGIN GENERATED: vortex_check -->

**`[vortex]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `profile` | string | `"gaussian"` |  | `"gaussian"`, `"solid_body"` | angular velocity profile ω(α) |
| `rotation` | string | `"counterclockwise"` |  | `"counterclockwise"`, `"clockwise"` | sense of rotation seen from above the sea surface |
| `center_lon_deg` | real | `0.0` | deg |  | longitude of the vortex centre |
| `center_lat_deg` | real | `45.0` | deg | -90 to 90 | latitude of the vortex centre |
| `period_s` | real | `864000.0` | s | 1 to 1.0e12 | solid_body only: rotation period, identical for all particles |
| `max_speed_m_s` | real | `1.0` | m s-1 | 1.0e-12 to 1000 | gaussian only: maximum speed Vmax |
| `radius_max_deg` | real | `2.0` | deg | 1.0e-6 to 89 | gaussian only: angular distance αm of maximum speed |

**`[grid]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `type` | string | `"regular"` |  | `"regular"`, `"rotated"` | regular lon-lat grid, or grid regular in rotated coordinates (curvilinear) |
| `rotation_center_lon_deg` | real | `0.0` | deg |  | rotated only: geographic longitude of the rotated origin (0, 0) |
| `rotation_center_lat_deg` | real | `0.0` | deg | -90 to 90 | rotated only: geographic latitude of the rotated origin (0, 0) |
| `rotation_tilt_deg` | real | `0.0` | deg |  | rotated only: tilt of the grid lines about the rotated origin |
| `lon_min_deg` | real | `-10.0` | deg |  | longitude of the westernmost T points (rotated coordinates if rotated) |
| `lon_max_deg` | real | `10.0` | deg |  | longitude of the easternmost T points |
| `lat_min_deg` | real | `35.0` | deg | -90 to 90 | latitude of the southernmost T points |
| `lat_max_deg` | real | `55.0` | deg | -90 to 90 | latitude of the northernmost T points |
| `dlon_deg` | real | `0.1` | deg | 1.0e-6 to 90 | longitude spacing |
| `dlat_deg` | real | `0.1` | deg | 1.0e-6 to 90 | latitude spacing |
| `nz` | integer | `3` |  | 1 to 10000 | number of vertical levels |
| `depth_max_m` | real | `300.0` | m | 1.0e-6 to 100000 | depth of the bottom (uniform layers) |
| `land_border` | boolean | `true` |  |  | outermost row of T cells is land (closed domain) |
| `earth_radius_m` | real | `6.371229e6` | m | 1 to 1.0e8 | radius of the sphere (default: NEMO value) |

**`[time]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `nt` | integer | `1` |  | 1 to 1.0e8 | number of time records (the field is steady) |
| `dt_s` | real | `259200.0` | s | 1.0e-6 to 1.0e12 | interval between time records |
| `time_origin` | string | `"2000-01-01 00:00:00"` |  |  | origin of the time axis, written as 'seconds since &lt;time_origin&gt;' |

**`[advection]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `timestepper` | string | `"rk4"` |  | `"euler"`, `"rk2"`, `"rk4"` | time integration scheme |
| `timestep_s` | real | `3600.0` | s | 1.0e-6 to 1.0e10 | time step (positive; the sign follows the direction) |
| `start_time_s` | real | `0.0` | s |  | start time, in seconds since the time origin of the fields |
| `direction` | string | `"forward"` |  | `"forward"`, `"backward"` | advection forward or backward in time |
| `mode` | string | `"3d"` |  | `"3d"`, `"2d"` | 3d: use w; 2d: horizontal advection at constant depth |
| `interpolation` | string | `"linear"` |  | `"linear"`, `"cgrid_flux"` | spatial interpolation of the velocity: linear (each component from its own C-grid points), or cgrid_flux (flux-preserving C-grid scheme; CROCO and NEMO curvilinear grids) |

**`[boundaries]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `surface` | string | `"auto"` |  | `"auto"`, `"clamp"`, `"reflect"` | particles crossing the surface: clamp to depth 0, reflect, or auto (reflect if kv &gt; 0, else clamp) |
| `coast` | string | `"reflect"` |  | `"reflect"`, `"lost"` | particles whose step enters a land column: reflected on the coast (specular, in grid index space) or lost |
| `bottom` | string | `"lost"` |  | `"lost"`, `"reflect"` | particles reaching the bottom of the water column: lost or reflected |
| `open_boundary` | string | `"lost"` |  | `"lost"` | particles leaving the domain or entering its outermost row |

**`[check]`**

| Parameter | Type | Default | Units | Allowed values or bounds | Description |
|---|---|---|---|---|---|
| `velocity` | string | `"gridded"` |  | `"gridded"`, `"analytic"` | gridded: interpolated C-grid fields; analytic: exact velocity |
| `start_alpha_deg` | list of reals | `[0.5, 1.0, 2.0, 3.0, 4.0]` | deg | 0 to 89 | angular distances to the centre of the starting points (due north) |
| `start_depth_m` | real | `10.0` | m | 0 to 100000 | starting depth |
| `periods` | real | `1.0` |  | 1.0e-6 to 1000000 | duration of each run in rotation periods T(α₀) |

<!-- END GENERATED: vortex_check -->
