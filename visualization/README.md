# EnOCH visualization (Python)

Figures and animations from EnOCH trajectory files.

## Environment

```sh
python3 -m venv visualization/.venv          # Python ≥ 3.10
source visualization/.venv/bin/activate
pip install --only-binary=netCDF4 -r visualization/requirements.txt
```

`requirements.txt` gives minimum versions (any Python ≥ 3.10); the exact
versions tested (macOS, Python 3.12) are in `requirements-tested.txt`. On
clusters, use a recent Python module if the default `python3` is old (e.g.
`module load cray-python` on Adastra) before creating the environment.

Run the tools from the `visualization` directory, or add it to `PYTHONPATH`.

## Trajectory map

```sh
python -m enoch_viz.trajectories traj_A_m1.nc traj_A_m2.nc --grid mesh_mask.nc \
    --color source --max-particles 500 -o map.png
```

- One panel per file (e.g. ensemble members), shared extent and colour scale.
- `--color source`: release sites in fixed categorical order (a single colour
  beyond 8 sites); `--color <tracer>`: sampled tracer on a sequential blue ramp
  with colour bar; `--color none`: single ink.
- Dots: start positions; crosses: positions where particles were lost.
  Land (surface `tmask = 0`) from `--grid`.
- `--max-particles`: reproducible random subset (`--seed`).

## Animation

```sh
python -m enoch_viz.animate traj_A_m1.nc --grid mesh_mask.nc --tail 4 --fps 8 -o anim.gif
```

One frame per output time (dates of a regular clock, see below); `.mp4` needs
ffmpeg (not required for `.gif`).

## Particles of several members (animation)

```sh
python -m enoch_viz.particles work/output                       # all members and labels -> particles.gif
python -m enoch_viz.particles work/output --members 1 2 --labels sites \
    --region 53 60 -22 -14 --dot-size 4 --grid grid.nc -o spread.gif
python -m enoch_viz.particles work/output --frame 24 -o day3.png  # one frame
```

One frame per date of a regular clock: every particle present at that date
(released, and not lost or completed) is a dot, coloured by its member; the
model land is shaded light grey and the model coastline (edges between land and
ocean cells) drawn in black.

**Dates of the frames.** In the trajectory files, observation k of a particle
is k output intervals after its own release (`time(trajectory, obs)`).
- **Clock:** the animations use a regular clock with the output interval,
  from the first observation of all the files read.
- **Positions:** a particle whose observations fall on that clock is drawn at
  its exact position. A particle released between two clock dates (uniform
  release on the time-step clock) is drawn at a position interpolated
  linearly in time between its two observations around the date. This is for
  display only; the files keep the exact observations.
- **Older files:** files written before this layout (`time(obs)`) are read
  too.

| Option | Default | Meaning |
|---|---|---|
| `paths` | `.` | trajectory files, or directories holding them (`*.nc`; member and label read from the file attributes; `--part` files joined) |
| `--members` | all found (first 8 if more) | members to draw; at most 8 (one categorical colour each, fixed per member) |
| `--labels` | all found | labels of the particle sets |
| `--region LON0 LON1 LAT0 LAT1` | extent of the particles + 5 % | map region [°] |
| `--dot-size` | 2.5 | dot diameter [points] |
| `--grid` | `input.grid_file` of the files, if found | NEMO `mesh_mask` or CROCO grid file (land, coastline) |
| `--every` | 1 | draw one output time in `every` |
| `--fps` | 8 | frames per second |
| `--frame` | -1 (last) | frame written when the output is `.png` |
| `--max-particles` | all | random subset per member and label (`--seed`) |
| `-o` | `particles.gif` | `.gif`, `.mp4` (needs ffmpeg) or `.png` |

Dates in the titles are the offsets from the time origin of the files (calendar
ignored, as in EnOCH). Longitudes are not wrapped across the date line.

## Connectivity maps (animation)

```sh
# Over release time, at a fixed delay: reached within 60 days, sources of 30 days
python -m enoch_viz.connectivity work/connectivity --delay 60 --window 30 -o release.gif
# Over delay, for a fixed source window (30 days centred on 1 Feb 2018), 3 x 3 blocks
python -m enoch_viz.connectivity work/connectivity --animate delay --release-time 2018-02-01 \
    --window 30 --block 3 -o delay.gif
# One map (no animation): source window of 30 days around 1 Jan 2018, within 60 days
python -m enoch_viz.connectivity work/connectivity --release-time 2018-01-01 --delay 60 \
    --window 30 --block 3 -o tromelin_20180101_60d.png
# One member, occupancy at age 30 days
python -m enoch_viz.connectivity work/connectivity --members 2 --quantity occupancy \
    --release-time 2018-01-01 --delay 30 -o occupancy.png
```

Maps of the count files of `enoch connectivity`, as a **fraction of the
particles released** by the source window, on a **logarithmic** colour scale.
For one member, with release bins b of weights w_b:

    C(d) = Σ_b w_b N(d, b) / Σ_b w_b R(b)

- **R(b):** particles released in bin b.
- **N(d, b):** depends on `--quantity`.
  - `first_arrival` (default): particles whose first arrival in destination
    d has a delay ≤ D, so C is the fraction reaching d within D.
  - `occupancy`: particles present in d at age D.
- **Two animations:**
  - `--animate release` (default): one frame per release bin, the source
    window centred on it, at a fixed delay D;
  - `--animate delay`: one frame per delay bin, for a fixed source window.
- **One map (snapshot):** give both `--release-time` and `--delay`, with a
  `.png` output. The source window is centred on the release bin closest to
  that time.
- **Source window** (`--window`): a moving window centred on the frame's
  source time, so the animation keeps the release bin as its time step.
  - The width must be a multiple of the release bin width Δ.
  - n = window/Δ bins. For odd n, the n centred bins. For even n, n + 1 bins
    with weight ½ for the two outer ones, i.e. exactly `window` days,
    centred.
- **Complete data only:** a release bin is used for delay D only if all its
  particles were followed for D:
  (release_end − advection time step) + D ≤ end of the run.
  - Release animation: frames whose window is not complete are skipped.
  - Delay animation: the window must be complete for the largest delay
    drawn.
- **Ensemble** (`--stat`, over the members drawn):
  - mean (default), median, min, max or std of the member fractions;
  - or `pooled`: Σ numerators / Σ denominators.
- **Zeros:** destinations never reached are left uncoloured.
- **Land and coastline:**
  - land (destinations without ocean cell) is shaded light grey, and the
    model coastline drawn in black;
  - they come from the model cells of the file (`ocean_cells_b1`; corners
    midway between the cell centres), or from `--grid`.

| Option | Default | Meaning |
|---|---|---|
| `paths` | `.` | connectivity files, or directories holding them (member and label from the attributes) |
| `--animate` | `release` | `release`: frames over release time at a fixed delay; `delay`: frames over delay for a fixed source |
| `--delay` | largest delay of the file | release animation, or snapshot with `--release-time`: delay D [days] (end of a delay bin) |
| `--release-time` | all release bins with complete data | delay animation, or snapshot with `--delay`: centre of the source window (`YYYY-MM-DD`) |
| `--window` | one release bin | source window [days], centred, multiple of the release bin width |
| `--period FIRST LAST` | all with complete data | release animation: first and last source times drawn; `--average`: release bins averaged (`YYYY-MM-DD`, source time = bin centre) |
| `--delays D0 D1` | all | delay animation: first and last delays drawn [days] |
| `--block` | smallest of the file | destination block size (spatial aggregation present in the file) |
| `--quantity` | `first_arrival` | `first_arrival` (reached within D) or `occupancy` (present at age D) |
| `--members` | all found | members used |
| `--stat` | `mean` | ensemble statistic: `mean`, `median`, `min`, `max`, `std`, `pooled` |
| `--label` | the label of the files (first alphabetically if several) | label of the particles |
| `--region LON0 LON1 LAT0 LAT1` | extent of the destinations reached + 5 % | map region [°] |
| `--grid` | model cells of the file | NEMO `mesh_mask` or CROCO grid file (land, coastline) |
| `--vmin`, `--vmax` | smallest positive and largest value over the frames | colour range (log scale) |
| `--fps`, `--frame`, `--dpi` | 6, -1 (last), 110 | animation speed, frame of a `.png`, resolution |
| `--variable` | none | map of a condition destination: `map_first_<name>_b<n>` or `map_arrival_<name>_b<n>` (instead of `--quantity`) |
| `--average` | off | one map (`.png`) over every release bin with complete data (within `--period`) |
| `-o` | `connectivity.gif` | `.gif`, `.mp4` (needs ffmpeg) or `.png` |

Measured on the SWIO Tromelin files (3 members, 219 release bins and 36
delay bins of 5 days, read from the external drive):
- 200-frame release animation at model-cell resolution: 77 s (11 MB GIF);
- 36-frame delay animation with 3 × 3 blocks: 10 s.

### Maps of destinations defined by a condition (`--variable`), averages over many years (`--average`)

```sh
# Where the particles first go below 600 m, average over all release bins with complete data
python -m enoch_viz.connectivity work/connectivity --variable map_first_deep600_b1 --average \
    -o deep600_all.png
# The same over the releases of the 1990s, fixed colour range and region (to compare periods)
python -m enoch_viz.connectivity work/connectivity --variable map_first_deep600_b1 --average \
    --period 1990-01-01 1999-12-31 --vmin 1e-6 --vmax 1e-2 --region 16.7 19.7 39.8 42.6 -o deep600_1990s.png
# Moving 1-year window over release time (animation)
python -m enoch_viz.connectivity work/connectivity --variable map_first_deep600_b1 --window 365 -o deep600.gif
# First passage below 600 m within 1 year (shorter than max_delay_s: from the per-particle table)
python -m enoch_viz.connectivity work/connectivity/conn_po_m*.nc --variable map_first_deep600_b1 --average \
    --delay 365 -o deep600_D365.png
# Cell maps (first arrival, every particle) averaged over all releases and members, within 90 days
python -m enoch_viz.connectivity work/connectivity_monthly/conn_monthly_po_m*.nc --average --delay 90 \
    -o monthly_D90.png
```

- **`--variable`** replaces `--quantity` (and fixes the block size, from the
  name) for the maps of `enoch connectivity` destinations defined by a
  condition. It also works on files written with `destination = "none"`.
  - `map_first_<name>_b<n>` (`map = "first"`): N(d, b) = particles of bin b
    whose **first event** (first fulfilment of the condition) is in d. The
    variable has no delay dimension: the events are those within the largest
    delay of the file (`max_delay_s`), so D is that delay by default (no delay
    animation). Σ_d C(d) is the fraction of the released particles that
    fulfilled the condition within D: the map says **where** it happens, it
    is not the probability of reaching d.
  - **Shorter delay** (`--delay` D < `max_delay_s`, the end of a delay bin):
    needs the per-particle table of the destination (`table = true`, no
    `reset`). N(d, b) is rebuilt from `<name>_time`, `<name>_lon`,
    `<name>_lat` and `particle_release_time`: events whose delay bin is ≤
    that of D (the bin rule of `event_<name>`), in the model cell of the
    event position (inverse bilinear map of the T points, as in the Julia
    code; ocean cells only). Forward runs only. Checked on the Po files:
    per release bin, Σ_d N = Σ_{a ≤ D} `event_<name>` exactly; at
    D = `max_delay_s`, the same map as `map_first_<name>_b1` except about
    4·10⁻⁵ of the events placed in a neighbouring cell (positions on a cell
    edge: Float32 positions, interpolated in lon/lat, while the Julia code
    uses the path in index space).
  - `map_arrival_<name>_b<n>` (`map = "arrival"`): first entry into d while
    the condition holds, cumulated over the delays like `first_arrival`.
- **`--average`** (`.png`): one map whose source window is every release bin
  with complete data at D and released particles (within `--period` if
  given), with equal weights: C = Σ_b N / Σ_b R per member, the average over
  the releases weighted by the particles released, then `--stat` over the
  members. It also applies to `first_arrival` / `occupancy`.
- Po, 10 members, `map_first_deep600_b1` over 2666 release bins: about 3 s.
  Po, 30 members, from the table (D = 365 d, 2812 bins, external drive):
  about 30–50 s.

## Connectivity at chosen locations (curves)

```sh
# locations.txt: one location per line, "name lon lat" (or "name, lon, lat"); '#' comments
#   Reunion Island  55.53 -21.12
#   Mauritius       57.55 -20.25
# Over source time: reached within 60 days, sources of 30 days, 3 x 3 blocks
python -m enoch_viz.connectivity_series work/connectivity --locations locations.txt \
    --delay 60 --window 30 --block 3 -o "within60_{name}.png"
# Over delay, for a source window of 30 days centred on 1 Jan 2018
python -m enoch_viz.connectivity_series work/connectivity --locations locations.txt \
    --mode delay --release-time 2018-01-01 --window 30 --block 3 -o "delay_{name}.png"
# Both: the source-time curve, joined at three source times by dashed curves
python -m enoch_viz.connectivity_series work/connectivity --locations locations.txt \
    --mode both --delay 60 --release-time 2017-10-01 2018-01-01 2018-04-01 \
    --window 30 --block 3 -o "both_{name}.png"
# With a small map of the location and its destination block
python -m enoch_viz.connectivity_series work/connectivity --locations locations.txt \
    --delay 60 --window 30 --block 3 --map -o "map_{name}.png"
```

One PNG per location (`{name}` in `-o` is replaced by the location name). The
quantity, source window, completeness rule and ensemble statistics are those of
the connectivity maps above (fraction of the released particles, log scale).

- **Destination of a location:** the nearest destination block (of
  `--block` × `--block` model cells) with ocean cells, by great-circle
  distance to the block centre, within `--max-distance` (default 1.5 × the
  local block width; otherwise an error).
  - First arrivals in different blocks cannot be added (a particle may reach
    both), so a location is one block. For an island wider than a block
    (e.g. Reunion with 1 × 1 cells), it is one coastal block, not the whole
    island; a larger `--block` covers more of it.
  - The figure gives the block centre and its distance (the command also
    prints them). `--map` adds a small map of the location (+) and the block
    (outline), with land light grey and the coastline black.  It is off by
    default, since many figures are made for the same locations.
- **Modes (abscissa):**
  - `release` (default): C as a function of the source time (window centre)
    at a fixed delay D;
  - `delay`: C as a function of the delay for one source window. Delays that
    not all particles of the window reached are not drawn (the curve stops);
  - `both`: the `release` curve (solid), joined at 1–6 source times T
    (circles on the ensemble curve, or on the members without it) by dashed
    curves: for dt from D down to 0, the
    connectivity of the source window centred on T − dt at delay D − dt,
    drawn at T − dt. dt runs over the multiples of the release bin width
    with D − dt the end of a delay bin (delay 0 is not stored, so the
    shortest delay is one delay bin). At dt = 0 it is the solid curve at T.
- **Members:** one thin curve per member (categorical colours in fixed
  order, up to 8; thin grey lines above, e.g. for 30 members), plus the
  ensemble statistic in black (`--stat`, default mean; `none` to omit it).
- **Zeros:** drawn at 10⁻³², far below the ordinate range, so the curve
  goes down to the abscissa axis. Zeros are not used for the default range
  (smallest and largest positive values drawn).

| Option | Default | Meaning |
|---|---|---|
| `paths` | `.` | connectivity files, or directories holding them |
| `--locations` | (one of the two required) | text file of the locations |
| `--variable NAME ...` | (one of the two required) | (delay, release) variables: `holds_<name>`, `event_<name>`, `lost` |
| `--mode` | `release` | `release`, `delay` or `both` |
| `--delay` | largest delay of the file | `release` / `both`: delay D [days] (end of a delay bin) |
| `--release-time` | all release bins with complete data (`delay`) | `delay`: one source time; `both`: 1 to 6 (required) |
| `--window` | one release bin | source window [days], centred, multiple of the release bin width |
| `--period FIRST LAST` | all with complete data | `release` / `both`: source times drawn |
| `--delays D0 D1` | all | `delay`: delays drawn [days] |
| `--block` | smallest of the file | destination block size |
| `--quantity` | `first_arrival` | `first_arrival` or `occupancy` |
| `--members` | all found | members drawn |
| `--stat` | `mean` | `none`, `mean`, `median`, `min`, `max`, `pooled` |
| `--label` | the label of the files | label of the particles |
| `--max-distance` | 1.5 × local block width | largest location–block distance [km] |
| `--ylim YMIN YMAX` | positive values drawn | ordinate range |
| `--map` | off | add the small map of the location and its block |
| `--map-size` | 4 | width of the location map [°] |
| `--dpi`, `--title` | 110, location · label · block | resolution, title |
| `-o` | `connectivity_{name}.png` | output pattern (`.png`) |

Each stored (delay, release) map is read once for all locations. Measured on
the SWIO Tromelin files (3 members, 4 locations), with 3 × 3 blocks: 2.5 s for `release` at
60 days, 4 s for `both` up to 180 days; with 1 × 1 cells up to 180 days
(every map read): 21 s and 0.75 GB.

### Destinations defined by a condition (`--variable`)

```sh
# Fraction of the released particles below 600 m at age 2 years, by source time
python -m enoch_viz.connectivity_series work/connectivity --variable holds_deep600 \
    --delay 730 --window 30 -o "{name}_D730.png"
# Fraction that went below 600 m within 2 years, and fraction lost within 2 years
python -m enoch_viz.connectivity_series work/connectivity --variable event_deep600 lost \
    --delay 730 -o "{name}_D730.png"
```

`--variable` replaces `--locations` (one of the two is required). It draws
variables of dimensions (delay, release) written by `enoch connectivity` for the
destinations defined by a condition, one PNG per variable (`{name}` is the
variable name):

| Variable | N(D, b) | Curve |
|---|---|---|
| `holds_<name>` | holds(a_D, b) | fraction of the released particles for which the condition holds at age D (lost particles: not holding) |
| `event_<name>` | Σ_{a ≤ a_D} event(a, b) | fraction that fulfilled the condition within D; only `count = "first"` and `reset = "none"` (otherwise several events per particle: refused) |
| `lost` | Σ_{a ≤ a_D} lost(a, b) | fraction lost (coast, bottom, open boundary) within D |

The source windows, completeness rule, modes (`release`, `delay`, `both`),
members and ensemble statistics are the same as for the locations. The title
gives the condition (attribute of the variable). `--block`, `--quantity`,
`--max-distance` and `--map` apply to locations only. It also works on files
written with `destination = "none"` (no map variable). Po, 10 members, one
variable at 730 days: about 2 s.

## Arrival time and arrival depth at a destination (`enoch_viz.arrival`)

```sh
# Two source windows of 30 days: arrival-time CDF, arrival-depth density, joint (delay, depth)
python -m enoch_viz.arrival work/connectivity --destination otranto --release-time 1990-01-15 2005-07-15 \
    --window 30 --plots time depth joint -o "otranto_{date}.png"
# All release bins with complete data; distributions among the particles that arrived within 2 years
python -m enoch_viz.arrival work/connectivity --destination otranto --average --max-delay 730 \
    --conditional --depth-step 25 -o "otranto_{date}.png"
```

For a destination defined by a condition with `count = "first"` and no
reset (typically an area: `box = { condition = "in box", table = true }`),
per member and source window (release bins b, weights w_b,
R = Σ_b w_b released(b)):

| Panel | Source | Quantity |
|---|---|---|
| `time` | `event_<name>` (no table needed) | F(D) = Σ_b w_b Σ_{delay_end ≤ D} event / R at the ends of the delay bins: fraction of the released particles arrived within D |
| `depth` | per-particle table (`<name>_time`, `<name>_depth`, `particle_release_time`) | p(z) = Σ_b w_b n(z, b) / (R Δz) [1/m] for the arrivals within the largest delay; Σ p Δz = F(D_max) |
| `joint` | per-particle table | fraction of the released particles per (delay, depth) bin, ensemble statistic, log colours |

- **Members and ensemble:** one thin curve per member and the pointwise
  `--stat` (`median` by default, or `mean`); the pointwise median of CDFs is
  again a CDF.
- **`--conditional`:** divides by the arrivals within the largest delay
  instead of R (F ends at 1, Σ p Δz = 1).
- **Joint colour scale:** logarithmic, from the smallest to the largest
  positive value by default; `--vmin` / `--vmax` fix the limits (e.g.
  `--vmin 1e-6 --vmax 1e-3`, the same for several figures). Values outside
  take the end colours, and the colour bar then has an arrow.
- **Markers:** the time panel has a marker at each delay-bin end (where F is
  known) when there are at most 40 points; `--no-markers` draws lines only.
- **Delays of the table:** the delay bin rule of `enoch connectivity`
  (⌈τ/Δ − 10⁻⁹⌉), so that the table reproduces `event_<name>` exactly
  (checked on the Po files); `--delay-step` (joint) is a multiple of the
  delay bin.
- **Depth bins:** from 0 to `--depth-max` (default: the deepest arrival,
  rounded up) by `--depth-step` (default: a 1-2-5 step giving about 40
  bins). Negative depths (particle above z = 0 when the free surface is
  raised; depth is positive down) are counted in the first bin, with a
  warning. Arrivals deeper than `--depth-max` are reported in a warning.
- **Source windows:** `--release-time DATE ...` (one figure per date,
  `{date}` in `-o`; `--window` as in `enoch_viz.connectivity`) or
  `--average` (within `--period`). Complete data only: every release bin
  used must have all its particles followed for `--max-delay`.
- Forward runs only for the table panels.
- Po, 30 members, `otranto`, 2 windows with the three panels: 18 s.

## Entropy diagnostics (`enoch_viz.entropy`)

```sh
python -m enoch_viz.entropy work/entropy/entropy_tromelin_b5.nc --delay 30 120 -o entropy_{plot}.png
python -m enoch_viz.entropy work/entropy/entropy_tromelin_b5.nc --plot all --delay 30 120 --origin -o entropy_{plot}.png
```

Reads the output file of `enoch entropy` (definitions: `docs/src/entropy.md`).

- **`age`:** against the age of the particles:
  - (a) the entropy of the climatological, synoptic and member distributions. The means are weighted by the particle numbers over the windows of the climatology, with a band between two percentiles (`--band`, default 10 and 90) over the windows, and over the members and windows;
  - (b) the information given by the release window (forced), by the member (chaotic), their sum, and the null level of the chaotic part; on a right axis (dotted), the relative information gains I_forced / H(climatology) and I_chaotic / ⟨H(synoptic)⟩, in % (`--no-relative` to omit them);
  - `--origin`: the curves start at age 0 with 0 (the seeding distribution taken as a Dirac: all particles in one state). The relative gains are not defined there.
- **`release`:** at each age of `--delay`, against the centre of the release windows:
  - D(member ‖ synoptic) for every member (thin lines) and their weighted mean, the chaotic information of the window (thick), with its null level (dashed);
  - D(synoptic ‖ climatology), the forced part, only for the windows of the climatology period: outside it, a window can have particles where the climatology has none (infinite relative entropy).

  The climatology period is shaded.
- **`all`:** the `age` figure (a, b) on top and one `release` panel per age of `--delay` below (c, d, …), in one file. All rows have the same height (the age panels are centred); the release panels span all the windows of the file, so they align even where the last windows have no particles of that age.

## Tests

```sh
cd visualization && python -m unittest discover -s tests
```

Colours follow the reference palette of the data-viz guidelines
(`enoch_viz/style.py`): light mode only; the palette validator was not run in
this environment (Node.js not installed), the values are the documented,
validated reference ones.
