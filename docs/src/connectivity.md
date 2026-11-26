# Connectivity diagnostic (`enoch connectivity`)

`enoch connectivity <config.toml> [--member M] [--label L] [--distribute | --task K/N]`
(template: `julia bin/enoch.jl params connectivity`).

- **Input:** the trajectory files of `enoch advect`, either one per member and
  label or all its parts (`--part`, `--parts`). They must have the layout
  `time(trajectory, obs)`.
- **Output:** one file of counts per member and label.
- **Two kinds of destinations**, in the same pass and the same file:
  - **cells**: blocks of n × n model cells (`[connectivity] destination =
    "cells"`, the default; below);
  - **conditions**: named Boolean conditions on position, depth, tracers,
    age, calendar and areas (`[destinations]`, `[areas]`; see
    [Destinations defined by a condition](#destinations-defined-by-a-condition)).
    With `destination = "none"`, only these are counted.
- **Ensemble diagnostics:** `enoch entropy` reads the occupancy counts of
  all members ([entropy.md](entropy.md)).
- **Diagnostics planned for later:** other ensemble diagnostics, transition
  matrices between selected sources and destinations, online computation.

## Definitions

- **Destination:** a block of n × n model T cells (n = 1: the model cells).
  Destinations of one size are disjoint.
  - **Several sizes in one pass:** `cell_block = [1, 3, 10]` gives one set of
    variables per size n (suffix `_b<n>`).
  - The path is followed once at model-cell resolution, and each ocean cell
    crossed is mapped to its block at every size, each size with its own
    first-arrival marks.
  - The counts of each size are therefore exact first arrivals in its
    blocks.
  - A particle reaches a destination when it enters one of its **ocean**
    cells.
  - Cells are unit squares around the T points in fractional grid indices.
    On curvilinear and CROCO grids, `locate` inverts the bilinear map of the
    T points.
- **Source:** the particles of the label released in a source window
  [t_o − dt_o/2, t_o + dt_o/2).
  - The output stores **release bins** of width Δt_o (`release_bin_s`, a
    multiple of the advection time step) from the start of the run.
  - A source window is any set of consecutive release bins, chosen when the
    file is read. Its width dt_o is a multiple of Δt_o.
- **First arrival:** the first time a particle enters an ocean cell of the
  destination. Its delay τ = |t − release time| falls in **delay bin** a,
  i.e. τ ∈ ((a − 1) Δdt, a Δdt] (`delay_bin_s`), up to dt_max
  (`max_delay_s`). Delay 0, the release cell, is in bin 1.
- **Connectivity** of destination d, source window W and delay dt:

      C(d, W, dt) = Σ_{b ∈ W} Σ_{a: aΔdt ≤ dt} first_arrival[d, b, a] / Σ_{b ∈ W} released[b]

  This is the fraction of the source particles that have reached d before
  dt. Without the sum over a, it is the distribution of first-arrival
  times.
- **Occupancy at age τ** (option `occupancy = true`): the number of particles
  of bin b in destination d at age a·Δdt, from the observed positions.
  Δdt must be a multiple of the output interval.
- **Backward runs:** the same definitions apply with the roles of source and
  destination exchanged; delays are counted backward from the release.

### Detection between observations (`detection`)

- **`"segments"` (default):** the path between two observations is a
  straight segment in grid index space, travelled at uniform speed in time.
  - All cells it crosses are reached, at the time it enters them (Amanatides
    & Woo 1987 grid traversal).
  - A particle lost between two observations follows the segment from its
    last observation to its loss position (`lon_lost`, `lat_lost`,
    `time_lost`).
- **`"points"`:** only the cells of the observed positions count. With daily
  observations this misses passages: on the SWIO grid (Δx ≈ 9.2 km),
  particles move about 14 km a day.
- **Online, during the advection (planned):** the positions of every time
  step would be used, with the same functions (`segment_cells`,
  `state_cell_coordinates`).

### Aggregation after the computation

| Aggregation | Exact? | Why |
|---|---|---|
| Over release bins (source windows) | yes | each particle is in one bin |
| Over delay bins (cumulative) | yes | each first arrival is in one delay bin |
| `occupancy` over cells | yes | a particle is in one cell at a given age |
| `first_arrival` over cells | **no** | a particle crossing several cells of a region is counted once per cell. The sum overestimates the connectivity of the region; the maximum over its cells underestimates it |

- **Measured overestimate:** on a SWIO file (30 days), a particle reaches on
  average 46.6 model cells, 16.2 blocks of 3 × 3 and 5.5 blocks of
  10 × 10. Summing cell counts would overestimate the connectivity of
  3 × 3 blocks by about 3 times.
- **To get coarser maps:** compute the block sizes needed in the same pass.
  Regions of other shapes (polygons) must also be destinations during the
  computation: use a destination `in <area>` (see below).

### Counts stored (no fractions, no confidence intervals)

| Variable | Dimensions (Julia order) | Meaning |
|---|---|---|
| `first_arrival_b<n>` | (x_b<n>, y_b<n>, release, delay) Int32 | particles of release bin b with first arrival in destination d (n × n cells) in delay bin a |
| `occupancy_b<n>` | (x_b<n>, y_b<n>, release, delay) Int32 | (option) particles of bin b in d at age `delay_end` |
| `released` | (release) | particles released in the bin |
| `lost` | (release, delay) | particles lost (coast, bottom, open boundary) with a loss delay in the bin |
| `incomplete` | (release) | particles followed for less than dt_max without being lost (end of the run): their later arrivals are missing |
| `release_start`, `release_end` | (release) | bin limits, time units of the trajectories |
| `delay_end` | (delay) | upper bound of the delay bin [s] |
| `lon_b<n>`, `lat_b<n>`, `ocean_cells_b<n>` | (x_b<n>, y_b<n>) | mean position of the T points of the destination, number of ocean cells |

- **Global attributes:** member, label, input files, the `[connectivity]`
  parameters, the run attributes of the trajectories, and
  `rejected_segments` (see below).
- **Compression:** the counts are mostly zeros and are compressed
  (`deflate_level`, default 1).
- **Values derived when a figure is made:** the cumulative values (sum over
  delay bins), the source windows (sum over release bins) and the
  confidence intervals.
  - For k arrivals among N particles, the binomial relative standard error
    is √((1 − p)/(N p)) with p = k/N.
  - The Wilson or Clopper–Pearson intervals use (k, N).

### Input checks

- The files of one member and label must come from the same run: their
  start time, duration, direction, time step, tracking duration and output
  interval are compared. Their `member` and `label` attributes must match.
- `max_delay_s` must not exceed the tracking duration of the trajectories.
- A segment crossing more than `max_segment_cells` cells (default 50) is not
  followed. Such a jump is implausible and points to corrupted input: a
  transferred file once held 1 MiB of zeros, which turned latitudes into
  0.0. These segments are counted in `rejected_segments` and reported in a
  warning.

## Destinations defined by a condition

A destination can be the **fulfilment of a condition** instead of a cell:
"the particle has gone below 600 m", "has met Kv > 0.1 m²/s", "has entered
the Otranto area below 400 m in winter". Each has a name, used in the
output variables.

    [destinations]
    deep600 = "depth > 600"
    convection = { condition = "voavt > 0.1", map = "first" }
    deep600_winter = { condition = "depth > 600 and month in {12, 1, 2, 3, 4}",
                       reset = "year", year_start = "08-01" }
    otranto_deep = { condition = "in otranto and depth > 400", count = "entries" }

    [areas]
    otranto = "otranto.txt"          # one "lon lat" per line; or [[lon, lat], ...]

### Conditions

Each line below defines a rule of the grammar. Quoted words are typed as
written; `{ ... }` means "repeated zero or more times"; `|` separates
alternatives.

    condition   := disjunction
    disjunction := conjunction { "or" conjunction }
    conjunction := unary { "and" unary }
    unary       := "not" unary | "(" condition ")" | atom
    atom        := "true" | variable op number | variable "in" "[" a "," b "]"
                 | "month" "in" "{" m1, m2, ... "}" | "in" area
    op          := < | <= | > | >=

In words: a condition is one or more conjunctions joined by `or`, and a
conjunction is one or more terms joined by `and`. So `not` binds tightest,
then `and`, then `or`, and parentheses override: `a or b and c` means
`a or (b and c)`. Examples: `"in otranto and depth > 400"`,
`"depth > 600 and month in {12, 1, 2, 3}"`,
`"not in otranto and (depth > 800 or voavt > 1)"`.

| Variable | Meaning |
|---|---|
| `lon`, `lat` | position [degrees] |
| `depth` | depth [m], positive down (as in the trajectory files) |
| any variable (obs, trajectory) of the files | tracers sampled along the trajectories, e.g. `votemper`, `vosaline`, `voavt` (their units) |
| `age_days` | time since the release [days] (\|t − release\| for backward runs) |
| `year`, `month`, `doy` | calendar of the observation time (Gregorian, from the time units of the files; `doy` 1–366) |
| `in <area>` | the particle is in an ocean cell of the area |

- **Areas:** an area is the set of **ocean model cells whose T point lies
  inside the polygon** (lon, lat; even–odd rule). Its resolution is one
  model cell. An exact polygon test is postponed.
- **No equality tests** (meaningless for real numbers); `in [a, b]` is a
  closed interval.
- **Errors are reported before any work:** syntax, unknown option,
  undefined area (parameter check); a variable missing from the
  trajectory files, an area with no ocean cell (at the start of the run).

### Detection along the path

- Between two observations, every numeric variable (lon, lat, depth,
  tracers, age) is taken as **linear in time**, as the position on the
  straight segment of the cell traversal.
  - A comparison then holds on one interval of the segment.
  - Calendar variables are piecewise constant (pieces bounded by the
    calendar boundaries crossed).
  - `in area` holds on the pieces of the segment inside the cells of the
    area (cell traversal).
  - `and`, `or`, `not` are the intersection, union and complement of these
    interval sets. The first point of the result gives the time and place
    of fulfilment. This is exact for the linear path.
- **Limits:**
  - An extremum between two observations is missed (e.g. a short excursion
    below 600 m, a Kv spike). Online evaluation at every time step would
    remove this for position conditions.
  - A tracer value NaN (masked) makes a comparison false on the segment.
  - `voavt` along the trajectories comes from the 5-day means of the model:
    a threshold detects persistent mixing, not single convective events.
- **Path to the loss position:** followed, as for the cells, for conditions
  on position, depth (`depth_lost`), age and calendar only. Tracers are not
  known there.
- **`detection = "points"`:** conditions tested at the observations only.

### Options of a destination

| Option | Values (default first) | Meaning |
|---|---|---|
| `count` | `"first"`, `"entries"` | first fulfilment (including the release, delay 0, if the condition holds there), or every passage false → true (a state holding at the release is not an entry) |
| `reset` | `"none"`, `"year"`, `"month"` | with a reset, the first fulfilment (or entry) is counted again in each period: hydrological year from `year_start` (MM-DD, default 01-01), or calendar month. Forward runs only |
| `map` | `"none"`, `"first"`, `"arrival"` | `first`: cell (block) where each event occurs; `arrival`: first entry in each cell (block) while the condition holds (needs `count = "first"`, no reset). Block sizes: `cell_block` |
| `occupancy` | `false`, `true` | particles for which the condition holds at age a·Δdt (observations) |
| `table` | `true`, `false` | per-particle table of the first event (per period with `reset`) |

### Output variables of a destination `<name>`

| Variable | Dimensions (Julia order) | Meaning |
|---|---|---|
| `event_<name>` | (release, delay) Int32 | events (first fulfilments, or entries) of particles of release bin b in delay bin a |
| `event_period_<name>`, `period_<name>_start` | (release, period_<name>) | the same by period of the event (with `reset`; exact period) |
| `holds_<name>` | (release, delay) | (occupancy) particles for which the condition holds at age `delay_end` |
| `map_first_<name>_b<n>` | (x_b<n>, y_b<n>, release) | (map = first) events by destination cell block; the sum over cells = `event_<name>` summed over delay (events inside the grid's ocean cells) |
| `map_arrival_<name>_b<n>` | (x_b<n>, y_b<n>, release, delay) | (map = arrival) first entry in the block while the condition holds |
| `<name>_time`, `<name>_lon`, `<name>_lat`, `<name>_depth` | (particle) or (slot_<name>, particle) | (table) time and place of the first event; with `reset`, slot j is the period period(release) + j − 1; NaN: none |
| `particle_trajectory`, `particle_release_time`, `particle_status`, `particle_followed_until` | (particle) | (table) the particles of the files, in file order; followed until the last observation within `max_delay_s`, or the loss |

- The fractions are `event / released` per release bin or source window, as
  for the cells. `incomplete` gives the particles cut by the end of the run
  (their later events are missing). With the per-particle table, the
  censoring can be handled exactly: a particle can only have an event before
  `particle_followed_until`.
- **Exact aggregations:** over release bins, delay bins and periods; the
  per-particle table allows any other binning or window.

## Algorithm and cost

- **Reading:** the particles of each file are read in blocks; the block
  size follows from `block_memory_mb` (default 512 MB: positions and
  condition variables of all observations up to `max_delay_s`, as stored,
  e.g. Float32; at most 65 536 particles). The `time` variable is not
  read: observation k is at release + (k − 1) Δ_obs, which is exactly what
  the files hold. Each block is split among the threads, by release time.
- **Groups of release bins:** the counts by destination cell (`first_arrival`,
  `occupancy`, the maps) are dense arrays. Their memory per release bin is
  computed at the start; the release bins are processed in groups that fit
  in `max_memory_gb` (default 16), and each group is written as soon as it
  is complete. The particles of a group are read from the first to the last
  particle of its bins: with files ordered by release time, as written by
  `enoch advect`, nothing is read twice. One release bin larger than the
  limit stops the run before any work, with the size needed. The result
  does not depend on the groups (tested). The output is written to
  `<file>.part` and renamed when complete.
- **Counting:**
  - Within a thread, the particles are processed one after the other.
    Destinations already reached by the current particle are marked in a
    `stamp` array of the size of the destination grid, so each particle
    counts once per destination without a set per particle.
  - Each thread records its increments, which are added to the totals after
    the block.
  - The result does not depend on the threads or the block size (tested).
- **Measured on the Mac** (one SWIO file of the Adastra run: 569 726
  particles, 31 daily observations, 30 days, 5-day bins, occupancy on):

| Phase | 1 thread | 4 threads |
|---|---|---|
| counting, incl. file reading | 5.4 s | 1.6 s |
| writing the counts (219 × 6 bins, 2 variables, deflate 1) | 4 s | 4 s |

  - Counting costs about 0.3 µs per segment; this file gives 47 first
    arrivals per particle.
  - Counting block sizes [1, 3, 10] instead of [1] takes 5.8 s instead of
    5.5 s (1 thread).
  - Expected for one member of the 180-day run: 64 files × 6 times more
    segments, about 0.6 core-hours of counting, plus reading the
    trajectories.
- **Memory of the totals:** destinations × release bins × delay bins × 4
  bytes, summed over the block sizes, doubled with occupancy. A block size
  n adds about 1/n² of the model-cell memory. For the SWIO grid with 219 bins of 5 days
  and 36 delay bins, that is 6.8 GB (13.7 GB with occupancy) per process.
  The output file is compressed. Above `max_memory_gb`, the release bins are
  processed in groups (see above). For the Po run (MED12 extraction, 102 ×
  106 cells, 3031 release bins and 365 delay bins of 5 days), model-cell maps
  need 48 GB per member: use `destination = "none"` with condition
  destinations, coarser bins, or blocks.
