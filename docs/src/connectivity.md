# Connectivity diagnostic (`enoch connectivity`)

`enoch connectivity <config.toml> [--member M] [--label L] [--distribute | --task K/N]`
(template: `julia bin/enoch.jl params connectivity`).

- **Input:** the trajectory files of `enoch advect`, either one per member and
  label or all its parts (`--part`, `--parts`). They must have the layout
  `time(trajectory, obs)`.
- **Output:** one file of counts per member and label.
- **Diagnostics planned for later:** ensemble diagnostics, transition
  matrices between selected sources and destinations, and destinations
  defined by tracers.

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
  Regions of other shapes (polygons, coastline stretches) must also be
  destinations during the computation. That option is postponed.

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

## Algorithm and cost

- **Reading:** the particles of each file are read in blocks of 65 536.
  Each block is split among the threads, by release time.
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
  The output file is compressed.
