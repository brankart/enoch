# Running an advection

`enoch advect <config.toml> [--member M] [--part K/N]`, or in a parallel
launch `enoch advect <config.toml> --distribute [--parts P] [--member M]`
(template: `julia bin/enoch.jl params advect`; parameters marked
`<required>` must be given).

## Organisation

1. The grid file is read once.
2. For each ensemble member of `[ensemble] members` (or only `M`):
   the u, v, w files of the member are opened (patterns with `{member}`,
   and `{timetag}` for files split in time, see
   [file_formats.md](file_formats.md)),
   and read progressively in time (`load = "progressive"`, default) or
   entirely at the start (`load = "all"`).
3. For each label of `[particles] labels`, in order: the particle file is
   read, the particles are advected (see [numerics.md](numerics.md)) and the
   trajectories are written to their own file.

Options: `[diffusion]` (sub-grid random walk with constant Kh, Kv; use
`[boundaries] surface = "reflect"` with Kv > 0), `[tracers]` (variables and
file patterns of tracers sampled at output times, same `{member}`/`{timetag}`/`*` rules
and time axis as the velocity).

The same particle file is used for every member, so that differences
between members come from the velocity fields only.

**Observations and tracking duration:**
- **Observations:** each particle is observed every `output_interval_s`
  from its release (obs 1 = release, see [file_formats.md](file_formats.md)).
- **Tracking duration:** with `[advection] tracking_duration_s` = D > 0,
  each particle is advected for D, then gets the status `completed`. With
  D = 0 (default), it is tracked until the end of the run.
- **End of the run:** a particle released less than D before
  `start_time_s + duration_s` is tracked until then only.
  `duration_s` must not go beyond the velocity files.
- **Run interval:** each (label, member, part) runs only from the first
  release of its particles to the end of their tracking (shown in the log
  line: "days a–b of the run").

**Progressive releases** (Gaussian seeding with `release = "uniform"`,
[seeding.md](seeding.md)):
- **Visited particles:** the particle file is sorted by release time, so
  each step visits only the particles in flight. These are the particles
  released during the last D, a contiguous index range.
- **Parts:** with `--part K/N` or `--parts P`, each part holds a block of
  release times. It therefore reads only the records of its own period.
  Example: with 36 monthly windows, `--parts 36` gives about one month plus
  D per part.
- **Same results:** a file not sorted by release time gives the same
  trajectories, with more work: every particle is visited at every step,
  and the output buffer may cover all particles (warning above 4 GiB).
- **Output memory:** with several release times, the trajectory writer
  keeps only blocks of 8 observations per particle in memory (2 blocks:
  16 values per variable and particle). Completed blocks are written
  together, at the latest about every 8 observations. Memory therefore does
  not grow with the tracking duration. Measured (synthetic part of 570 000
  particles released over 17 days, 181 daily observations, Float64): peak
  memory 1.5 GiB instead of 5.2 GiB with the previous whole-trajectory
  buffer, writing 5.9–7.3 s instead of 8.4–8.6 s, identical file contents.
  The files are chunked as blocks of 8 observations × 8192 trajectories.
- **Measured on SWIO** (60 000 particles released over 6 days, D = 3 days,
  member 2, 3 threads): stepping takes 2.4 s with the sorted file and 3.7 s
  with the same particles in reverse order.
  - The gain grows with the ratio of all particles to particles in flight.
    That ratio is about 18 for 10⁶ particles a month over 3 years with
    D = 2 months.

`load = "all"` reads every record of the files, whatever the run
duration: with yearly files (366 daily records of 10.8 M points, 87 MB
each in memory) this is about 32 GB per 3-D variable. Keep the default
`load = "progressive"` for model output files.

`[input] storage = "float32"` holds the records in Float32 (half the
memory: 44 MB per record of 10.8 M points instead of 87 MB). Values read
from Float32 files (the usual model output) are kept exactly; fields
converted when loaded (velocities divided by the scale factors, CROCO
ω/(∂z/∂κ)) and packed or Float64 inputs are rounded to Float32 (relative
error ≤ 6·10⁻⁸). Interpolation and time stepping stay in Float64. Effect
measured on the CROCO SWIO example (9 days, 2 × 6000 particles): positions
differ from the Float64 run by at most 6·10⁻⁷ degree and depths by
7·10⁻⁵ m, with the same particle statuses. Default: `"float64"`.

**Background reading** (`[input] prefetch = true`, default): while the
particles are advected, the next record of every field (velocity and
tracers, up to the end of the run) is read in a separate task, and the
time step that needs it only waits if it is not finished yet. Results are
bit-identical. It requires one *interactive* Julia thread to do the reading
(`julia -t N,1`: N threads for the particles plus one for reading);
without it, reading stays in the foreground (it would otherwise take a
thread from the particle loop). The window holds one more record per
field. File reading is serialised (the NetCDF/HDF5 libraries are not
thread-safe). Measured on the Mac (CROCO SWIO, member 2, 9 days, 3
threads): 6000 particles 1.40 s → 0.99 s, 60 000 particles 5.91 s →
5.38 s. The reading thread and the particle threads share the memory
bandwidth and caches, so stepping can slow down a little while a record is
read.

Input files: each field keeps the file of its last record open (no
reopening for every record; about 10 % less reading time on a local disk)
and closes it when the next record is in another file of the sequence and
at the end of the member.

## Output on the terminal (timing)

```
member 1: input fields prepared in 0.3 s (load = "progressive", storage = "float64", background reading on)
  member 1, label sites: step 218/432, day 4.54 of 9.0: 4.42 s (reading 2.2 s, stepping 1.65 s, output 0.57 s)
member 1, label sites: 6000 particles, 1 threads, 6.32 s (reading 2.95 s, stepping 2.34 s, output 1.03 s) -> ...
```

- *prepared*: opening the files (and, with `load = "all"`, reading every
  record) before the run.
- *reading*: time the run waited for records of the velocity and tracer
  windows, including their conversion to the grid units (CROCO:
  ω/(∂z/∂κ)). With background reading, only the part that was not hidden.
- *hidden reading* (with background reading only): reading done while the
  particles were advected.
- *output*: tracer sampling and writing of the trajectory file.
- *stepping*: the rest: time stepping, boundaries, diffusion, and the
  compilation of the code during the first label of a process (a few
  seconds).
- Progress lines (indented) are printed every
  `[output] progress_interval_s` seconds of wall-clock time (60 s by
  default, 0 = none).

## Parallel execution

- **Threads** (`julia -t N`): particles are advected in parallel threads
  within one process; results are bit-identical whatever N.
- **One process per member**: launch one `enoch advect --member M` per member
  (e.g. one per core or node); each process only reads the files of its
  member and writes its own output files.
- **Several processes per member**: `--part K/N` advects the K-th of N
  contiguous parts of every label and writes `..._p<K>of<N>.nc`; the parts
  concatenated along `trajectory` are identical to a single run. Each
  process reads the velocity of the member.
- **One launch for everything** (`--distribute`): every task of a parallel
  launch (`srun`) runs the same command; the work units (member, part),
  member-major, are shared round robin: task k of N (from `SLURM_PROCID` +
  1 and `SLURM_NTASKS`, or `--task K/N`) runs units k, k + N, ... With
  `--parts P` every member is split into P parts. Results do not depend on
  the number of tasks (each unit writes the same file as the corresponding
  `--member M --part K/P` run). The tasks may span several nodes; no MPI is
  used. Example: `examples/slurm/`.
- **GPU** (`[compute] device = "cuda"`, validated on V100, or `"amdgpu"`, not yet run): see
  [gpu.md](gpu.md).

### Choosing the number of threads

Threads share the particle loop of each time step (and the conversion of
CROCO ω records); reading the records is done by one thread per process.

- Never use more threads than the cores reserved for the process:
  `julia -t N` with N = `--cpus-per-task`, or `julia -t N-1,1` to keep one
  of them for background reading. Avoid `-t auto` on large nodes:
  it starts one thread per hardware thread of the node. On Adastra (GENOA
  node, 384 hardware threads, Julia 1.10), the CROCO example with 20
  particles took 165 s per member with `-t auto` (384 threads) and 5.6 s
  with `-t 1` (most likely the cost of starting and synchronising all
  the threads at every time step; not profiled).
- Members first: one process per member with 1 thread uses the cores
  best, since each process also reads its own fields in parallel with the
  others.
- Add threads per member (`--cpus-per-task` > 1) when cores remain after
  one per member, or when memory limits the number of processes per node,
  and only with many particles: one particle costs about 0.5–1 µs per RK4
  step and per core, so threads pay off from about 10⁴ particles per
  thread.
- Check with the timing line: threads only reduce *stepping*. If
  *reading* dominates, more threads do not help (Adastra, 5000 particles,
  10 days: 7.1 s with 1 thread, 5.5 s with 8).

## Example

`examples/vortex_ensemble/` runs the whole chain on two members of the
analytic vortex (see its README).
