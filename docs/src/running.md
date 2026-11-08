# Running an advection

`enoch advect <config.toml> [--member M] [--part K/N]`, or in a parallel
launch `enoch advect <config.toml> --distribute [--parts P] [--member M]`
(template: `julia bin/enoch.jl params advect`; parameters marked
`<required>` must be given).

## Organisation

1. The grid file is read once.
2. For each ensemble member of `[ensemble] members` (or only `M`):
   the u, v, w files of the member are opened (patterns with `{member}`),
   and read progressively in time (`load = "progressive"`, default) or
   entirely at the start (`load = "all"`).
3. For each label of `[particles] labels`, in order: the particle file is
   read, the particles are advected (see [numerics.md](numerics.md)) and the
   trajectories are written to their own file.

Options: `[diffusion]` (sub-grid random walk with constant Kh, Kv; use
`[boundaries] surface = "reflect"` with Kv > 0), `[tracers]` (variables and
file patterns of tracers sampled at output times, same `{member}`/`*` rules
and time axis as the velocity).

The same particle file is used for every member, so that differences
between members come from the velocity fields only.

`load = "all"` reads every record of the files, whatever the run
duration: with yearly files (366 daily records of 10.8 M points, 87 MB
each in memory) this is about 32 GB per 3-D variable. Keep the default
`load = "progressive"` for model output files.

Input files: each field keeps the file of its last record open (no
reopening for every record; about 10 % less reading time on a local disk)
and closes it when the next record is in another file of the sequence and
at the end of the member.

## Output on the terminal (timing)

```
member 1: input fields prepared in 0.3 s (load = "progressive")
  member 1, label sites: step 218/432, day 4.54 of 9.0: 4.42 s (reading 2.2 s, stepping 1.65 s, output 0.57 s)
member 1, label sites: 6000 particles, 1 threads, 6.32 s (reading 2.95 s, stepping 2.34 s, output 1.03 s) -> ...
```

- *prepared*: opening the files (and, with `load = "all"`, reading every
  record) before the run.
- *reading*: records loaded during the run by the velocity and tracer
  windows, including their conversion to the grid units (CROCO: ω/(∂z/∂κ)).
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

### Choosing the number of threads

Threads share the particle loop of each time step (and the conversion of
CROCO ω records); reading the records is done by one thread per process.

- Never use more threads than the cores reserved for the process:
  `julia -t N` with N = `--cpus-per-task`. Avoid `-t auto` on large nodes:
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
