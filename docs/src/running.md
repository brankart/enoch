# Running an advection

`enoch advect <config.toml> [--member M] [--part K/N]`
(template: `julia bin/enoch.jl params advect`; parameters marked
`<required>` must be given).

## Organisation

1. The grid file is read once.
2. For each ensemble member of `[ensemble] members` (or only `M`):
   the u, v, w files of the member are opened (patterns with `{member}`),
   and either read entirely (`load = "all"`) or progressively in time
   (`load = "progressive"`).
3. For each label of `[particles] labels`, in order: the particle file is
   read, the particles are advected (see [numerics.md](numerics.md)) and the
   trajectories are written to their own file.

Options: `[diffusion]` (sub-grid random walk with constant Kh, Kv; use
`[boundaries] surface = "reflect"` with Kv > 0), `[tracers]` (variables and
file patterns of tracers sampled at output times, same `{member}`/`*` rules
and time axis as the velocity).

The same particle file is used for every member, so that differences
between members come from the velocity fields only.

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
MPI (one launcher for all processes) and GPUs are planned (later steps).

## Example

`examples/vortex_ensemble/` runs the whole chain on two members of the
analytic vortex (see its README).
