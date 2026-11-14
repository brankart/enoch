# EnOCH — Ensemble Ocean Connectivity Hub

Lagrangian connectivity from ensemble ocean model simulations (NEMO, CROCO):
seed particles, advect them in the velocity fields of every ensemble member,
and diagnose connectivity statistics and their time variability, separating
random (ensemble spread) from deterministic (ensemble mean) effects.

Core code in Julia; visualization tools in Python (`visualization/`).

**Status:** early development. Available so far:
- seeding by named methods (Gaussian clouds on the sphere, released at given
  times or progressively, uniformly in time over windows; point lists, CSV);
- advection of labelled particle sets for every ensemble member: linear
  interpolation of C-grid velocities read from NEMO files (regular lon-lat
  and curvilinear grids such as MED12, partial bottom cells) and CROCO files
  (s-coordinates, free surface, ω), file sequences (one file per member
  and period: `{member}` and `{timetag}` in file names), progressive loading,
  Euler/RK2/RK4,
  forward/backward, 2D/3D, boundary behaviour, threads, particle parts,
  background reading of the records, optional Float32 storage;
- parallel launch of all members on any number of nodes (`--distribute`,
  Slurm, no MPI);
- GPU execution through KernelAbstractions (CUDA, AMDGPU), optional and
  experimental: implemented and tested on the CPU, not yet run on a GPU
  ([docs/src/gpu.md](docs/src/gpu.md));
- sub-grid diffusion (reproducible random walk, constant Kh, Kv) and
  tracer tagging (tracers sampled at the particle positions);
- trajectory output in the CF trajectory layout, `time(trajectory, obs)` with
  obs counted from each particle's release, and a tracking duration (one file
  per label and member);
- connectivity counts (`enoch connectivity`): first arrival of the particles
  in destination cells, by release bin and delay bin, and optionally
  occupancy at given ages; destinations defined by conditions on depth,
  tracers, areas (polygons), age and calendar, with per-period counts, maps
  and a per-particle table of the first events
  ([docs/src/connectivity.md](docs/src/connectivity.md));
- the analytic axisymmetric vortex test case and its accuracy check;
- Python figures: trajectory maps (members as small multiples, coloured by
  release site or tracer) and animations (`visualization/`).

Not yet available: ensemble and online connectivity diagnostics,
transition matrices, MPI (one member over several
nodes).

## Installation

Requirements: Julia ≥ 1.10 (tested with 1.13.3), Python ≥ 3.10 for visualization.

```sh
git clone git@github.com:brankart/enoch.git
cd enoch
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Package versions: `Manifest-v1.13.toml` records the exact versions used for
development and testing; Julia 1.13 uses it automatically. Any other Julia
version (e.g. 1.10 on a cluster) ignores it and `Pkg.instantiate()` resolves
a fresh `Manifest.toml` within the bounds of `[compat]` in `Project.toml`
(that file is git-ignored). Packages are downloaded once, so run the command
on a machine with internet access; on clusters with a small home quota, set
`JULIA_DEPOT_PATH` (e.g. to a work directory) before installing, and in job
scripts.

Julia can be installed with juliaup: `curl -fsSL https://install.julialang.org | sh`.

### Installation on HPC clusters

Installation checked on Adastra (CINES, HPE Cray) with the site module of
Julia 1.10.0.

```sh
module purge                                  # start from a clean environment
module load julia
export JULIA_DEPOT_PATH=$WORKDIR/julia_depot  # optional: packages outside a small home quota
cd enoch
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

- Run the installation on a login node with internet access; compute nodes
  then use the installed packages.
- Start every job script with the same `module purge`, `module load julia`
  and `JULIA_DEPOT_PATH` lines.
- Symptom of a polluted environment: precompilation of OpenSSL_jll,
  HDF5_jll, NetCDF_jll and NCDatasets fails with
  `/lib64/libcrypto.so.3: version 'OPENSSL_3.3.0' not found`. Modules loaded
  before Julia make the older system OpenSSL library be used instead of the
  one shipped with the Julia packages; `module purge` before
  `module load julia` fixes it.
- If the site Julia cannot be used, the official binaries (juliaup, or the
  tarball from julialang.org unpacked in a work directory) are
  self-contained.

Visualization environment (optional):

```sh
python3 -m venv visualization/.venv
source visualization/.venv/bin/activate
pip install --only-binary=netCDF4 -r visualization/requirements.txt
```

`requirements.txt` gives minimum versions (any Python ≥ 3.10); the exact
versions tested (macOS, Python 3.12) are in `requirements-tested.txt`. On
clusters, use a recent Python module if the default `python3` is old (e.g.
`module load cray-python` on Adastra) before creating the environment.

## Usage

```sh
julia bin/enoch.jl help                    # list commands
julia bin/enoch.jl params vortex > my.toml # commented parameter template
julia bin/enoch.jl vortex my.toml          # generate the vortex test case
julia -t auto bin/enoch.jl vortex-check validation/axisymmetric_vortex/check_gaussian.toml
                                           # accuracy of interpolation and advection
```

Use `julia -t N` to advect particles on N threads, or `julia -t N,1` to add
one thread that reads the next records in the background (see
[docs/src/running.md](docs/src/running.md)).

Typical workflow (templates: `julia bin/enoch.jl params seed`, `... params advect`):

```sh
julia bin/enoch.jl seed seed.toml                    # particle file of one label
julia -t auto bin/enoch.jl advect advect.toml        # all labels, all members
julia -t auto bin/enoch.jl advect advect.toml --member 3 --part 1/4
srun julia -t 4 bin/enoch.jl advect advect.toml --distribute   # members shared among Slurm tasks
julia -t auto bin/enoch.jl connectivity connectivity.toml       # counts per member and label
```

See `examples/vortex_ensemble/` (analytic fields), `examples/nemo_med12/`
(NEMO MED12 ensemble), `examples/croco_swio/` (CROCO SWIO ensemble) and
`examples/slurm/` (all members in one Slurm launch) for
complete runs, and
`validation/axisymmetric_vortex/` for accuracy checks.

## Tests

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
cd visualization && .venv/bin/python -m unittest discover -s tests
```

## Repository layout

| Path | Content |
|---|---|
| `bin/enoch.jl` | command line entry point |
| `src/Parameters` | parameter schemas, TOML reading and validation |
| `src/Geometry` | spherical geometry |
| `src/Grids` | grid definitions (regular lon-lat C-grid) |
| `src/Particles` | particle set (structure of arrays, status codes) |
| `src/Fields` | field records, time windows, velocity providers |
| `src/Interpolation` | index search and interpolation schemes |
| `src/Advection` | equations of motion, time steppers, boundaries, driver |
| `src/Seeding` | seeding methods |
| `src/IO` | NetCDF readers and writers (grid, fields, particles, trajectories) |
| `src/Connectivity` | connectivity: destination cells, segment traversal, counts |
| `src/Run` | `enoch advect` and `enoch connectivity` workflows (members, labels, parts) |
| `src/TestCases` | analytic test cases |
| `src/CLI` | command line commands |
| `test/` | unit and integration tests |
| `validation/` | validation cases and configurations |
| `examples/` | complete example runs |
| `docs/` | documentation (`docs/src`) and decision records (`docs/decisions`) |
| `visualization/` | Python visualization tools (`enoch_viz`, see its README) |

## Licence

CeCILL v2.1 free software licence: [LICENSE](LICENSE) (English),
[LICENSE-fr.txt](LICENSE-fr.txt) (French).
