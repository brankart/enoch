# EnOCH — Ensemble Ocean Connectivity Hub

Lagrangian connectivity from ensemble ocean model simulations (NEMO, CROCO):
seed particles, advect them in the velocity fields of every ensemble member,
and diagnose connectivity statistics and their time variability, separating
random (ensemble spread) from deterministic (ensemble mean) effects.

Core code in Julia; visualization tools in Python (`visualization/`).

**Status:** early development (version 0.1). The tools below were used for
two full ensemble experiments (30 members each): CROCO SWIO on CPUs
(`examples/adastra_tromelin`) and NEMO MED12 on GPUs
(`examples/jeanzay_po_full`).

## Available tools

- **Seeding** by named methods:
  - Gaussian clouds on the sphere;
  - uniform seeding per unit volume of water in a disc between two depths;
  - point lists and CSV files.

  Particles are released at given times, or continuously over windows
  (uniformly on the time-step clock).
  See [docs/src/seeding.md](docs/src/seeding.md).
- **Advection** of labelled particle sets in every ensemble member:
  - NEMO grids: regular lon-lat and curvilinear (e.g. MED12), z-levels with partial bottom cells;
  - CROCO grids: s-coordinates, free surface, velocity ω through the s-surfaces;
  - flux-preserving interpolation on the C-grid (`cgrid_flux`), consistent with the model's continuity equation, or trilinear (`linear`);
  - Euler, RK2 or RK4 time stepping, forward or backward, 2D or 3D;
  - coast reflection, losses at the open boundaries and at the bottom, a tracking duration per particle.

  See [docs/src/numerics.md](docs/src/numerics.md).
- **Sub-grid processes:**
  - reproducible random walk with constant Kh and Kv;
  - or Kv read from the model (NEMO `voavt`), with a well-mixed treatment of convective layers.
- **Tracers** (e.g. T, S, Kv) sampled at the particle positions along the trajectories.
- **Connectivity counts** (`enoch connectivity`, [docs/src/connectivity.md](docs/src/connectivity.md)), by member, release bin and delay bin:
  - first arrival in model cells or blocks of n × n cells, and occupancy at given ages;
  - destinations defined by Boolean conditions on position, depth, tracers, areas (polygons), age and calendar, with per-period counts, maps of the first events and a per-particle table of the first events.
- **Entropy diagnostics** (`enoch entropy`, [docs/src/entropy.md](docs/src/entropy.md)):
  - entropy and relative entropy of the occupancy distributions, for one member, all members (synoptic) and all release windows (climatology), as a function of the age of the particles;
  - information on the position given by the release window (forced) and by the member (chaotic), with a null level for sampling noise.
- **Figures and simple ensemble statistics** (Python, `visualization/`):
  - connectivity maps;
  - time series by release time or delay, with every member and an ensemble statistic;
  - arrival-time and arrival-depth distributions;
  - entropy curves and relative entropies (`enoch_viz.entropy`);
  - trajectory maps and animations.
- **Validation cases:**
  - an analytic vortex (accuracy, convergence order);
  - uniformity of a uniform seeding on CROCO and NEMO grids (`validation/`).
- **Parameter files** (TOML):
  - commented templates (`enoch params <step>`);
  - every parameter is checked before any computation;
  - all options, with defaults, units and allowed values: [docs/src/parameter_files.md](docs/src/parameter_files.md).
- **Input and output:**
  - model file sequences (one file per member and period: `{member}` and `{timetag}` in file names);
  - progressive loading, background reading of the records, optional Float32 storage;
  - trajectories in the CF trajectory layout, `time(trajectory, obs)` with obs counted from each particle's release.
- **Parallel execution:**
  - threads, and particles of a member split into parts;
  - all (member, part) units of an ensemble in one launch on any number of nodes (`--distribute`, Slurm, no MPI);
  - bit-reproducible whatever the number of threads or parts (counter-based random numbers).
- **GPU execution** through KernelAbstractions ([docs/src/gpu.md](docs/src/gpu.md)):
  - NVIDIA (CUDA): validated on Jean Zay V100s; results agree with the CPU within 1 m, and the time stepping is 9.5 times faster than on the 9 CPU cores of the GPU;
  - AMD (AMDGPU): implemented, not yet run on an AMD GPU.

## Yet to be included

- Other ensemble diagnostics: entropy of arrival times and depths, of single destinations, information from observations.
- Connectivity computed during the advection (online), without storing the trajectories.
- Transition matrices between sets of sources and destinations.
- Seeding during the advection, in a polygon, or along the coast.
- Exact polygon test for areas (now: the model cells whose centre is inside).
- Sampling error (binomial confidence intervals) drawn in the figures.
- Run on AMD GPUs.
- MPI (one member over several nodes).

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
julia -t auto bin/enoch.jl entropy entropy.toml                 # entropy diagnostics of the ensemble
```

Complete runs, from laptop examples to full ensemble experiments on
clusters, are described in [examples/README.md](examples/README.md); validation
cases in [validation/README.md](validation/README.md).

## Tests

See [test/README.md](test/README.md).

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
cd visualization && .venv/bin/python -m unittest discover -s tests
```

## Repository layout

| Path | Content |
|---|---|
| `bin/enoch.jl` | command line entry point ([bin/README.md](bin/README.md)) |
| `src/Parameters` | parameter schemas, TOML reading and validation |
| `src/Geometry` | spherical geometry |
| `src/Grids` | grid definitions (regular lon-lat, curvilinear and CROCO C-grids) |
| `src/Particles` | particle set (structure of arrays, status codes) |
| `src/Fields` | field records, time windows, velocity providers |
| `src/Interpolation` | index search and interpolation schemes |
| `src/Advection` | equations of motion, time steppers, boundaries, driver |
| `src/Seeding` | seeding methods |
| `src/IO` | NetCDF readers and writers (grid, fields, particles, trajectories) |
| `src/Connectivity` | connectivity: destination cells, segment traversal, counts |
| `src/Run` | `enoch advect` and `enoch connectivity` workflows (members, labels, parts) |
| `src/TestCases` | analytic test cases |
| `src/Diagnostics` | uniformity diagnostic (validation) |
| `src/Architectures` | CPU and GPU devices |
| `ext/` | GPU extensions (CUDA, AMDGPU, KernelAbstractions), loaded when these packages are installed |
| `src/CLI` | command line commands |
| `test/` | unit and integration tests |
| `validation/` | validation cases and configurations |
| `examples/` | complete example runs |
| `docs/` | documentation (`docs/src`, index in [docs/README.md](docs/README.md)) and decision records (`docs/decisions`) |
| `visualization/` | Python visualization tools (`enoch_viz`, see its README) |

## Development

The code of EnOCH was written by an AI coding assistant, Claude Opus 5.5
(Anthropic), used through the Claude Code command-line tool, under the
supervision of the authors, who did not write code directly. A smaller model
of the same family (Claude Haiku 5.5) was used by the tool for auxiliary
tasks, such as web searches and summaries of web pages. For each task, the authors gave
written instructions: scientific specifications, numerical methods, tests to
run and limits of the task. The assistant returned the code and a report of
what was done, which checks were run and passed, and which questions
remained open. Scientific choices (equations, numerical schemes, definitions
of the diagnostics, parameters) were made or approved by the authors. Every
development is checked by the tests (`test/`) and the validation cases
(`validation/`); the main design decisions are recorded in `docs/decisions/`.
Every commit carries a `Co-Authored-By` line naming the assistant.

## Licence

CeCILL v2.1 free software licence: [LICENSE](LICENSE) (English),
[LICENSE-fr.txt](LICENSE-fr.txt) (French).
