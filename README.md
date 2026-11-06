# EnOCH — Ensemble Ocean Connectivity Hub

Lagrangian connectivity from ensemble ocean model simulations (NEMO, CROCO):
seed particles, advect them in the velocity fields of every ensemble member,
and diagnose connectivity statistics and their time variability, separating
random (ensemble spread) from deterministic (ensemble mean) effects.

Core code in Julia; visualization tools in Python (`visualization/`).

**Status:** early development. Available so far: parameter handling, the
analytic axisymmetric vortex test case, and the advection core (linear
interpolation of C-grid velocities, Euler/RK2/RK4, forward/backward, 2D/3D,
boundary behaviour, threads) with its accuracy check. Not yet available:
reading model files, seeding, particle output, connectivity diagnostics.

## Installation

Requirements: Julia ≥ 1.10 (tested with 1.13.3), Python ≥ 3.10 for visualization.

```sh
git clone git@github.com:brankart/enoch.git
cd enoch
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Julia can be installed with juliaup: `curl -fsSL https://install.julialang.org | sh`.

Visualization environment (optional):

```sh
python3 -m venv visualization/.venv
source visualization/.venv/bin/activate
pip install --only-binary=netCDF4 -r visualization/requirements.txt
```

## Usage

```sh
julia bin/enoch.jl help                    # list commands
julia bin/enoch.jl params vortex > my.toml # commented parameter template
julia bin/enoch.jl vortex my.toml          # generate the vortex test case
julia -t auto bin/enoch.jl vortex-check validation/axisymmetric_vortex/check_gaussian.toml
                                           # accuracy of interpolation and advection
```

Use `julia -t auto` (or `-t N`) to advect particles on several threads.

See `validation/axisymmetric_vortex/` for ready-made configurations.

## Tests

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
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
| `src/IO` | NetCDF writers |
| `src/TestCases` | analytic test cases |
| `src/CLI` | command line commands |
| `test/` | unit and integration tests |
| `validation/` | validation cases and configurations |
| `docs/` | documentation (`docs/src`) and decision records (`docs/decisions`) |
| `visualization/` | Python visualization tools |

## Licence

CeCILL v2.1 free software licence: [LICENSE](LICENSE) (English),
[LICENSE-fr.txt](LICENSE-fr.txt) (French).
