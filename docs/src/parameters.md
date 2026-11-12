# User parameters

Every command reads one TOML file. Its content is described by a *parameter
schema* (`src/Parameters/parameter_specs.jl`): ordered sections, and for each
parameter its type, default, units, allowed values, bounds and description.

- Reference of every parameter file (structure, all parameters, defaults,
  constraints): [parameter_files.md](parameter_files.md).
- Print a commented template with all defaults:
  `julia bin/enoch.jl params <schema>` (e.g. `vortex`).
- Missing parameters take their defaults; missing *required* parameters,
  unknown sections or names (typos), wrong types, values outside bounds or not
  in the allowed list are all reported together, before any computation.
- Integers are accepted for real parameters; reals are **not** accepted for
  integer parameters; booleans are never accepted as numbers.
- Units are part of parameter names (`_deg`, `_m`, `_s`, `_m_s`).
- Relative paths are interpreted from the current working directory.

In Julia, validated sections are passed to keyword constructors (Oceananigans
style): `RegularLonLatCGrid(; section_kwargs(params, "grid")...)`.

## Adding a parameter or an option

1. Add a `ParameterSpec` to the schema (for the vortex:
   `src/TestCases/vortex_parameters.jl`), with units and description.
2. Use it in the code; a new named option (e.g. a new vortex profile) is a new
   method dispatched on `Val{:name}` (see `vortex_profile`).
3. Add a test, and document equations and units in `docs/src`.

## Adding a command

Write `command_<name>(args) -> exit code` in `src/CLI/cli.jl`, register it in
`COMMANDS`, create and `register_schema!` its parameter schema.
