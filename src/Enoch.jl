"""
    Enoch

EnOCH: Ensemble Ocean Connectivity Hub. Lagrangian connectivity from
ensemble ocean model simulations (NEMO, CROCO).
"""
module Enoch

using NCDatasets
using TOML

const ENOCH_VERSION = pkgversion(@__MODULE__)

export read_parameters, validate_parameters, describe_parameters, section_kwargs,
       ParameterError, ParameterSpec, ParameterSchema, REQUIRED, register_schema!,
       RegularLonLatCGrid,
       AxisymmetricVortex, SolidBodyRotation, GaussianVortex,
       velocity, speed, rotation_period, analytic_position,
       generate_vortex,
       Particles, status_counts, NOT_RELEASED, ACTIVE, LOST_COAST, LOST_BOTTOM,
       LOST_OPEN_BOUNDARY,
       ArrayRecords, ConstantRecords, FieldWindow, GriddedVelocity, AnalyticVelocity,
       velocity_at,
       advect!, BoundaryConditions, run_vortex_check

include("Utils/constants.jl")

include("Parameters/parameter_specs.jl")
include("Parameters/read_parameters.jl")

include("Geometry/spherical.jl")

include("Grids/regular_lonlat_cgrid.jl")

include("Particles/particles.jl")

include("Fields/record_sources.jl")
include("Fields/field_window.jl")
include("Fields/velocity_fields.jl")

include("Interpolation/index_search.jl")
include("Interpolation/linear.jl")

include("Advection/coordinates.jl")
include("Advection/timesteppers.jl")
include("Advection/boundaries.jl")
include("Advection/advect.jl")
include("Advection/advection_parameters.jl")

include("IO/nemo_writer.jl")

include("TestCases/axisymmetric_vortex.jl")
include("TestCases/vortex_parameters.jl")
include("TestCases/generate_vortex.jl")
include("TestCases/vortex_check.jl")

include("CLI/cli.jl")

end # module
