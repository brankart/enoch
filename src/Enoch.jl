"""
    Enoch

EnOCH: Ensemble Ocean Connectivity Hub. Lagrangian connectivity from
ensemble ocean model simulations (NEMO, CROCO).
"""
module Enoch

using NCDatasets
using Random
using TOML

const ENOCH_VERSION = pkgversion(@__MODULE__)

export read_parameters, validate_parameters, describe_parameters, section_kwargs,
       ParameterError, ParameterSpec, ParameterSchema, REQUIRED, register_schema!,
       RegularLonLatCGrid, CurvilinearCGrid, CrocoGrid,
       AxisymmetricVortex, SolidBodyRotation, GaussianVortex,
       velocity, speed, rotation_period, analytic_position,
       generate_vortex,
       Particles, status_counts, NOT_RELEASED, ACTIVE, LOST_COAST, LOST_BOTTOM,
       LOST_OPEN_BOUNDARY, COMPLETED,
       ArrayRecords, ConstantRecords, FieldWindow, GriddedVelocity, AnalyticVelocity,
       velocity_at,
       advect!, BoundaryConditions, RandomWalk, run_vortex_check,
       run_seeding, run_advection, run_connectivity, run_entropy, read_particle_file, read_grid

include("Utils/constants.jl")

include("Parameters/parameter_specs.jl")
include("Parameters/read_parameters.jl")

include("Geometry/spherical.jl")

include("Grids/regular_lonlat_cgrid.jl")
include("Grids/curvilinear_cgrid.jl")
include("Grids/rotated_lonlat.jl")
include("Grids/croco_grid.jl")

"""Grid types supported by the advection."""
const CGrid = Union{RegularLonLatCGrid, CurvilinearCGrid, CrocoGrid}

include("Particles/particles.jl")

include("Fields/record_sources.jl")
include("Fields/field_window.jl")
include("Fields/velocity_fields.jl")
include("Fields/tracer_sampler.jl")
include("Fields/croco_velocity.jl")
include("Fields/croco_flux_velocity.jl")
include("Fields/nemo_flux_velocity.jl")

include("Interpolation/index_search.jl")
include("Interpolation/linear.jl")
include("Interpolation/masked.jl")

include("Architectures/devices.jl")

include("Advection/coordinates.jl")
include("Advection/timesteppers.jl")
include("Advection/boundaries.jl")
include("Advection/croco_boundaries.jl")
include("Advection/random_numbers.jl")
include("Advection/diffusion.jl")
include("Advection/model_diffusivity.jl")
include("Advection/release_schedule.jl")
include("Advection/advect.jl")
include("Advection/advection_parameters.jl")

include("IO/nemo_writer.jl")
include("IO/particle_file.jl")
include("IO/trajectory_writer.jl")
include("IO/netcdf_records.jl")
include("IO/grid_reader.jl")

include("Seeding/release_times.jl")
include("Seeding/gaussian.jl")
include("Seeding/uniform.jl")
include("Seeding/points.jl")
include("Seeding/seeding.jl")

include("TestCases/axisymmetric_vortex.jl")
include("TestCases/vortex_parameters.jl")
include("TestCases/generate_vortex.jl")
include("TestCases/vortex_check.jl")

include("Connectivity/cells.jl")
include("Connectivity/counts.jl")
include("Connectivity/conditions.jl")
include("Connectivity/destinations.jl")
include("Diagnostics/uniformity.jl")
include("Diagnostics/entropy.jl")

include("Run/advect_run.jl")
include("Run/connectivity_run.jl")
include("Run/entropy_run.jl")

include("CLI/cli.jl")

end # module
