using Test
using Enoch

@testset "Enoch" begin
    include("test_parameters.jl")
    include("test_spherical.jl")
    include("test_grid.jl")
    include("test_vortex.jl")
    include("test_vortex_files.jl")
    include("test_particles_fields.jl")
    include("test_interpolation.jl")
    include("test_advection.jl")
    include("test_seeding.jl")
    include("test_advect_run.jl")
    include("test_diffusion.jl")
    include("test_tracers.jl")
    include("test_curvilinear.jl")
    include("test_croco.jl")
    include("test_nemo_flux.jl")
    include("test_model_kv.jl")
    include("test_devices.jl")
    include("test_connectivity.jl")
    include("test_conditions.jl")
    include("test_entropy.jl")
end
