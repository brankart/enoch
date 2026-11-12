# Parameter sections shared by every tool that advects particles.

const ADVECTION_SPECS = [
    ParameterSpec("timestepper", String, "rk4"; allowed = TIMESTEPPERS,
                  description = "time integration scheme"),
    ParameterSpec("timestep_s", Float64, 3600.0; units = "s", bounds = (1e-6, 1e10),
                  description = "time step (positive; the sign follows the direction)"),
    ParameterSpec("duration_s", Float64, 864000.0; units = "s", bounds = (0, 1e12),
                  description = "duration of the run (multiple of timestep_s)"),
    ParameterSpec("start_time_s", Float64, 0.0; units = "s",
                  description = "start time, in seconds since the time origin of the fields"),
    ParameterSpec("direction", String, "forward"; allowed = ["forward", "backward"],
                  description = "advection forward or backward in time"),
    ParameterSpec("mode", String, "3d"; allowed = ["3d", "2d"],
                  description = "3d: use w; 2d: horizontal advection at constant depth"),
    ParameterSpec("interpolation", String, "linear"; allowed = ["linear", "cgrid_flux"],
                  description = "spatial interpolation of the velocity: linear (each component from its own " *
                                "C-grid points), or cgrid_flux (flux-preserving C-grid scheme; CROCO and NEMO curvilinear grids)"),
]

const BOUNDARY_SPECS = [
    ParameterSpec("surface", String, "auto"; allowed = SURFACE_OPTIONS,
                  description = "particles crossing the surface: clamp to depth 0, reflect, or auto (reflect if kv > 0, else clamp)"),
    ParameterSpec("coast", String, "reflect"; allowed = COAST_OPTIONS,
                  description = "particles whose step enters a land column: reflected on the coast " *
                                "(specular, in grid index space) or lost"),
    ParameterSpec("bottom", String, "lost"; allowed = BOTTOM_OPTIONS,
                  description = "particles reaching the bottom of the water column: lost or reflected"),
    ParameterSpec("open_boundary", String, "lost"; allowed = LOSS_OPTIONS,
                  description = "particles leaving the domain or entering its outermost row"),
]

const DIFFUSION_SPECS = [
    ParameterSpec("kh_m2_s", Float64, 0.0; units = "m2 s-1", bounds = (0, 1e8),
                  description = "horizontal diffusivity Kh (0 = no horizontal diffusion)"),
    ParameterSpec("kv_m2_s", Float64, 0.0; units = "m2 s-1", bounds = (0, 1e4),
                  description = "vertical diffusivity Kv (0 = no vertical diffusion; 3d mode only)"),
    ParameterSpec("kv_source", String, "constant"; allowed = ["constant", "model"],
                  description = "origin of Kv: constant (kv_m2_s), or model (variable kv_var of the w_files, " *
                                "NEMO curvilinear grids, forward runs; kv_m2_s must then be 0)"),
    ParameterSpec("kv_var", String, "voavt";
                  description = "kv_source = model: vertical diffusivity variable at W points in the w_files"),
    ParameterSpec("kv_mixing_ratio", Float64, 1.0; bounds = (1e-3, 1e6),
                  description = "kv_source = model: c in the mixed-block criterion L²/K̄ ≤ c·timestep_s " *
                                "(blocks of cells mixing faster are mixed instantly: uniform redistribution)"),
    ParameterSpec("seed", Int, 1; bounds = (0, typemax(Int)),
                  description = "seed of the random walk (counter-based, reproducible)"),
    ParameterSpec("same_noise_for_all_members", Bool, false;
                  description = "use the same random increments in every member (else independent)"),
]

"""
    random_walk(section, member, label; diffusivity = nothing) -> RandomWalk or nothing

Sub-grid diffusion from a validated `[diffusion]` section (nothing if
Kh = Kv = 0 with kv_source = "constant"). With kv_source = "model",
`diffusivity` is the `ModelDiffusivity` of the member. The random stream
depends on the seed, the label and, unless `same_noise_for_all_members`,
the member.
"""
function random_walk(section, member, label; diffusivity = nothing)
    noise_member = section["same_noise_for_all_members"] ? 0 : member
    if get(section, "kv_source", "constant") == "model"
        diffusivity === nothing &&
            throw(ArgumentError("kv_source = \"model\" needs the Kv records of the member"))
        return RandomWalk(diffusivity, noise_key(section["seed"], noise_member, label))
    end
    section["kh_m2_s"] == 0 && section["kv_m2_s"] == 0 && return nothing
    return RandomWalk(; kh_m2_s = section["kh_m2_s"], kv_m2_s = section["kv_m2_s"],
                        seed = section["seed"], member = noise_member, label)
end

"""Boundary conditions from a validated `[boundaries]` section."""
boundary_conditions(section) =
    BoundaryConditions(; surface = section["surface"], coast = section["coast"],
                         bottom = section["bottom"], open_boundary = section["open_boundary"])

"""
Keyword arguments of `advect!` from a validated `[advection]` section,
except `duration_s` (given separately by the caller).
"""
advection_kwargs(section) =
    (timestepper = section["timestepper"], timestep_s = section["timestep_s"],
     start_time_s = section["start_time_s"], direction = section["direction"],
     mode = section["mode"])

"""Copy of `specs` with the default of parameter `name` replaced by `value`."""
with_default(specs, name, value) =
    [s.name == name ? ParameterSpec(s.name, s.type, value, s.units, s.description,
                                    s.allowed, s.bounds) : s for s in specs]
