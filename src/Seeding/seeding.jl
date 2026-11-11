# Seeding: build initial particle sets by named methods and write them as a
# standard particle file (src/IO/particle_file.jl), read by `enoch advect`.
#
# A method is a function `seed_particles(::Val{:name}, params, rng; grid)`
# returning a NamedTuple (lon, lat, depth, release_time, source) of vectors;
# `grid` is the model grid (or nothing if no grid file is given).
# To add a method: write it in a new file of src/Seeding, add its name to
# SEEDING_METHODS, and its parameter section (if any) to SEED_SCHEMA.

const SEEDING_METHODS = ("gaussian", "uniform", "points", "csv")

seed_particles(name::AbstractString, params, rng; grid = nothing) =
    seed_particles(Val(Symbol(name)), params, rng; grid)

const SEED_SCHEMA = ParameterSchema(
    "seed",
    "Create the initial particle set of one label (standard particle file).",
    [
        "seeding" => [
            ParameterSpec("method", String, "gaussian"; allowed = SEEDING_METHODS,
                          description = "seeding method (its parameters are in the section of the same name)"),
            ParameterSpec("label", String, "release";
                          description = "label of this particle set"),
            ParameterSpec("output_file", String, "particles_{label}.nc";
                          description = "particle file to write; {label} is replaced by the label"),
            ParameterSpec("time_origin", String, "2000-01-01 00:00:00";
                          description = "release times are in seconds since this date (must match the velocity files)"),
            ParameterSpec("grid_file", String, "";
                          description = "mesh_mask of the model grid (required by gaussian: resampling on land)"),
            ParameterSpec("grid_type", String, "regular_lonlat"; allowed = GRID_TYPES,
                          description = "type of model grid"),
            ParameterSpec("vertical_file", String, "";
                          description = "croco only: file with the s-coordinate parameters (e.g. an output file); " *
                                        "uniform with depth_reference = \"free_surface\": also its zeta records"),
            ParameterSpec("rng_seed", Int, 1; bounds = (0, typemax(Int)),
                          description = "seed of the random number generator (Xoshiro)"),
            ParameterSpec("overwrite", Bool, false; description = "overwrite an existing file"),
        ],
        "gaussian" => GAUSSIAN_SPECS,
        "uniform" => UNIFORM_SPECS,
        "points" => POINTS_SPECS,
        "csv" => CSV_SPECS,
    ];
    checks = [
        p -> occursin(r"^[A-Za-z0-9_.-]+$", p["seeding"]["label"]) ? nothing :
             "[seeding] label may only contain letters, digits, '_', '.', '-'",
    ],
)

register_schema!(SEED_SCHEMA)

"""
    run_seeding(params; verbose = true) -> path

Seed particles as described by validated `seed` parameters and write the
particle file.
"""
function run_seeding(params; verbose = true)
    s = params["seeding"]
    rng = Random.Xoshiro(s["rng_seed"])
    grid = isempty(s["grid_file"]) ? nothing :
           read_grid(s["grid_file"]; grid_type = s["grid_type"], vertical_file = s["vertical_file"])
    particles = seed_particles(s["method"], params, rng; grid)
    # Depths are positive downward from z = 0 (mean sea level). On CROCO grids
    # the free surface can be above z = 0: depth < 0 is then in the water
    # (seeding relative to the free surface, method "uniform").
    grid isa CrocoGrid || all(d -> d >= 0, particles.depth) ||
        throw(ArgumentError("seeded depths must be ≥ 0"))
    path = replace(s["output_file"], "{label}" => s["label"])
    attributes = Dict{String, Any}("label" => s["label"], "seeding_method" => s["method"],
                                   "source" => "Enoch.jl v$(ENOCH_VERSION), enoch seed")
    for section in ("seeding", s["method"]), (name, value) in get(params, section, Dict())
        attributes["$(section).$(name)"] = value isa AbstractVector ? string(value) : value
    end
    write_particle_file(path, particles; label = s["label"], time_origin = s["time_origin"],
                        attributes, overwrite = s["overwrite"])
    verbose && println("seeded $(length(particles.lon)) particles (label '$(s["label"])', ",
                       "method $(s["method"])), wrote $path")
    return path
end
