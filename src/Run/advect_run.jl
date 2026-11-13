# `enoch advect`: advect the particle sets of all labels for every ensemble
# member, and write one CF trajectory file per (label, member[, part]).
#
# Organisation (PROJECT.md):
# - the grid is read once; for each member the velocity files are opened
#   (paths: patterns where {member} is replaced, '*' allowed in file names,
#   and {timetag} replaced in turn by each tag of [input] time_tags, which
#   gives the order of the files in time);
# - labels are run sequentially with the same velocity of the member;
# - the same particle file of a label is used for all members;
# - a member can be selected (`--member M`) so that one process per member
#   can be launched; particles of a label can be split into N contiguous
#   parts (`--part K/N`), each written to its own file.
# Velocity records are read progressively during the run (load =
# "progressive", default) or all in memory at the start (load = "all").
# Observations: every output_interval_s from the release of each particle,
# during the tracking duration ([advection] tracking_duration_s; 0 = until
# the end of the run). Each (label, member, part) runs from the first
# release of its particles to the end of their tracking, within the run
# [start_time_s, start_time_s ± duration_s], on the same time-step clock.

# File patterns of a run that may hold {member} and {timetag}.
file_patterns(p) = [p["input"]["u_files"], p["input"]["v_files"], p["input"]["w_files"],
                    p["tracers"]["files"]...]

function check_time_tags(p)
    tags, patterns = p["input"]["time_tags"], file_patterns(p)
    uses = any(occursin("{timetag}", f) for f in patterns)
    uses && isempty(tags) && return "a file pattern contains {timetag} but [input] time_tags is empty"
    !uses && !isempty(tags) && return "[input] time_tags is given but no file pattern contains {timetag}"
    any(isempty, tags) && return "[input] time_tags contains an empty tag"
    allunique(tags) || return "[input] time_tags contains duplicate tags"
    return nothing
end

const ADVECT_SCHEMA = ParameterSchema(
    "advect",
    "Advect labelled particle sets in the velocity fields of each ensemble member.",
    [
        "input" => [
            ParameterSpec("grid_file", String, REQUIRED;
                          description = "mesh_mask file of the model grid"),
            ParameterSpec("grid_type", String, "regular_lonlat"; allowed = GRID_TYPES,
                          description = "type of model grid"),
            ParameterSpec("earth_radius_m", Float64, DEFAULT_EARTH_RADIUS_M; units = "m",
                          bounds = (1, 1e8), description = "radius of the sphere (default: NEMO value)"),
            ParameterSpec("u_files", String, REQUIRED;
                          description = "u files: path pattern with optional {member}, {timetag} and '*' in the file name"),
            ParameterSpec("v_files", String, REQUIRED; description = "v files (same rules)"),
            ParameterSpec("w_files", String, REQUIRED;
                          description = "w files (same rules); croco: files holding omega and zeta"),
            ParameterSpec("time_tags", Vector{String}, String[];
                          description = "tags replacing {timetag} in the file patterns, in time order " *
                                        "(e.g. [\"2017\", \"2018\"]): one file sequence per tag, joined in this order"),
            ParameterSpec("u_var", String, "uo"; description = "name of the eastward velocity variable"),
            ParameterSpec("v_var", String, "vo"; description = "name of the northward velocity variable"),
            ParameterSpec("w_var", String, "wo";
                          description = "name of the upward velocity variable (croco: omega, velocity through s-surfaces)"),
            ParameterSpec("time_var", String, "time_counter"; description = "name of the time variable"),
            ParameterSpec("zeta_var", String, "zeta";
                          description = "croco only: free-surface variable (in the w_files)"),
            ParameterSpec("vertical_file", String, "";
                          description = "croco only: file with the s-coordinate parameters (default: first w file of the first member)"),
            ParameterSpec("load", String, "progressive"; allowed = ["all", "progressive"],
                          description = "read velocity and tracer records progressively in time, or all at start"),
            ParameterSpec("storage", String, "float64"; allowed = ["float64", "float32"],
                          description = "floating-point type of the records held in memory (float32: half the memory; " *
                                        "exact for float32 files, computations stay float64)"),
            ParameterSpec("prefetch", Bool, true;
                          description = "read the next records in the background during the advection " *
                                        "(only when Julia has an interactive thread: julia -t N,1)"),
        ],
        "ensemble" => [
            ParameterSpec("members", Vector{Int}, [1]; bounds = (0, 10^9),
                          description = "ensemble member numbers"),
            ParameterSpec("member_digits", Int, 0; bounds = (0, 9),
                          description = "zero-padding of {member} in file names (0 = none)"),
        ],
        "particles" => [
            ParameterSpec("labels", Vector{String}, ["release"];
                          description = "labels of the particle sets, run sequentially"),
            ParameterSpec("files", String, "particles_{label}.nc";
                          description = "particle file pattern; {label} is replaced by each label"),
        ],
        "advection" => [ADVECTION_SPECS;
                        ParameterSpec("tracking_duration_s", Float64, 0.0; units = "s", bounds = (0, 1e12),
                                      description = "tracking duration of every particle from its release " *
                                                    "(multiple of output_interval_s; the particle is then " *
                                                    "'completed'); 0 = until the end of the run")],
        "boundaries" => BOUNDARY_SPECS,
        "diffusion" => DIFFUSION_SPECS,
        "tracers" => [
            ParameterSpec("names", Vector{String}, String[];
                          description = "tracer variables sampled at the particle positions at output times"),
            ParameterSpec("files", Vector{String}, String[];
                          description = "file pattern of each tracer (same rules as u_files)"),
            ParameterSpec("locations", Vector{String}, String[];
                          description = "grid location of each tracer: \"t\" (T points) or \"w\" (W points, " *
                                        "e.g. vertical diffusivity; z-level grids); empty = all \"t\""),
            ParameterSpec("interpolation", String, "masked_linear"; allowed = ["masked_linear"],
                          description = "interpolation of tracers (ocean points only)"),
        ],
        "compute" => [
            ParameterSpec("device", String, "cpu"; allowed = collect(DEVICE_NAMES),
                          description = "where particles are advected: cpu (threads), cuda or amdgpu (GPU, " *
                                        "see docs/src/gpu.md); for tests: serial (GPU code path on one CPU thread), " *
                                        "ka_cpu (GPU kernels on the CPU backend of KernelAbstractions)"),
        ],
        "output" => [
            ParameterSpec("directory", String, "output"; description = "output directory"),
            ParameterSpec("prefix", String, "traj"; description = "prefix of trajectory file names"),
            ParameterSpec("output_interval_s", Float64, 86400.0; units = "s", bounds = (1e-6, 1e12),
                          description = "interval between outputs (multiple of timestep_s, divides duration_s)"),
            ParameterSpec("precision", String, "float64"; allowed = ["float64", "float32"],
                          description = "floating-point type of the positions in the output"),
            ParameterSpec("deflate_level", Int, 0; bounds = (0, 9),
                          description = "NetCDF compression level (0 = none)"),
            ParameterSpec("overwrite", Bool, false; description = "overwrite existing output files"),
            ParameterSpec("progress_interval_s", Float64, 60.0; units = "s", bounds = (0, 1e9),
                          description = "wall-clock interval between progress lines during a run (0 = none)"),
        ],
    ];
    checks = [
        p -> isempty(p["ensemble"]["members"]) ? "[ensemble] members is empty" : nothing,
        p -> isempty(p["particles"]["labels"]) ? "[particles] labels is empty" : nothing,
        p -> length(p["tracers"]["names"]) == length(p["tracers"]["files"]) ? nothing :
             "[tracers] names and files must have the same length",
        p -> isempty(p["tracers"]["locations"]) ||
             length(p["tracers"]["locations"]) == length(p["tracers"]["names"]) ? nothing :
             "[tracers] locations must be empty or have the length of names",
        p -> all(in(("t", "w")), p["tracers"]["locations"]) ? nothing :
             "[tracers] locations must be \"t\" or \"w\"",
        p -> p["input"]["grid_type"] == "croco" && "w" in p["tracers"]["locations"] ?
             "[tracers] locations = \"w\" is not implemented on CROCO grids" : nothing,
        p -> all(l -> occursin(r"^[A-Za-z0-9_.-]+$", l), p["particles"]["labels"]) ? nothing :
             "[particles] labels may only contain letters, digits, '_', '.', '-'",
        p -> occursin(r"^[A-Za-z0-9_.-]+$", p["output"]["prefix"]) ? nothing :
             "[output] prefix may only contain letters, digits, '_', '.', '-'",
        check_time_tags,
        p -> p["diffusion"]["kv_source"] == "model" && p["diffusion"]["kv_m2_s"] != 0 ?
             "[diffusion] kv_m2_s must be 0 with kv_source = \"model\" (Kv is read from the w_files)" : nothing,
        p -> p["diffusion"]["kv_source"] == "model" && p["input"]["grid_type"] != "curvilinear" ?
             "[diffusion] kv_source = \"model\" is implemented for NEMO curvilinear grids only" : nothing,
        p -> p["diffusion"]["kv_source"] == "model" && p["advection"]["direction"] != "forward" ?
             "[diffusion] kv_source = \"model\" is implemented for forward runs only" : nothing,
    ],
)

register_schema!(ADVECT_SCHEMA)

member_string(member, digits) = digits == 0 ? string(member) : lpad(member, digits, '0')

"""
    member_files(pattern, member, digits, time_tags = String[]) -> Vector{String}

Files of one member: `{member}` is replaced by the member number (zero-padded
to `digits`). If the pattern contains `{timetag}`, it is replaced in turn by
each tag of `time_tags`, and the files of each tag (one file, or several
with `*`, in name order) are joined in the order of the tags. A pattern
without `{timetag}` gives one sequence in name order.
"""
function member_files(pattern, member, digits, time_tags = String[])
    pattern = replace(pattern, "{member}" => member_string(member, digits))
    occursin("{timetag}", pattern) || return expand_file_pattern(pattern)
    isempty(time_tags) && throw(ArgumentError("$pattern contains {timetag} but no time tag is given"))
    files = reduce(vcat, [expand_file_pattern(replace(pattern, "{timetag}" => t)) for t in time_tags])
    allunique(files) || throw(ArgumentError("$pattern: the time tags give the same file more than once"))
    return files
end

"""Files of one member for a file pattern of the `advect` parameters."""
run_files(params, pattern, member) =
    member_files(pattern, member, params["ensemble"]["member_digits"], params["input"]["time_tags"])

"""
    member_velocity(params, grid, member) -> GriddedVelocity

Velocity of one ensemble member, with the time window sized for the time step.
"""
function member_velocity(params, grid::CrocoGrid, member)
    inp = params["input"]
    files(key) = run_files(params, inp[key], member)
    sources = [NetCDFRecords(files("u_files"), inp["u_var"]; time_var = inp["time_var"]),
               NetCDFRecords(files("v_files"), inp["v_var"]; time_var = inp["time_var"]),
               NetCDFRecords(files("w_files"), inp["w_var"]; time_var = inp["time_var"]),
               NetCDFRecords(files("w_files"), inp["zeta_var"]; time_var = inp["time_var"])]
    origins = unique(s.time_origin for s in sources)
    length(origins) == 1 ||
        throw(ArgumentError("velocity files of member $member have different time origins: $origins"))
    all(record_times(s) == record_times(sources[1]) for s in sources) ||
        throw(ArgumentError("velocity files of member $member have different time records"))
    times = record_times(sources[1])
    eltype, prefetch = storage_type(inp), uses_prefetch(inp)
    inp["load"] == "all" && (sources = map(s -> load_all_records(s; eltype), sources))
    nslots = required_slots(times, params["advection"]["timestep_s"]) + prefetch
    velocity = croco_velocity(grid, sources...; nslots, interpolation = params["advection"]["interpolation"],
                             eltype, prefetch)
    return velocity, origins[1]
end

"""Grid of an `advect` run (CROCO: s-coordinate parameters from `vertical_file`)."""
function run_grid(params)
    inp = params["input"]
    vertical_file = inp["vertical_file"]
    if inp["grid_type"] == "croco" && isempty(vertical_file)
        m = first(params["ensemble"]["members"])
        vertical_file = first(run_files(params, inp["w_files"], m))
    end
    return read_grid(inp["grid_file"]; grid_type = inp["grid_type"],
                     earth_radius_m = inp["earth_radius_m"], vertical_file)
end

function member_velocity(params, grid, member)
    inp = params["input"]
    sources = map((("u_files", "u_var"), ("v_files", "v_var"), ("w_files", "w_var"))) do (f, v)
        NetCDFRecords(run_files(params, inp[f], member), inp[v]; time_var = inp["time_var"])
    end
    origins = unique(s.time_origin for s in sources)
    length(origins) == 1 ||
        throw(ArgumentError("u, v, w files of member $member have different time origins: $origins"))
    all(record_times(s) == record_times(sources[1]) for s in sources) ||
        throw(ArgumentError("u, v, w files of member $member have different time records"))
    times = record_times(sources[1])
    eltype, prefetch = storage_type(inp), uses_prefetch(inp)
    inp["load"] == "all" && (sources = map(s -> load_all_records(s; eltype), sources))
    nslots = required_slots(times, params["advection"]["timestep_s"]) + prefetch
    interpolation = params["advection"]["interpolation"]
    if interpolation == "cgrid_flux" && grid isa CurvilinearCGrid
        e3t, e3u, e3v = read_vertical_scale_factors(inp["grid_file"])
        velocity = NemoFluxVelocity(grid, sources...; e3t, e3u, e3v, nslots, eltype, prefetch)
    else
        velocity = GriddedVelocity(grid, sources...; nslots, interpolation, eltype, prefetch)
    end
    return velocity, origins[1]
end

"""
    member_diffusivity(params, grid, member) -> ModelDiffusivity or nothing

Kv records of one member (`[diffusion] kv_source = "model"`): variable
`kv_var` of the w_files, with the same time records as the velocity.
"""
function member_diffusivity(params, grid, member)
    dif, inp = params["diffusion"], params["input"]
    dif["kv_source"] == "model" || return nothing
    grid isa CurvilinearCGrid ||
        throw(ArgumentError("kv_source = \"model\" is implemented for NEMO curvilinear grids only"))
    files = run_files(params, inp["w_files"], member)
    source = NetCDFRecords(files, dif["kv_var"]; time_var = inp["time_var"])
    w = NetCDFRecords(files, inp["w_var"]; time_var = inp["time_var"])
    record_times(source) == record_times(w) ||
        throw(ArgumentError("$(dif["kv_var"]) and $(inp["w_var"]) of member $member have different time records"))
    times = record_times(source)
    eltype, prefetch = storage_type(inp), uses_prefetch(inp)
    inp["load"] == "all" && (source = load_all_records(source; eltype))
    nslots = required_slots(times, params["advection"]["timestep_s"]) + prefetch
    e3t, _, _ = read_vertical_scale_factors(inp["grid_file"])
    e3w = NCDataset(inp["grid_file"]) do ds
        haskey(ds, "e3w_0") ? Float64.(ds["e3w_0"].var[:, :, :, 1]) : nothing
    end
    return ModelDiffusivity(grid, source, e3t, e3w; kh_m2_s = dif["kh_m2_s"], mixing_ratio = dif["kv_mixing_ratio"],
                            nslots, eltype, prefetch)
end

"""
    member_tracers(params, grid, member, origin) -> TracerSampler

Tracer fields of one member (same time origin as the velocity).
"""
function member_tracers(params, grid, member, origin)
    tr, inp = params["tracers"], params["input"]
    locations = isempty(tr["locations"]) ? fill("t", length(tr["names"])) : tr["locations"]
    sources = map(zip(tr["names"], tr["files"], locations)) do (name, pattern, location)
        files = run_files(params, pattern, member)
        isempty(files) || check_tracer_location(first(files), name, location)
        s = NetCDFRecords(files, name; time_var = inp["time_var"])
        s.time_origin == origin ||
            throw(ArgumentError("tracer $name: time origin \"$(s.time_origin)\" differs from velocity \"$origin\""))
        s
    end
    attributes = [merge(s.attributes, Dict{String, Any}("enoch_grid_location" => uppercase(l)))
                  for (s, l) in zip(sources, locations)]
    eltype = storage_type(inp)
    inp["load"] == "all" && (sources = map(s -> load_all_records(s; eltype), sources))
    return TracerSampler(grid, tr["names"], sources; attributes, locations = Symbol.(locations),
                         eltype, prefetch = uses_prefetch(inp))
end

# NEMO names the vertical dimension of its output by grid location (deptht,
# depthu, depthv, depthw): a tracer whose vertical dimension names the other
# location than [tracers] locations is refused, since T and W levels differ
# by half a cell.
function check_tracer_location(path, name, location)
    vdim = NCDataset(path) do ds
        haskey(ds, name) || return ""
        dims = dimnames(ds[name])
        return length(dims) == 4 ? lowercase(dims[3]) : ""
    end
    wrong = location == "t" ? startswith(vdim, "depthw") : startswith(vdim, "deptht")
    wrong && throw(ArgumentError("tracer $name: vertical dimension '$vdim' in $path, but [tracers] " *
                                 "location is \"$location\" (set \"$(location == "t" ? "w" : "t")\")"))
    return nothing
end

"""Storage type of the records from `[input] storage`."""
storage_type(inp) = inp["storage"] == "float32" ? Float32 : Float64

"""
Whether records are read in the background: `[input] prefetch` and an
interactive Julia thread to run the reading (`julia -t N,1`). Without it,
the reading would take a thread from the particle loop, so it is not used.
"""
uses_prefetch(inp) = inp["prefetch"] && Threads.nthreads(:interactive) > 0

"""
    part_range(n, part, nparts) -> UnitRange

Contiguous range of the `part`-th of `nparts` near-equal parts of 1:n.
"""
function part_range(n, part, nparts)
    1 <= part <= nparts || throw(ArgumentError("part $part not in 1:$nparts"))
    return (div((part - 1) * n, nparts) + 1):div(part * n, nparts)
end

function output_path(params, label, member, part, nparts)
    out = params["output"]
    name = "$(out["prefix"])_$(label)_m$(member_string(member, params["ensemble"]["member_digits"]))"
    nparts > 1 && (name *= "_p$(part)of$(nparts)")
    return joinpath(out["directory"], name * ".nc")
end

"""
    output_layout(params) -> (every, nobs, max_age_s)

Time steps between observations, observations per particle, and tracking
duration [s] (Inf: until the end of the run, whose duration
output_interval_s must then divide).
"""
function output_layout(params)
    adv, out = params["advection"], params["output"]
    interval = out["output_interval_s"]
    every = round(Int, interval / adv["timestep_s"])
    every >= 1 && abs(every * adv["timestep_s"] - interval) <= 1e-9 * interval ||
        throw(ArgumentError("output_interval_s must be a multiple of timestep_s"))
    tracking = adv["tracking_duration_s"]
    if tracking == 0
        nsteps = round(Int, adv["duration_s"] / adv["timestep_s"])
        nsteps % every == 0 ||
            throw(ArgumentError("output_interval_s must divide duration_s (or set tracking_duration_s)"))
        return every, nsteps ÷ every + 1, Inf
    end
    k = round(Int, tracking / interval)
    k >= 1 && abs(k * interval - tracking) <= 1e-9 * tracking ||
        throw(ArgumentError("tracking_duration_s must be a multiple of output_interval_s"))
    return every, k + 1, Float64(tracking)
end

"""
    run_steps(schedule, nsteps) -> (n_first, n_last) or nothing

Steps of the run clock (0:nsteps) to advect a particle set: from its first
release to the end of tracking of its last release, within the run;
`nothing` if no particle is released during the run.
"""
function run_steps(s::ReleaseSchedule, nsteps)
    released = filter(<=(nsteps), s.step)
    isempty(released) && return nothing
    n_first = max(minimum(released), 0)     # releases before the start: rejected by advect!
    last = maximum(released)
    n_last = s.max_age_steps == typemax(Int) || last > nsteps - s.max_age_steps ? nsteps :
             max(last + s.max_age_steps, n_first)
    return n_first, n_last
end

# Distribution of the work over the tasks of one parallel launch (e.g. the
# Slurm tasks of one `srun`): the work units are the (member, part) pairs,
# member-major (m1 p1, m1 p2, ..., m2 p1, ...); task k of N (1-based) takes
# units k, k + N, k + 2N, ... (round robin). Units are independent: the
# result of a unit does not depend on the task that runs it.

"""(member, part) work units of `members` split into `nparts` parts each, member-major."""
work_units(members, nparts) = [(m, k) for m in members for k in 1:nparts]

"""
    task_units(units, task, ntasks) -> units[task:ntasks:end]

Work units of task `task` (1-based) of `ntasks` (round robin).
"""
function task_units(units, task, ntasks)
    ntasks >= 1 && 1 <= task <= ntasks ||
        throw(ArgumentError("task $task not in 1:$ntasks"))
    return units[task:ntasks:end]
end

"""
    slurm_task(env = ENV) -> (task, ntasks)

Task number (1-based) and number of tasks of a Slurm step, from
SLURM_PROCID (0-based) and SLURM_NTASKS.
"""
function slurm_task(env = ENV)
    procid = tryparse(Int, get(env, "SLURM_PROCID", ""))
    ntasks = tryparse(Int, get(env, "SLURM_NTASKS", ""))
    (procid === nothing || ntasks === nothing) &&
        throw(ArgumentError("--distribute needs SLURM_PROCID and SLURM_NTASKS (run it with srun), " *
                            "or give the task explicitly with --task K/N"))
    return procid + 1, ntasks
end

"""
    run_advection(params; members = nothing, part = 1, nparts = 1, task = nothing,
                  verbose = true) -> Vector{String}

Run `enoch advect` for the given members (default: all `[ensemble] members`).
Without `task`: part `part` of `nparts` of every member. With
`task = (k, N)`: the work units (member, part), each member split into
`nparts` parts, are distributed over N tasks and this call runs those of
task k (see `task_units`); `part` must then be 1.
Returns the trajectory files written.
"""
function run_advection(params; members = nothing, part = 1, nparts = 1, task = nothing,
                       verbose = true)
    inp, adv = params["input"], params["advection"]
    members = members === nothing ? params["ensemble"]["members"] : members
    for m in members
        m in params["ensemble"]["members"] ||
            throw(ArgumentError("member $m is not in [ensemble] members"))
    end
    nparts >= 1 || throw(ArgumentError("the number of parts must be ≥ 1"))
    if task === nothing
        part_range(1, part, nparts)                         # checks 1 ≤ part ≤ nparts
        units = [(m, part) for m in members]
    else
        part == 1 || throw(ArgumentError("a single part (--part) cannot be combined with " *
                                         "distributed tasks (use --parts N)"))
        all_units = work_units(members, nparts)
        units = task_units(all_units, task...)
        if verbose
            println("task $(task[1])/$(task[2]): ", isempty(units) ? "no work unit" :
                    join(("member $m" * (nparts > 1 ? " part $k/$nparts" : "") for (m, k) in units), ", "),
                    " ($(length(all_units)) units for $(task[2]) tasks)")
            flush(stdout)
        end
        isempty(units) && return String[]
    end
    device = device_from_name(params["compute"]["device"])
    # invokelatest: a GPU extension may just have been loaded.
    return Base.invokelatest(advect_units, params, units, nparts, device, verbose)
end

# Advection of the work units (member, part) of one process on `device`.
function advect_units(params, units, nparts, device, verbose)
    inp, adv = params["input"], params["advection"]
    every, nobs, max_age_s = output_layout(params)
    grid = run_grid(params)
    bc = boundary_conditions(params["boundaries"])
    if (params["diffusion"]["kv_m2_s"] > 0 || params["diffusion"]["kv_source"] == "model") &&
       params["boundaries"]["surface"] == "clamp"
        @warn "vertical diffusion with surface = \"clamp\": particles accumulate at the surface " *
              "(the well-mixed condition requires surface = \"reflect\")"
    end
    attributes = Dict{String, Any}("source" => "Enoch.jl v$(ENOCH_VERSION), enoch advect")
    for section in ("input", "advection", "boundaries", "diffusion", "tracers", "compute", "output"),
        (k, v) in params[section]
        attributes["$(section).$(k)"] = v isa AbstractVector ? join(v, ", ") : v
    end

    paths = String[]
    for member in unique(first.(units))
        prepare_s = @elapsed begin
            velocity, origin = member_velocity(params, grid, member)
            tracers = member_tracers(params, grid, member, origin)
            diffusivity = member_diffusivity(params, grid, member)
        end
        verbose && (println("member $member: input fields prepared in $(seconds_string(prepare_s)) ",
                            "(load = \"$(inp["load"])\", storage = \"$(inp["storage"])\", background reading ",
                            uses_prefetch(inp) ? "on" : "off", ")"); flush(stdout))
        try
            for part in (k for (m, k) in units if m == member), label in params["particles"]["labels"]
                name = "member $member" * (nparts > 1 ? ", part $part/$nparts" : "") * ", label $label"
                seed = read_particle_file(replace(params["particles"]["files"], "{label}" => label))
                seed_origin = parse_time_units(seed.time_units)
                seed_origin == (1.0, origin) ||
                    throw(ArgumentError("label $label: release times in \"$(seed.time_units)\", " *
                                        "velocity times in seconds since \"$origin\""))
                range = part_range(length(seed.id), part, nparts)
                # CROCO: depth from z = 0, negative above it (free surface above mean sea level).
                particles = Particles(seed.lon[range], seed.lat[range], seed.depth[range];
                                      min_depth = grid isa CrocoGrid ? -Inf : 0.0,
                                      release_time = seed.release_time[range], id = seed.id[range])
                path = output_path(params, label, member, part, nparts)
                meta = merge(attributes, Dict{String, Any}("label" => label, "member" => member,
                                                           "part" => "$part/$nparts"))
                sign = adv["direction"] == "forward" ? 1 : -1
                dt = sign * adv["timestep_s"]
                writer = open_trajectory_file(path, particles, nobs; source = seed.source[range],
                                              obs_interval_s = every * dt,
                                              time_units = "seconds since $origin",
                                              precision = params["output"]["precision"],
                                              deflate_level = params["output"]["deflate_level"],
                                              attributes = meta, overwrite = params["output"]["overwrite"],
                                              tracers = [n => a for (n, a) in zip(tracers.names, tracers.attributes)])
                # Clock of the run: t_n = start_time_s + n dt, n = 0..nsteps; this
                # part runs over steps n_first..n_last of it.
                schedule = ReleaseSchedule(particles, adv["start_time_s"], dt; max_age_s)
                nsteps = round(Int, adv["duration_s"] / adv["timestep_s"])
                steps = run_steps(schedule, nsteps)
                n_first, n_last = steps === nothing ? (nsteps, nsteps) : steps
                timer = RunTimer(velocity, tracers)
                progress_s = params["output"]["progress_interval_s"]
                t_last = adv["start_time_s"] + n_last * dt
                last_obs = (nobs - 1) * every
                done = Ref(0)                       # particles 1..done have all their observations
                function output(p, t, nloc)
                    n = n_first + nloc
                    timer.output_s += @elapsed begin
                        groups = output_groups(schedule, n, every, nobs)
                        if ntracers(tracers) == 0
                            for (indices, k) in groups
                                record!(writer, p, t, indices, k)
                            end
                        elseif !isempty(groups)
                            # One sampling of all the particles written at this step
                            # (one threaded loop per tracer, not per group: with
                            # releases spread over the tracking duration there are
                            # thousands of small groups per step), then the values of
                            # each group. Same values as sampling group by group.
                            all_indices = reduce(vcat, first.(groups))
                            values = sample!(tracers, p, t, all_indices)
                            offset = 0
                            for (indices, k) in groups
                                r = offset .+ (1:length(indices))
                                record!(writer, p, t, indices, k, [view(v, r) for v in values])
                                offset += length(indices)
                            end
                        end
                        while done[] < length(p) && schedule.step[done[] + 1] + last_obs <= n
                            done[] += 1
                        end
                        flush_done!(writer, done[])
                    end
                    # Background reading of the tracer records of the next steps.
                    n < n_last && prefetch!(tracers, t + dt, t_last)
                    if verbose && progress_s > 0 && n_first < n < n_last && time() - timer.last_print >= progress_s
                        timer.last_print = time()
                        println("  $name: step $n/$nsteps, ",
                                "day $(round(n * adv["timestep_s"] / 86400; digits = 2)) of ",
                                "$(round(adv["duration_s"] / 86400; digits = 2)): ", timing_string(timer))
                        flush(stdout)
                    end
                end
                # Steps where some particle has an observation (device copies).
                phases = Set(mod(n_i, every) for n_i in schedule.step)
                has_output(nloc) = mod(n_first + nloc, every) in phases
                try
                    steps === nothing ||
                        advect!(particles, velocity, grid; advection_kwargs(adv)...,
                                start_time_s = adv["start_time_s"] + n_first * dt,
                                duration_s = (n_last - n_first) * adv["timestep_s"], boundaries = bc,
                                diffusion = random_walk(params["diffusion"], member, label; diffusivity),
                                callback = output, device, sync_at = has_output, max_age_s,
                                step_offset = n_first)
                finally
                    timer.output_s += @elapsed close_trajectory_file!(writer, particles)
                end
                push!(paths, path)
                if verbose
                    counts = join(("$k: $v" for (k, v) in sort!(collect(status_counts(particles))) if v > 0), ", ")
                    day(n) = round(n * adv["timestep_s"] / 86400; digits = 2)
                    println("$name: $(length(particles)) particles, ",
                            steps === nothing ? "no release in the run, " :
                            "days $(day(n_first))–$(day(n_last)) of the run, ",
                            device === nothing ? "$(Threads.nthreads()) threads, " :
                            "device $(params["compute"]["device"]), ", timing_string(timer), " -> $path ($counts)")
                    flush(stdout)
                end
            end
        finally
            close_files(velocity)
            close_files(tracers)
            diffusivity === nothing || close_files(diffusivity)
        end
    end
    return paths
end

# Wall-clock breakdown of the advection of one label:
#   reading  = time the run waited for records of the velocity and tracer
#              windows (file reading and conversion to the grid units; with
#              background reading, only the part not hidden by stepping);
#   output   = tracer sampling and writing of the trajectory file, excluding
#              the tracer records read meanwhile (counted in reading);
#   stepping = the rest (time stepping of the particles, boundaries,
#              diffusion; also the compilation of the code in the first run
#              of a process);
#   hidden   = reading done in the background while the run went on (shown
#              only when background reading is used).
mutable struct RunTimer{V, T}
    velocity :: V
    tracers :: T
    start :: Float64           # time() at creation
    wait0 :: Float64           # wait_seconds of all windows at creation
    load0 :: Float64           # load_seconds of all windows at creation
    tracer_wait0 :: Float64    # wait_seconds of the tracer windows at creation
    output_s :: Float64        # time in the output callback, including tracer reading
    last_print :: Float64
end

function RunTimer(velocity, tracers)
    now = time()
    return RunTimer(velocity, tracers, now, wait_seconds(velocity) + wait_seconds(tracers),
                    load_seconds(velocity) + load_seconds(tracers), wait_seconds(tracers), 0.0, now)
end

function timing_string(r::RunTimer)
    total = time() - r.start
    waited = wait_seconds(r.velocity) + wait_seconds(r.tracers) - r.wait0
    loaded = load_seconds(r.velocity) + load_seconds(r.tracers) - r.load0
    output = max(r.output_s - (wait_seconds(r.tracers) - r.tracer_wait0), 0.0)
    stepping = max(total - waited - output, 0.0)
    hidden = loaded - waited
    return "$(seconds_string(total)) (reading $(seconds_string(waited)), " *
           "stepping $(seconds_string(stepping)), output $(seconds_string(output))" *
           (hidden > 0 ? "; hidden reading $(seconds_string(hidden)))" : ")")
end

seconds_string(s) = s < 100 ? "$(round(s; digits = 2)) s" : "$(round(s; digits = 1)) s"
