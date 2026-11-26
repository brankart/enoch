# Command-line interface: `julia bin/enoch.jl <command> [arguments]`.
#
# To add a command: write a function `command_name(args) -> exit code` and add
# it to COMMANDS.

const USAGE = """
usage: enoch <command> [arguments]

commands:
  params <schema>         print a commented parameter template (valid TOML)
  vortex <config.toml>    generate the analytic axisymmetric vortex test case
  vortex-check <config.toml>
                          accuracy of interpolation and advection on the vortex
  seed <config.toml>      create the particle file of one label
  advect <config.toml> [--member M] [--part K/N]
                          advect all labels for all members (or member M),
                          optionally only part K of N of the particles
  advect <config.toml> --distribute [--parts N] [--member M]
                          one task of a parallel launch (srun): the
                          (member, part) units are shared among the tasks
                          (task from SLURM_PROCID, SLURM_NTASKS; or give
                          it with --task K/N instead of --distribute);
                          --parts N splits every member into N parts
  connectivity <config.toml> [--member M] [--label L] [--distribute | --task K/N]
                          connectivity counts from the trajectory files, one
                          file per (member, label); with --distribute the
                          (member, label) units are shared among the tasks
  entropy <config.toml> [--label L]
                          entropy and relative entropy of the occupancy
                          distributions of all members (from the
                          connectivity files), one file per label
  help                    print this message

parameter schemas: $(join(available_schemas(), ", "))
"""

function command_params(args)
    length(args) == 1 || (print(stderr, USAGE); return 2)
    describe_parameters(stdout, args[1])
    return 0
end

function command_vortex(args)
    length(args) == 1 || (print(stderr, USAGE); return 2)
    params = read_parameters(args[1], "vortex")
    generate_vortex(params)
    return 0
end

function command_vortex_check(args)
    length(args) == 1 || (print(stderr, USAGE); return 2)
    run_vortex_check(read_parameters(args[1], "vortex_check"))
    return 0
end

function command_seed(args)
    length(args) == 1 || (print(stderr, USAGE); return 2)
    run_seeding(read_parameters(args[1], "seed"))
    return 0
end

function command_advect(args)
    isempty(args) && (print(stderr, USAGE); return 2)
    config, options = args[1], args[2:end]
    members, part, nparts, parts, task = nothing, 1, 1, nothing, nothing
    fraction(flag, value) = begin
        k = match(r"^(\d+)/(\d+)$", value)
        k === nothing && throw(ArgumentError("$flag expects K/N, got $value"))
        parse(Int, k[1]), parse(Int, k[2])
    end
    while !isempty(options)
        flag = popfirst!(options)
        if flag == "--distribute"
            task = slurm_task()
            continue
        end
        isempty(options) && throw(ArgumentError("missing value after $flag"))
        value = popfirst!(options)
        if flag == "--member"
            m = tryparse(Int, value)
            m === nothing && throw(ArgumentError("--member expects an integer, got $value"))
            members = [m]
        elseif flag == "--part"
            part, nparts = fraction(flag, value)
        elseif flag == "--parts"
            parts = tryparse(Int, value)
            parts === nothing && throw(ArgumentError("--parts expects an integer, got $value"))
        elseif flag == "--task"
            task = fraction(flag, value)
        else
            throw(ArgumentError("unknown option $flag"))
        end
    end
    if parts !== nothing
        task === nothing && throw(ArgumentError("--parts needs --distribute or --task"))
        nparts == 1 || throw(ArgumentError("--parts and --part cannot be combined"))
        nparts = parts
    end
    run_advection(read_parameters(config, "advect"); members, part, nparts, task)
    return 0
end

function command_connectivity(args)
    isempty(args) && (print(stderr, USAGE); return 2)
    config, options = args[1], args[2:end]
    members, labels, task = nothing, nothing, nothing
    while !isempty(options)
        flag = popfirst!(options)
        if flag == "--distribute"
            task = slurm_task()
            continue
        end
        isempty(options) && throw(ArgumentError("missing value after $flag"))
        value = popfirst!(options)
        if flag == "--member"
            m = tryparse(Int, value)
            m === nothing && throw(ArgumentError("--member expects an integer, got $value"))
            members = [m]
        elseif flag == "--label"
            labels = [value]
        elseif flag == "--task"
            k = match(r"^(\d+)/(\d+)$", value)
            k === nothing && throw(ArgumentError("--task expects K/N, got $value"))
            task = (parse(Int, k[1]), parse(Int, k[2]))
        else
            throw(ArgumentError("unknown option $flag"))
        end
    end
    run_connectivity(read_parameters(config, "connectivity"); members, labels, task)
    return 0
end

function command_entropy(args)
    isempty(args) && (print(stderr, USAGE); return 2)
    config, options = args[1], args[2:end]
    labels = nothing
    while !isempty(options)
        flag = popfirst!(options)
        isempty(options) && throw(ArgumentError("missing value after $flag"))
        value = popfirst!(options)
        flag == "--label" ? (labels = [value]) : throw(ArgumentError("unknown option $flag"))
    end
    run_entropy(read_parameters(config, "entropy"); labels)
    return 0
end

command_help(args) = (print(USAGE); 0)

const COMMANDS = Dict("params" => command_params,
                      "vortex" => command_vortex,
                      "vortex-check" => command_vortex_check,
                      "seed" => command_seed,
                      "advect" => command_advect,
                      "connectivity" => command_connectivity,
                      "entropy" => command_entropy,
                      "help" => command_help)

"""
    main(args) -> exit code

Entry point of the command line tool. User errors (bad parameters, missing
files) are reported without a stack trace.
"""
function main(args)
    if isempty(args) || !haskey(COMMANDS, args[1])
        print(stderr, USAGE)
        return 2
    end
    try
        return COMMANDS[args[1]](args[2:end])
    catch e
        e isa Union{ParameterError, ArgumentError, DimensionMismatch} || rethrow()
        println(stderr, "enoch: error: ", sprint(showerror, e))
        return 1
    end
end
