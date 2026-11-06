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

command_help(args) = (print(USAGE); 0)

const COMMANDS = Dict("params" => command_params,
                      "vortex" => command_vortex,
                      "vortex-check" => command_vortex_check,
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
