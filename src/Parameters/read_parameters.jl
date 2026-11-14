# Reading, validating and documenting user parameters.

"""
    ParameterError(source, messages)

Raised when a parameter file is invalid. All problems found are reported
together.
"""
struct ParameterError <: Exception
    source :: String
    messages :: Vector{String}
end

function Base.showerror(io::IO, e::ParameterError)
    print(io, "invalid parameters in ", e.source, ":")
    for m in e.messages
        print(io, "\n  - ", m)
    end
end

"""
    read_parameters(path, schema) -> Dict{String, Dict{String, Any}}

Read the TOML file `path` and validate it against `schema` (a schema name or a
`ParameterSchema`). Missing optional parameters are filled with their defaults.
Unknown sections or parameters are errors (this catches misspelled names).
"""
function read_parameters(path::AbstractString, schema)
    isfile(path) || throw(ArgumentError("parameter file not found: $path"))
    raw = try
        TOML.parsefile(path)
    catch e
        e isa TOML.ParserError || rethrow()
        throw(ParameterError(path, ["TOML syntax error: " * sprint(showerror, e)]))
    end
    return validate_parameters(raw, schema; source = path)
end

"""
    validate_parameters(raw::AbstractDict, schema; source="<dict>")

Validate an already parsed parameter dictionary. See `read_parameters`.
"""
function validate_parameters(raw::AbstractDict, schema; source = "<dict>")
    schema = parameter_schema(schema)
    errors = String[]
    section_names = [first(s) for s in schema.sections]
    free_names = [first(s) for s in schema.free_sections]
    append!(section_names, free_names)

    for (section, value) in raw
        if !(section in section_names)
            push!(errors, "unknown section [$section] (known: $(join(section_names, ", ")))")
        elseif !(value isa AbstractDict)
            push!(errors, "[$section] must be a TOML table")
        end
    end

    params = Dict{String, Dict{String, Any}}()
    for (section, specs) in schema.sections
        given = get(raw, section, Dict{String, Any}())
        given isa AbstractDict || continue
        names = [s.name for s in specs]
        for key in keys(given)
            key in names || push!(errors, "unknown parameter '$key' in [$section] " *
                                          "(known: $(join(names, ", ")))")
        end
        values = Dict{String, Any}()
        for spec in specs
            if haskey(given, spec.name)
                value, message = convert_parameter(spec, given[spec.name])
                if message === nothing
                    values[spec.name] = value
                else
                    push!(errors, "[$section] $(spec.name): $message")
                end
            elseif spec.default isa Required
                push!(errors, "[$section] $(spec.name): required parameter missing " *
                              "($(spec.description))")
            else
                values[spec.name] = spec.default
            end
        end
        params[section] = values
    end
    for section in free_names
        given = get(raw, section, Dict{String, Any}())
        given isa AbstractDict || continue
        params[section] = Dict{String, Any}(String(k) => v for (k, v) in given)
    end

    # Cross-parameter checks only make sense on individually valid parameters.
    if isempty(errors)
        for check in schema.checks
            message = check(params)
            message === nothing || push!(errors, message)
        end
    end

    isempty(errors) || throw(ParameterError(String(source), errors))
    return params
end

# Returns (converted_value, nothing) or (nothing, error_message).
function convert_parameter(spec::ParameterSpec, value)
    converted = convert_value(spec.type, value)
    converted === nothing &&
        return nothing, "expected $(type_name(spec.type)), got $(repr(value))"

    if spec.allowed !== nothing && !(converted in spec.allowed)
        return nothing, "$(repr(converted)) not in allowed values $(spec.allowed)"
    end

    if spec.bounds !== nothing
        lower, upper = spec.bounds
        for x in (converted isa AbstractVector ? converted : (converted,))
            x isa Real || continue
            lower <= x <= upper ||
                return nothing, "value $x outside bounds [$lower, $upper] $(spec.units)"
        end
    end
    return converted, nothing
end

# Bool is a subtype of Integer in Julia: exclude it explicitly from numbers.
convert_value(::Type{Float64}, x::Real) = x isa Bool ? nothing : Float64(x)
convert_value(::Type{Int}, x::Integer) = x isa Bool ? nothing : Int(x)
convert_value(::Type{Bool}, x::Bool) = x
convert_value(::Type{String}, x::AbstractString) = String(x)
function convert_value(::Type{Vector{Float64}}, x::AbstractVector)
    all(v -> v isa Real && !(v isa Bool), x) || return nothing
    return Float64.(x)
end
function convert_value(::Type{Vector{Int}}, x::AbstractVector)
    all(v -> v isa Integer && !(v isa Bool), x) || return nothing
    return Int.(x)
end
function convert_value(::Type{Vector{String}}, x::AbstractVector)
    all(v -> v isa AbstractString, x) || return nothing
    return String.(x)
end
convert_value(::Type, x) = nothing

type_name(::Type{Float64}) = "a real number"
type_name(::Type{Int}) = "an integer"
type_name(::Type{Bool}) = "a boolean (true/false)"
type_name(::Type{String}) = "a string"
type_name(::Type{Vector{Float64}}) = "an array of real numbers"
type_name(::Type{Vector{Int}}) = "an array of integers"
type_name(::Type{Vector{String}}) = "an array of strings"

"""
    section_kwargs(params, section) -> NamedTuple

Parameters of one section as a `NamedTuple`, to be splatted into keyword
constructors: `RegularLonLatCGrid(; section_kwargs(params, "grid")...)`.
"""
section_kwargs(params, section) =
    NamedTuple(Symbol(k) => v for (k, v) in sort!(collect(params[section]); by = first))

"""
    describe_parameters([io=stdout], schema)

Print a commented TOML template with all parameters of `schema` and their
defaults. The output is a valid parameter file when no parameter is required.
"""
function describe_parameters(io::IO, schema)
    schema = parameter_schema(schema)
    println(io, "# Parameter file for: ", schema.name)
    println(io, "# ", schema.description)
    for (section, specs) in schema.sections
        println(io)
        println(io, "[", section, "]")
        for spec in specs
            units = isempty(spec.units) ? "" : " [$(spec.units)]"
            println(io, "# ", spec.description, units)
            spec.allowed === nothing || println(io, "# allowed: ", join(repr.(spec.allowed), ", "))
            spec.bounds === nothing || println(io, "# bounds: ", spec.bounds)
            if spec.default isa Required
                println(io, "# ", spec.name, " = <required>")
            else
                TOML.print(io, Dict(spec.name => spec.default))
            end
        end
    end
    for (section, description) in schema.free_sections
        println(io)
        println(io, "# [", section, "]  (optional; keys chosen by the user)")
        for line in split(description, "\n")
            println(io, "# ", line)
        end
    end
    return nothing
end

describe_parameters(schema) = describe_parameters(stdout, schema)

const PARAMETER_TYPE_NAMES = Dict{Type, String}(Float64 => "real", Int => "integer", Bool => "boolean",
                                                String => "string", Vector{Float64} => "list of reals",
                                                Vector{Int} => "list of integers",
                                                Vector{String} => "list of strings")

"""
    parameter_reference_markdown(io, schema)

Write the parameters of `schema` as Markdown tables, one per section
(parameter, type, default, units, allowed values or bounds, description).
Used for docs/src/parameter_files.md (kept identical by a test).
"""
function parameter_reference_markdown(io::IO, schema)
    schema = parameter_schema(schema)
    escape(s) = replace(s, "|" => "\\|", "*" => "\\*", "<" => "&lt;", ">" => "&gt;")
    number(x) = isinteger(x) && abs(x) < 1e7 ? string(Int(x)) : string(x)
    function toml_value(v)
        buffer = IOBuffer()
        TOML.print(buffer, Dict("x" => v))
        return strip(replace(String(take!(buffer)), r"^x = " => ""))
    end
    function admissible(spec)
        spec.allowed === nothing || return join(("`$(toml_value(a))`" for a in spec.allowed), ", ")
        spec.bounds === nothing && return ""
        lo, hi = spec.bounds
        hi >= 9e18 && return "≥ $(number(lo))"
        return "$(number(lo)) to $(number(hi))"
    end
    for (k, (section, specs)) in enumerate(schema.sections)
        k > 1 && println(io)
        println(io, "**`[", section, "]`**")
        println(io)
        println(io, "| Parameter | Type | Default | Units | Allowed values or bounds | Description |")
        println(io, "|---|---|---|---|---|---|")
        for spec in specs
            default = spec.default isa Required ? "**required**" : "`$(toml_value(spec.default))`"
            units = isempty(spec.units) ? "" : spec.units
            println(io, "| `", spec.name, "` | ", PARAMETER_TYPE_NAMES[spec.type], " | ", default, " | ",
                    units, " | ", admissible(spec), " | ", escape(spec.description), " |")
        end
    end
    for (section, description) in schema.free_sections
        println(io)
        println(io, "**`[", section, "]`** (optional; keys chosen by the user)")
        println(io)
        for line in split(description, "\n")
            println(io, escape(line), "  ")
        end
    end
    return nothing
end
