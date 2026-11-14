# Declarative description of user parameters.
#
# Every command-line tool reads one TOML file whose content is described by a
# `ParameterSchema`: an ordered list of sections, each holding `ParameterSpec`s.
# The schema gives type, default, units, allowed values and bounds of every
# parameter, so that reading, validation, documentation and template
# generation all come from a single place.
#
# To add a parameter: add one `ParameterSpec` to the relevant schema
# (see e.g. src/TestCases/vortex_parameters.jl). To add a tool: build a new
# `ParameterSchema` and call `register_schema!`.

const PARAMETER_TYPES = (Float64, Int, Bool, String, Vector{Float64}, Vector{Int}, Vector{String})

"""
    Required()

Sentinel used as default value of a parameter that the user must provide.
"""
struct Required end

const REQUIRED = Required()

"""
    ParameterSpec(name, type, default; units="", description="",
                  allowed=nothing, bounds=nothing)

Specification of one user parameter.

- `type`: one of `Float64`, `Int`, `Bool`, `String`, `Vector{Float64}`,
  `Vector{Int}`, `Vector{String}`.
- `default`: default value, or `REQUIRED`.
- `units`: physical units as a plain string (`"deg"`, `"m"`, `"s"`, `"m s-1"`,
  `""` for dimensionless or non-numeric parameters).
- `allowed`: optional list of admissible values (typically for `String`).
- `bounds`: optional inclusive `(lower, upper)` bounds for numeric parameters
  (applied element-wise to vectors).
"""
struct ParameterSpec
    name :: String
    type :: Type
    default :: Any
    units :: String
    description :: String
    allowed :: Union{Nothing, Vector{Any}}
    bounds :: Union{Nothing, Tuple{Float64, Float64}}
end

function ParameterSpec(name, type, default; units = "", description = "",
                       allowed = nothing, bounds = nothing)
    type in PARAMETER_TYPES ||
        throw(ArgumentError("unsupported parameter type $type for '$name'"))
    allowed = allowed === nothing ? nothing : Vector{Any}(collect(allowed))
    bounds = bounds === nothing ? nothing : (Float64(bounds[1]), Float64(bounds[2]))
    return ParameterSpec(String(name), type, default, String(units),
                         String(description), allowed, bounds)
end

"""
    ParameterSchema(name, description, sections; checks=Function[])

Complete description of the parameter file of one tool.

- `sections`: ordered vector of `section_name => Vector{ParameterSpec}`.
- `checks`: functions `params -> nothing | String` applied after individual
  validation, for constraints involving several parameters. A returned string
  is an error message.
- `free_sections`: `section_name => description` of tables whose keys are
  chosen by the user (e.g. `[destinations]`: one entry per destination name).
  Their content is passed unchanged (`Dict{String, Any}`, empty when absent)
  and is validated by the `checks`.
"""
struct ParameterSchema
    name :: String
    description :: String
    sections :: Vector{Pair{String, Vector{ParameterSpec}}}
    checks :: Vector{Function}
    free_sections :: Vector{Pair{String, String}}
end

ParameterSchema(name, description, sections; checks = Function[], free_sections = Pair{String, String}[]) =
    ParameterSchema(String(name), String(description), sections, checks,
                    Pair{String, String}[String(first(p)) => String(last(p)) for p in free_sections])

const PARAMETER_SCHEMAS = Dict{String, ParameterSchema}()

"""
    register_schema!(schema)

Make `schema` available by name to `read_parameters` and the command line.
"""
register_schema!(schema::ParameterSchema) = (PARAMETER_SCHEMAS[schema.name] = schema)

available_schemas() = sort!(collect(keys(PARAMETER_SCHEMAS)))

function parameter_schema(name::AbstractString)
    haskey(PARAMETER_SCHEMAS, name) ||
        throw(ArgumentError("unknown parameter schema '$name'; " *
                            "available: $(join(available_schemas(), ", "))"))
    return PARAMETER_SCHEMAS[name]
end

parameter_schema(schema::ParameterSchema) = schema
