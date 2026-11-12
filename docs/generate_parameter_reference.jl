# Regenerate the parameter tables of docs/src/parameter_files.md from the
# parameter schemas (the single source of names, types, defaults, units,
# allowed values and descriptions):
#
#     julia --project=. docs/generate_parameter_reference.jl
#
# Only the blocks between "<!-- BEGIN GENERATED: <schema> -->" and
# "<!-- END GENERATED: <schema> -->" are replaced; the rest of the page is
# written by hand. test/test_parameters.jl checks that the page is up to date.

using Enoch

const PAGE = joinpath(@__DIR__, "src", "parameter_files.md")

"""Text of `page` with every generated block rebuilt from its schema."""
function regenerate(page::AbstractString)
    pattern = r"(<!-- BEGIN GENERATED: ([a-z_]+) -->\n).*?(<!-- END GENERATED: \2 -->)"s
    return replace(page, pattern => function (block)
        m = match(pattern, block)
        io = IOBuffer()
        Enoch.parameter_reference_markdown(io, m.captures[2])
        return m.captures[1] * "\n" * String(take!(io)) * "\n" * m.captures[3]
    end)
end

if abspath(PROGRAM_FILE) == @__FILE__
    write(PAGE, regenerate(read(PAGE, String)))
    println("updated ", PAGE)
end
