using Enoch: read_parameters, validate_parameters, describe_parameters, section_kwargs,
             ParameterError, ParameterSpec, ParameterSchema, REQUIRED, register_schema!

@testset "parameters" begin
    @testset "template round trip gives the defaults" begin
        mktempdir() do dir
            path = joinpath(dir, "v.toml")
            open(io -> describe_parameters(io, "vortex"), path, "w")
            params = read_parameters(path, "vortex")
            for (section, specs) in Enoch.VORTEX_SCHEMA.sections, spec in specs
                @test params[section][spec.name] == spec.default
            end
        end
    end

    @testset "valid values and conversions" begin
        p = validate_parameters(Dict("grid" => Dict("nz" => 5, "dlon_deg" => 1),  # Int -> Float64
                                     "vortex" => Dict("profile" => "solid_body")), "vortex")
        @test p["grid"]["nz"] === 5
        @test p["grid"]["dlon_deg"] === 1.0
        @test p["vortex"]["profile"] == "solid_body"
        @test p["output"]["overwrite"] === false          # default filled
        kw = section_kwargs(p, "grid")
        @test kw.nz == 5 && kw.dlon_deg == 1.0
    end

    @testset "errors are detected and reported together" begin
        bad = Dict("grid" => Dict("nz" => 2.5,               # Float for Int
                                  "dlon_deg" => true,        # Bool for Float
                                  "dlat_dg" => 0.1),         # misspelled name
                   "vortex" => Dict("profile" => "rankine",  # not allowed
                                    "center_lat_deg" => 95.0),  # out of bounds
                   "advection" => Dict())                    # unknown section
        e = try
            validate_parameters(bad, "vortex"); nothing
        catch err
            err
        end
        @test e isa ParameterError
        @test length(e.messages) == 6
        msg = sprint(showerror, e)
        for fragment in ("nz", "dlon_deg", "dlat_dg", "rankine", "center_lat_deg", "[advection]")
            @test occursin(fragment, msg)
        end
    end

    @testset "integer and string vectors" begin
        schema = ParameterSchema("test_vectors", "test",
                                 ["s" => [ParameterSpec("ids", Vector{Int}, [1]; bounds = (0, 10)),
                                          ParameterSpec("names", Vector{String}, ["a"])]])
        p = validate_parameters(Dict("s" => Dict("ids" => [1, 2], "names" => ["x", "y"])), schema)
        @test p["s"]["ids"] == [1, 2] && p["s"]["names"] == ["x", "y"]
        @test_throws ParameterError validate_parameters(Dict("s" => Dict("ids" => [1.5])), schema)
        @test_throws ParameterError validate_parameters(Dict("s" => Dict("ids" => [11])), schema)
        @test_throws ParameterError validate_parameters(Dict("s" => Dict("names" => [1])), schema)
    end

    @testset "cross-parameter checks" begin
        @test_throws ParameterError validate_parameters(
            Dict("grid" => Dict("lon_min_deg" => 5.0, "lon_max_deg" => 1.0)), "vortex")
        @test_throws ParameterError validate_parameters(
            Dict("output" => Dict("prefix" => "a/b")), "vortex")
    end

    @testset "required parameters" begin
        schema = ParameterSchema("test_required", "test",
                                 ["s" => [ParameterSpec("x", Float64, REQUIRED; units = "m",
                                                        description = "needed")]])
        @test_throws ParameterError validate_parameters(Dict{String, Any}(), schema)
        @test validate_parameters(Dict("s" => Dict("x" => 2)), schema)["s"]["x"] === 2.0
        register_schema!(schema)
        @test "test_required" in Enoch.available_schemas()
        @test occursin("# x = <required>", sprint(describe_parameters, "test_required"))
        delete!(Enoch.PARAMETER_SCHEMAS, "test_required")
    end

    @testset "file errors" begin
        @test_throws ArgumentError read_parameters("does_not_exist.toml", "vortex")
        @test_throws ArgumentError validate_parameters(Dict{String, Any}(), "no_such_schema")
        mktempdir() do dir
            path = joinpath(dir, "bad.toml")
            write(path, "[grid\nnz = 3\n")
            @test_throws ParameterError read_parameters(path, "vortex")
        end
    end
end

@testset "parameter reference page is up to date" begin
    # docs/src/parameter_files.md: generated tables = schemas (regenerate with
    # `julia --project=. docs/generate_parameter_reference.jl`).
    root = pkgdir(Enoch)
    include(joinpath(root, "docs", "generate_parameter_reference.jl"))
    page = read(joinpath(root, "docs", "src", "parameter_files.md"), String)
    @test regenerate(page) == page
    for name in Enoch.available_schemas()                  # every schema has its block
        @test occursin("<!-- BEGIN GENERATED: $name -->", page)
    end
end
