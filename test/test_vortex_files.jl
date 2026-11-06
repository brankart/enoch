using NCDatasets
using Enoch: validate_parameters, generate_vortex, build_vortex, velocity,
             point_lons, point_lats

@testset "vortex generator files" begin
    mktempdir() do dir
        raw = Dict("grid" => Dict("lon_min_deg" => -1.0, "lon_max_deg" => 1.0,
                                  "lat_min_deg" => 44.0, "lat_max_deg" => 46.0,
                                  "dlon_deg" => 0.25, "dlat_deg" => 0.25, "nz" => 2,
                                  "depth_max_m" => 50.0),
                   "time" => Dict("nt" => 5, "dt_s" => 3600.0),
                   "output" => Dict("directory" => dir, "prefix" => "t", "records_per_file" => 2))
        params = validate_parameters(raw, "vortex")
        paths = generate_vortex(params; verbose = false)
        @test length(paths) == 1 + 4 * 3      # mesh_mask + 4 variables × 3 files
        @test all(isfile, paths)
        grid, vortex = build_vortex(params)

        NCDataset(joinpath(dir, "t_mesh_mask.nc")) do ds
            @test size(ds["glamt"]) == (9, 9, 1)
            @test ds["glamu"][:, 1, 1] ≈ point_lons(grid, :u)
            @test ds["gphiv"][1, :, 1] ≈ point_lats(grid, :v)
            @test ds["gdepw_1d"][:, 1] == [0.0, 25.0]
            @test ds["tmask"][1, 5, 1, 1] == 0 && ds["tmask"][5, 5, 2, 1] == 1
            @test ds.attrib["vortex.profile"] == "gaussian"
            @test ds.attrib["grid.earth_radius_m"] == Enoch.DEFAULT_EARTH_RADIUS_M
        end

        # Time records split over files, raw time values in seconds.
        times = Float64[]
        for n in 1:3
            NCDataset(joinpath(dir, "t_grid_U_000$n.nc")) do ds
                append!(times, ds["time_counter"].var[:])
                @test ds["time_counter"].attrib["units"] == "seconds since 2000-01-01 00:00:00"
                @test haskey(ds.dim, "depthu")
            end
        end
        @test times == [0.0, 3600.0, 7200.0, 10800.0, 14400.0]

        # Values equal the analytic velocity at the staggered points, 0 on land.
        NCDataset(joinpath(dir, "t_grid_U_0002.nc")) do ds
            uo = ds["uo"][:, :, :, :]
            i, j = 4, 6
            @test uo[i, j, 2, 2] ≈ velocity(vortex, point_lons(grid, :u)[i], point_lats(grid, :u)[j])[1]
            @test all(uo[1, :, :, :] .== 0) && all(uo[end, :, :, :] .== 0)
        end
        NCDataset(joinpath(dir, "t_grid_V_0001.nc")) do ds
            vo = ds["vo"][:, :, :, :]
            @test vo[3, 4, 1, 1] ≈ velocity(vortex, point_lons(grid, :v)[3], point_lats(grid, :v)[4])[2]
        end
        NCDataset(joinpath(dir, "t_grid_W_0003.nc")) do ds
            @test all(ds["wo"][:, :, :, :] .== 0)
            @test ds["depthw"][:] == [0.0, 25.0]
        end

        # Existing files are protected unless overwrite = true.
        @test_throws ArgumentError generate_vortex(params; verbose = false)
        raw["output"]["overwrite"] = true
        @test length(generate_vortex(validate_parameters(raw, "vortex"); verbose = false)) == 13
    end
end

@testset "command line" begin
    mktempdir() do dir
        config = joinpath(dir, "c.toml")
        write(config, """
            [grid]
            lon_min_deg = 0.0
            lon_max_deg = 1.0
            lat_min_deg = 0.0
            lat_max_deg = 1.0
            dlon_deg = 0.5
            dlat_deg = 0.5
            nz = 1
            [output]
            directory = "$(escape_string(dir))"
            """)
        @test redirect_stdout(() -> Enoch.main(["vortex", config]), devnull) == 0
        @test isfile(joinpath(dir, "vortex_grid_T.nc"))
        write(config, "[grid]\nnz = -1\n")
        @test redirect_stderr(() -> Enoch.main(["vortex", config]), devnull) == 1
        @test redirect_stderr(() -> Enoch.main(["nonsense"]), devnull) == 2
        @test redirect_stdout(() -> Enoch.main(["params", "vortex"]), devnull) == 0
    end
end
