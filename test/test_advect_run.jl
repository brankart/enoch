using NCDatasets
using Enoch: parse_time_units, expand_file_pattern, NetCDFRecords, load_record!, record_times,
             read_grid, validate_parameters, generate_vortex, build_vortex, vortex_field,
             run_seeding, run_advection, read_particle_file, Particles, advect!, GriddedVelocity,
             ConstantRecords, boundary_conditions, part_range, depth_t, depth_w,
             LOST_COAST, LOST_OPEN_BOUNDARY, ACTIVE, run_files, member_files, ParameterError,
             COMPLETED, random_walk, run_steps, ReleaseSchedule, write_particle_file,
             open_trajectory_file, record!, flush_done!, close_trajectory_file!

# Parameters of a small vortex test case written in `dir`.
function test_vortex_params(dir; rotation = "counterclockwise", records_per_file = 2, nt = 5)
    raw = Dict("vortex" => Dict("rotation" => rotation, "radius_max_deg" => 1.0),
               "grid" => Dict("lon_min_deg" => -3.0, "lon_max_deg" => 3.0, "lat_min_deg" => 42.0,
                              "lat_max_deg" => 48.0, "dlon_deg" => 0.1, "dlat_deg" => 0.1,
                              "nz" => 2, "depth_max_m" => 100.0),
               "time" => Dict("nt" => nt, "dt_s" => 43200.0),
               "output" => Dict("directory" => dir, "records_per_file" => records_per_file))
    return validate_parameters(raw, "vortex")
end

function write_test_vortex(dir; kw...)
    params = test_vortex_params(dir; kw...)
    generate_vortex(params; verbose = false)
    return params
end

@testset "readers" begin
    @test parse_time_units("seconds since 2000-01-01 00:00:00") == (1.0, "2000-01-01 00:00:00")
    @test parse_time_units("days since 1950-01-01") == (86400.0, "1950-01-01")
    @test parse_time_units("Hours  since  1900-01-01   00:00") == (3600.0, "1900-01-01 00:00")
    @test_throws ArgumentError parse_time_units("months since 2000-01-01")
    @test_throws ArgumentError parse_time_units("seconds")

    mktempdir() do dir
        for name in ("b_02.nc", "b_01.nc", "a(1).nc", "other.txt")
            touch(joinpath(dir, name))
        end
        @test expand_file_pattern(joinpath(dir, "b_*.nc")) == joinpath.(dir, ["b_01.nc", "b_02.nc"])
        @test expand_file_pattern(joinpath(dir, "a(1).nc")) == [joinpath(dir, "a(1).nc")]
        @test expand_file_pattern(joinpath(dir, "a(*).nc")) == [joinpath(dir, "a(1).nc")]
        @test_throws ArgumentError expand_file_pattern(joinpath(dir, "c_*.nc"))
        @test_throws ArgumentError expand_file_pattern(joinpath(dir, "*", "b_01.nc"))
        @test_throws ArgumentError expand_file_pattern(joinpath(dir, "missing.nc"))
    end

    mktempdir() do dir
        params = write_test_vortex(dir)
        grid0, vortex = build_vortex(params)
        files = expand_file_pattern(joinpath(dir, "vortex_grid_U_*.nc"))
        @test length(files) == 3
        src = NetCDFRecords(files, "uo")
        @test record_times(src) == [0.0, 43200.0, 86400.0, 129600.0, 172800.0]
        @test src.time_origin == "2000-01-01 00:00:00"
        dest = zeros(grid0.nx, grid0.ny, grid0.nz)
        load_record!(dest, src, 4)
        @test dest == vortex_field(vortex, grid0, :u)
        # The file of the last record stays open; reading a record of another
        # file switches to it; after `close`, records are read again normally.
        @test src.open_file.file == src.file_index[4] && src.open_file.dataset !== nothing
        load_record!(dest, src, 1)
        @test src.open_file.file == src.file_index[1] != src.file_index[4]
        close(src)
        @test src.open_file.file == 0 && src.open_file.dataset === nothing
        load_record!(dest, src, 4)
        @test dest == vortex_field(vortex, grid0, :u)
        close(src)
        @test Enoch.load_all_records(src).data[:, :, :, 4] == vortex_field(vortex, grid0, :u)
        @test src.open_file.dataset === nothing                                # closed after reading all
        @test_throws ArgumentError NetCDFRecords(files, "vo")
        @test_throws ArgumentError NetCDFRecords(reverse(files), "uo")        # times decrease

        grid = read_grid(joinpath(dir, "vortex_mesh_mask.nc"))
        for f in (:nx, :ny, :nz, :lon_min_deg, :lat_min_deg, :depth_bottom_m, :earth_radius_m)
            @test getfield(grid, f) ≈ getfield(grid0, f)
        end
        @test grid.dlon_deg ≈ 0.1 && grid.dlat_deg ≈ 0.1
        @test depth_t(grid) == depth_t(grid0) && depth_w(grid) == depth_w(grid0)
        @test grid.tmask == grid0.tmask
        @test_throws ArgumentError read_grid(joinpath(dir, "vortex_mesh_mask.nc"); grid_type = "orca")

        # Non-regular grid is rejected; days are converted to seconds.
        bad = joinpath(dir, "bad_mesh.nc")
        cp(joinpath(dir, "vortex_mesh_mask.nc"), bad)
        NCDataset(bad, "a") do ds
            ds["glamt"].var[3, 5, 1] += 0.01
        end
        @test_throws ArgumentError read_grid(bad)
        days = joinpath(dir, "days.nc")
        cp(files[1], days)
        NCDataset(days, "a") do ds
            ds["time_counter"].attrib["units"] = "days since 2000-01-01 00:00:00"
            ds["time_counter"].var[:] = [0.0, 0.5]
        end
        @test record_times(NetCDFRecords([days], "uo")) == [0.0, 43200.0]
        other = joinpath(dir, "other_origin.nc")
        cp(files[2], other)
        NCDataset(ds -> (ds["time_counter"].attrib["units"] = "seconds since 2001-01-01 00:00:00"),
                  other, "a")
        @test_throws ArgumentError NetCDFRecords([files[1], other], "uo")   # different origins
    end
end

@testset "advect command" begin
    mktempdir() do dir
        cd(dir) do
            write_test_vortex("member01")
            write_test_vortex("member02"; rotation = "clockwise", records_per_file = 0)
            seed = Dict("seeding" => Dict("method" => "gaussian", "label" => "A", "rng_seed" => 5,
                                          "grid_file" => "member01/vortex_mesh_mask.nc"),
                        "gaussian" => Dict("center_lon_deg" => [0.0, 2.6], "center_lat_deg" => [46.0, 45.0],
                                           "sigma_deg" => 0.1, "particles_per_center" => 50,
                                           "release_times_s" => [0.0, 21600.0]))
            run_seeding(validate_parameters(seed, "seed"); verbose = false)
            seed["seeding"]["label"] = "B"
            seed["gaussian"]["center_lon_deg"] = [-1.0, 1.0]
            run_seeding(validate_parameters(seed, "seed"); verbose = false)

            raw = Dict("input" => Dict("grid_file" => "member01/vortex_mesh_mask.nc",
                                       "u_files" => "member{member}/vortex_grid_U*.nc",
                                       "v_files" => "member{member}/vortex_grid_V*.nc",
                                       "w_files" => "member{member}/vortex_grid_W*.nc",
                                       "load" => "progressive"),
                       "ensemble" => Dict("members" => [1, 2], "member_digits" => 2),
                       "particles" => Dict("labels" => ["A", "B"]),
                       "advection" => Dict("timestep_s" => 1800.0, "duration_s" => 172800.0),
                       "output" => Dict("directory" => "out", "output_interval_s" => 10800.0))
            params = validate_parameters(raw, "advect")
            paths = run_advection(params; verbose = false)
            @test paths == ["out/traj_A_m01.nc", "out/traj_B_m01.nc", "out/traj_A_m02.nc", "out/traj_B_m02.nc"]

            # Same result as an in-memory run with the same grid, the exact sampled
            # fields and the same 5 time records: the file path does not alter data.
            grid0 = read_grid("member01/vortex_mesh_mask.nc")
            _, vortex = build_vortex(test_vortex_params("unused"))
            seedA = read_particle_file("particles_A.nc")
            p = Particles(seedA.lon, seedA.lat, seedA.depth; release_time = seedA.release_time)
            times = [0.0, 43200.0, 86400.0, 129600.0, 172800.0]
            src(v) = ConstantRecords(vortex_field(vortex, grid0, v), times)
            advect!(p, GriddedVelocity(grid0, src(:u), src(:v), src(:w)), grid0;
                    timestep_s = 1800.0, duration_s = 172800.0)
            active = p.status .== ACTIVE

            NCDataset("out/traj_A_m01.nc") do ds
                @test ds.attrib["featureType"] == "trajectory" && ds.attrib["member"] == 1
                @test ds.dim["trajectory"] == 200 && ds.dim["obs"] == 17
                @test dimnames(ds["lon"]) == ("obs", "trajectory")
                @test ds["trajectory"].attrib["cf_role"] == "trajectory_id"
                lon, lat, time = ds["lon"].var[:, :], ds["lat"].var[:, :], ds["time"].var[:, :]
                # obs k = (k - 1) output intervals after the release: the last
                # observation in the run is obs 17 for the release at 0 s and
                # obs 15 for the release at 21600 s; later ones are empty.
                last = [r == 0 ? 17 : 15 for r in seedA.release_time]
                @test count(==(15), last) == 100
                # Bit-identical to the in-memory run (NaN after a loss).
                @test isequal([lon[last[i], i] for i in 1:200], ifelse.(active, p.lon, NaN))
                @test isequal([lat[last[i], i] for i in 1:200], ifelse.(active, p.lat, NaN))
                @test all(isnan, lon[16:17, 101:200]) && all(isnan, time[16:17, 101:200])
                @test ds["status"].var[:] == p.status
                @test isequal(ds["lon_lost"].var[:], ifelse.(active, NaN, p.lon))
                # Released at 21600 s: obs 1 at the seed position.
                @test lon[1, 101:200] == seedA.lon[101:200] && lon[1, 1:100] == seedA.lon[1:100]
                # time(trajectory, obs) = release + (k - 1) interval where a position exists.
                @test dimnames(ds["time"]) == ("obs", "trajectory")
                @test isequal(time, [isnan(lon[k, i]) ? NaN : seedA.release_time[i] + (k - 1) * 10800.0
                                     for k in 1:17, i in 1:200])
                @test time[:, 1] == collect(0.0:10800.0:172800.0) && time[1:15, 101] == collect(21600.0:10800.0:172800.0)
                @test ds.attrib["obs_interval_s"] == 10800.0
                # The cloud at 2.6°E is resampled away from the land border
                # (λ > 2.95°): no particle is lost at release.
                @test all(seedA.lon .< 2.95)
                lost = ds["status"].var[:] .!= ACTIVE
                @test all(ds["time_lost"].var[:][lost] .> seedA.release_time[lost])
                @test ds["source"].var[1:50] == fill(1, 50) && ds["source"].var[51:100] == fill(2, 50)
                @test all(isnan, ds["time_lost"].var[active])
            end

            # Progressive and full loading give identical files; member 2 differs.
            raw["input"]["load"] = "all"
            raw["output"]["directory"] = "out_all"
            run_advection(validate_parameters(raw, "advect"); verbose = false)
            for f in ("traj_A_m01.nc", "traj_B_m02.nc")
                @test isequal(NCDataset(d -> d["lon"].var[:, :], joinpath("out", f)),
                              NCDataset(d -> d["lon"].var[:, :], joinpath("out_all", f)))
            end
            # Without background reading: identical files (background reading is
            # used when the tests run with an interactive thread, julia -t N,1).
            raw["input"] = Dict{String, Any}(raw["input"])
            raw["input"]["load"] = "progressive"
            raw["input"]["prefetch"] = false
            raw["output"]["directory"] = "out_noprefetch"
            run_advection(validate_parameters(raw, "advect"); verbose = false)
            for f in ("traj_A_m01.nc", "traj_B_m02.nc")
                @test isequal(NCDataset(d -> d["lon"].var[:, :], joinpath("out", f)),
                              NCDataset(d -> d["lon"].var[:, :], joinpath("out_noprefetch", f)))
            end
            # Float32 storage: the Float64 vortex files are rounded to Float32;
            # trajectories differ from the Float64 run at round-off level only.
            raw["input"]["prefetch"] = true
            raw["input"]["storage"] = "float32"
            raw["output"]["directory"] = "out_f32"
            run_advection(validate_parameters(raw, "advect"); verbose = false)
            for f in ("traj_A_m01.nc", "traj_B_m02.nc")
                l64 = NCDataset(d -> d["lon"].var[:, :], joinpath("out", f))
                l32 = NCDataset(d -> d["lon"].var[:, :], joinpath("out_f32", f))
                @test isequal(isnan.(l64), isnan.(l32))
                @test 0 < maximum(abs, filter(isfinite, l64 .- l32)) < 1e-5     # degrees
            end
            NCDataset(d -> @test(d.attrib["input.storage"] == "float32"), "out_f32/traj_A_m01.nc")
            raw["input"]["storage"] = "float64"
            # Device code path (serial reference device): identical files.
            raw["compute"] = Dict("device" => "serial")
            raw["output"]["directory"] = "out_serial"
            run_advection(validate_parameters(raw, "advect"); verbose = false)
            for f in ("traj_A_m01.nc", "traj_B_m02.nc")
                @test isequal(NCDataset(d -> (d["lon"].var[:, :], d["depth"].var[:, :], d["status"].var[:]), joinpath("out", f)),
                              NCDataset(d -> (d["lon"].var[:, :], d["depth"].var[:, :], d["status"].var[:]), joinpath("out_serial", f)))
            end
            delete!(raw, "compute")
            raw["input"]["load"] = "all"

            # {timetag}: the 3 files of member 1 renamed <member>vortex_<field>_<tag>.nc
            # with tags whose name order (feb, jan, mar) differs from the time
            # order: the tags give the order, and the files are identical.
            mkpath("tagged")
            for f in ("U", "V", "W"), (n, tag) in enumerate(("jan", "feb", "mar"))
                cp("member01/vortex_grid_$(f)_000$(n).nc", "tagged/01vortex_$(f)_$(tag).nc")
            end
            tagged = deepcopy(raw)
            for f in ("u", "v", "w")
                tagged["input"]["$(f)_files"] = "tagged/{member}vortex_$(uppercase(f))_{timetag}.nc"
            end
            tagged["input"]["time_tags"] = ["jan", "feb", "mar"]
            tagged["ensemble"]["members"] = [1]
            tagged["output"]["directory"] = "out_tagged"
            tp = validate_parameters(tagged, "advect")
            @test run_files(tp, tp["input"]["u_files"], 1) ==
                  ["tagged/01vortex_U_jan.nc", "tagged/01vortex_U_feb.nc", "tagged/01vortex_U_mar.nc"]
            run_advection(tp; verbose = false)
            same_tracks(a, b) = isequal(
                NCDataset(d -> (d["lon"].var[:, :], d["lat"].var[:, :], d["depth"].var[:, :], d["status"].var[:]), a),
                NCDataset(d -> (d["lon"].var[:, :], d["lat"].var[:, :], d["depth"].var[:, :], d["status"].var[:]), b))
            for f in ("traj_A_m01.nc", "traj_B_m01.nc")
                @test same_tracks(joinpath("out", f), joinpath("out_tagged", f))
            end
            NCDataset(d -> @test(d.attrib["input.time_tags"] == "jan, feb, mar"), "out_tagged/traj_A_m01.nc")
            # Tags in name order: times decrease from jan to feb; the error names the files.
            tagged["input"]["time_tags"] = ["feb", "jan", "mar"]
            err = try run_advection(validate_parameters(tagged, "advect"); verbose = false); nothing catch e; e end
            @test err isa ArgumentError && occursin("01vortex_U_jan.nc", err.msg) && occursin("time_tags", err.msg)
            # '*' after the tag: several files per tag, in name order within a tag.
            mkpath("tagged2")
            for f in ("U", "V", "W"), (n, name) in enumerate(("y1_a", "y1_b", "y2_a"))
                cp("member01/vortex_grid_$(f)_000$(n).nc", "tagged2/01vortex_$(f)_$(name).nc")
            end
            for f in ("u", "v", "w")
                tagged["input"]["$(f)_files"] = "tagged2/{member}vortex_$(uppercase(f))_{timetag}_*.nc"
            end
            tagged["input"]["time_tags"] = ["y1", "y2"]
            tagged["output"]["overwrite"] = true
            tp = validate_parameters(tagged, "advect")
            @test run_files(tp, tp["input"]["w_files"], 1) ==
                  ["tagged2/01vortex_W_y1_a.nc", "tagged2/01vortex_W_y1_b.nc", "tagged2/01vortex_W_y2_a.nc"]
            run_advection(tp; verbose = false)
            @test same_tracks("out/traj_A_m01.nc", "out_tagged/traj_A_m01.nc")
            # Missing file of a tag; inconsistent parameters.
            tagged["input"]["time_tags"] = ["y1", "y3"]
            @test_throws ArgumentError run_advection(validate_parameters(tagged, "advect"); verbose = false)
            for tags in (String[], ["y1", "y1"], ["y1", ""])
                tagged["input"]["time_tags"] = tags
                @test_throws ParameterError validate_parameters(tagged, "advect")
            end
            untagged = deepcopy(raw)
            untagged["input"]["time_tags"] = ["y1"]          # tags without {timetag}
            @test_throws ParameterError validate_parameters(untagged, "advect")
            @test_throws ArgumentError member_files("x_{timetag}.nc", 1, 0)
            @test member_files("tagged/{member}vortex_U_jan.nc", 1, 2, ["unused"]) == ["tagged/01vortex_U_jan.nc"]

            l1 = NCDataset(d -> d["lon"].var[end, :], "out/traj_A_m01.nc")
            l2 = NCDataset(d -> d["lon"].var[end, :], "out/traj_A_m02.nc")
            @test maximum(abs, filter(isfinite, l1 .- l2)) > 0.1

            # Parts: concatenation of the parts = full run; selected member only.
            @test part_range(200, 1, 3) == 1:66 && part_range(200, 3, 3) == 134:200
            parts = [run_advection(params; members = [2], part = k, nparts = 3, verbose = false)[2]
                     for k in 1:3]
            @test parts[1] == "out/traj_B_m02_p1of3.nc"
            full = NCDataset(d -> d["lon"].var[:, :], "out/traj_B_m02.nc")
            joined = reduce(hcat, [NCDataset(d -> d["lon"].var[:, :], f) for f in parts])
            @test isequal(full, joined)
            # Distributed tasks: 2 members × 2 parts = 4 units over 3 tasks
            # (task 1: m1 p1, m2 p2; task 2: m1 p2; task 3: m2 p1); the joined
            # parts equal the full runs. A task without unit writes nothing.
            @test Enoch.work_units([1, 2], 2) == [(1, 1), (1, 2), (2, 1), (2, 2)]
            @test Enoch.task_units(Enoch.work_units([1, 2], 2), 1, 3) == [(1, 1), (2, 2)]
            @test_throws ArgumentError Enoch.task_units([(1, 1)], 4, 3)
            @test Enoch.slurm_task(Dict("SLURM_PROCID" => "0", "SLURM_NTASKS" => "3")) == (1, 3)
            @test_throws ArgumentError Enoch.slurm_task(Dict("SLURM_NTASKS" => "3"))
            raw["output"]["directory"] = "out_tasks"
            ptasks = validate_parameters(raw, "advect")
            written = [run_advection(ptasks; nparts = 2, task = (k, 3), verbose = false) for k in 1:3]
            @test written[1] == ["out_tasks/traj_A_m01_p1of2.nc", "out_tasks/traj_B_m01_p1of2.nc",
                                 "out_tasks/traj_A_m02_p2of2.nc", "out_tasks/traj_B_m02_p2of2.nc"]
            @test run_advection(ptasks; nparts = 2, task = (5, 5), verbose = false) == String[]
            for label in ("A", "B"), m in ("01", "02")
                full = NCDataset(d -> d["lon"].var[:, :], "out/traj_$(label)_m$m.nc")
                joined = reduce(hcat, [NCDataset(d -> d["lon"].var[:, :], "out_tasks/traj_$(label)_m$(m)_p$(k)of2.nc")
                                       for k in 1:2])
                @test isequal(full, joined)
            end
            @test_throws ArgumentError run_advection(ptasks; part = 2, nparts = 2, task = (1, 3), verbose = false)

            # Verbose output: preparation time, then the timing breakdown per label.
            raw["output"]["directory"] = "out_verbose"
            raw["output"]["progress_interval_s"] = 1e-9                       # a progress line every step
            log = mktemp() do path, io
                redirect_stdout(io) do
                    run_advection(validate_parameters(raw, "advect"); members = [1])
                end
                close(io)
                read(path, String)
            end
            @test occursin(r"member 1: input fields prepared in [0-9.]+ s \(load = \"all\", storage = \"float64\", background reading (on|off)\)", log)
            @test occursin(r"member 1, label A: 200 particles, days 0.0–2.0 of the run, \d+ threads, [0-9.]+ s \(reading [0-9.]+ s, stepping [0-9.]+ s, output [0-9.]+ s(; hidden reading [0-9.]+ s)?\) -> out_verbose/traj_A_m01.nc", log)
            @test occursin("  member 1, label B: step 95/96, day 1.98 of 2.0: ", log)
            @test isequal(NCDataset(d -> d["lon"].var[:, :], "out_all/traj_A_m01.nc"),
                          NCDataset(d -> d["lon"].var[:, :], "out_verbose/traj_A_m01.nc"))
            @test_throws ArgumentError run_advection(params; members = [3], verbose = false)
            @test_throws ArgumentError run_advection(params; verbose = false)     # files exist

            # Losses are recorded with their position: explicit points (not
            # resampled) on the land border, beyond the grid edge, and in the ocean.
            points = Dict("seeding" => Dict("method" => "points", "label" => "C"),
                          "points" => Dict("lon_deg" => [2.97, 3.2, 1.0], "lat_deg" => [45.0, 45.0, 45.0],
                                           "depth_m" => [10.0, 10.0, 10.0],
                                           "release_time_s" => [0.0, 0.0, 0.0]))
            run_seeding(validate_parameters(points, "seed"); verbose = false)
            raw["particles"]["labels"] = ["C"]
            raw["ensemble"]["members"] = [1]
            raw["output"]["directory"] = "out_c"
            run_advection(validate_parameters(raw, "advect"); verbose = false)
            NCDataset("out_c/traj_C_m01.nc") do ds
                @test ds["status"].var[:] == [LOST_COAST, LOST_OPEN_BOUNDARY, ACTIVE]
                @test ds["lon_lost"].var[1:2] == [2.97, 3.2] && isnan(ds["lon_lost"].var[3])
                @test ds["time_lost"].var[1:2] == [0.0, 0.0]
            end

            # Errors: time origin mismatch, output interval.
            seed["seeding"]["label"] = "D"
            seed["seeding"]["time_origin"] = "1990-01-01 00:00:00"
            run_seeding(validate_parameters(seed, "seed"); verbose = false)
            raw["particles"]["labels"] = ["D"]
            raw["output"]["directory"] = "out_d"
            @test_throws ArgumentError run_advection(validate_parameters(raw, "advect"); verbose = false)
            raw["particles"]["labels"] = ["A"]
            raw["output"]["output_interval_s"] = 2700.0
            @test_throws ArgumentError run_advection(validate_parameters(raw, "advect"); verbose = false)
            raw["output"]["output_interval_s"] = 172800.0 / 3 * 2
            @test_throws ArgumentError run_advection(validate_parameters(raw, "advect"); verbose = false)
        end
    end
end

@testset "seed and advect from the command line" begin
    mktempdir() do dir
        cd(dir) do
            write_test_vortex("m1")
            write("seed.toml", "[seeding]\nlabel = \"S\"\ngrid_file = \"m1/vortex_mesh_mask.nc\"\n" *
                               "[gaussian]\ncenter_lat_deg = [45.5]\nparticles_per_center = 10\n")
            write("advect.toml", """
                [input]
                grid_file = "m1/vortex_mesh_mask.nc"
                u_files = "m{member}/vortex_grid_U_*.nc"
                v_files = "m{member}/vortex_grid_V_*.nc"
                w_files = "m{member}/vortex_grid_W_*.nc"
                [particles]
                labels = ["S"]
                [advection]
                duration_s = 86400.0
                [output]
                output_interval_s = 21600.0
                """)
            quiet(f) = redirect_stdout(f, devnull)
            @test quiet(() -> Enoch.main(["seed", "seed.toml"])) == 0
            @test quiet(() -> Enoch.main(["advect", "advect.toml", "--part", "2/2"])) == 0
            @test isfile("output/traj_S_m1_p2of2.nc")
            @test redirect_stderr(() -> Enoch.main(["advect", "advect.toml", "--part", "x"]), devnull) == 1
            @test redirect_stderr(() -> Enoch.main(["advect", "advect.toml", "--member"]), devnull) == 1
            @test redirect_stderr(() -> Enoch.main(["advect", "advect.toml", "--member", "4"]), devnull) == 1
            # Distributed: explicit task, or from the Slurm variables.
            @test quiet(() -> Enoch.main(["advect", "advect.toml", "--task", "2/2", "--parts", "3"])) == 0
            @test isfile("output/traj_S_m1_p2of3.nc") && !isfile("output/traj_S_m1_p1of3.nc")
            withenv("SLURM_PROCID" => "0", "SLURM_NTASKS" => "2") do
                @test quiet(() -> Enoch.main(["advect", "advect.toml", "--distribute", "--parts", "3"])) == 0
            end
            @test isfile("output/traj_S_m1_p1of3.nc") && isfile("output/traj_S_m1_p3of3.nc")
            withenv("SLURM_PROCID" => nothing, "SLURM_NTASKS" => nothing) do
                @test redirect_stderr(() -> Enoch.main(["advect", "advect.toml", "--distribute"]), devnull) == 1
            end
            @test redirect_stderr(() -> Enoch.main(["advect", "advect.toml", "--parts", "2"]), devnull) == 1
            @test redirect_stderr(() -> Enoch.main(["advect", "advect.toml", "--task", "1/2", "--part", "1/2",
                                                    "--parts", "2"]), devnull) == 1
        end
    end
end

@testset "progressive release and tracking duration" begin
    mktempdir() do dir
        cd(dir) do
            write_test_vortex("member01")
            # Release over 12 h, uniform on the 30-min clock; tracking 12 h.
            seed = Dict("seeding" => Dict("method" => "gaussian", "label" => "U", "rng_seed" => 2,
                                          "grid_file" => "member01/vortex_mesh_mask.nc"),
                        "gaussian" => Dict("center_lon_deg" => [0.0, 1.5], "center_lat_deg" => [45.0, 45.5],
                                           "sigma_deg" => 0.3, "particles_per_center" => 60,
                                           "release" => "uniform", "release_step_s" => 1800.0,
                                           "release_times_s" => [3600.0, 46800.0]))
            run_seeding(validate_parameters(seed, "seed"); verbose = false)
            s = read_particle_file("particles_U.nc")
            @test issorted(s.release_time) && length(s.id) == 120

            raw = Dict("input" => Dict{String, Any}("grid_file" => "member01/vortex_mesh_mask.nc",
                                                    "u_files" => "member01/vortex_grid_U*.nc",
                                                    "v_files" => "member01/vortex_grid_V*.nc",
                                                    "w_files" => "member01/vortex_grid_W*.nc"),
                       "ensemble" => Dict("members" => [1]),
                       "particles" => Dict("labels" => ["U"]),
                       "advection" => Dict("timestep_s" => 1800.0, "duration_s" => 172800.0,
                                           "tracking_duration_s" => 43200.0),
                       "diffusion" => Dict("kh_m2_s" => 20.0),
                       "output" => Dict{String, Any}("directory" => "out", "output_interval_s" => 10800.0))
            params = validate_parameters(raw, "advect")
            run_advection(params; verbose = false)

            # Same particles in memory, with the same tracking duration and noise.
            grid0 = read_grid("member01/vortex_mesh_mask.nc")
            _, vortex = build_vortex(test_vortex_params("unused"))
            times = [0.0, 43200.0, 86400.0, 129600.0, 172800.0]
            src(v) = ConstantRecords(vortex_field(vortex, grid0, v), times)
            p = Particles(s.lon, s.lat, s.depth; release_time = s.release_time)
            advect!(p, GriddedVelocity(grid0, src(:u), src(:v), src(:w)), grid0;
                    timestep_s = 1800.0, duration_s = 172800.0, max_age_s = 43200.0,
                    diffusion = random_walk(params["diffusion"], 1, "U"))
            @test count(==(COMPLETED), p.status) > 60 && all(in((COMPLETED, LOST_COAST, LOST_OPEN_BOUNDARY)), p.status)

            NCDataset("out/traj_U_m1.nc") do ds
                @test ds.dim["obs"] == 5 && ds.dim["trajectory"] == 120
                lon, time = ds["lon"].var[:, :], ds["time"].var[:, :]
                @test ds["status"].var[:] == p.status
                @test occursin("completed", ds["status"].attrib["flag_meanings"])
                @test lon[1, :] == s.lon                                    # obs 1 at release
                @test isequal(time, [isnan(lon[k, i]) ? NaN : s.release_time[i] + (k - 1) * 10800.0
                                     for k in 1:5, i in 1:120])
                done = p.status .== COMPLETED
                @test lon[5, done] == p.lon[done] && ds["lat"].var[5, done] == p.lat[done]
                @test all(isnan, lon[5, .!done]) && all(isnan, ds["time_lost"].var[done])
                @test ds.attrib["advection.tracking_duration_s"] == 43200.0
            end

            # Parts run over their own release period only (later start, earlier
            # end): joined, identical to the full run, diffusion included.
            @test run_steps(ReleaseSchedule(p, 0.0, 1800.0; max_age_s = 43200.0), 96) ==
                  (round(Int, minimum(s.release_time) / 1800), round(Int, maximum(s.release_time) / 1800) + 24)
            parts = [run_advection(params; part = k, nparts = 3, verbose = false)[1] for k in 1:3]
            full = NCDataset(d -> (d["lon"].var[:, :], d["time"].var[:, :], d["status"].var[:]), "out/traj_U_m1.nc")
            joined = [NCDataset(d -> (d["lon"].var[:, :], d["time"].var[:, :], d["status"].var[:]), f) for f in parts]
            @test isequal(full, (reduce(hcat, first.(joined)), reduce(hcat, getindex.(joined, 2)),
                                 reduce(vcat, last.(joined))))
            # Without background reading, and on the serial device: identical.
            raw["input"]["prefetch"] = false
            raw["output"]["directory"] = "out_noprefetch"
            run_advection(validate_parameters(raw, "advect"); verbose = false)
            raw["compute"] = Dict("device" => "serial")
            raw["output"]["directory"] = "out_serial"
            run_advection(validate_parameters(raw, "advect"); verbose = false)
            for d in ("out_noprefetch", "out_serial")
                @test isequal(full, NCDataset(d -> (d["lon"].var[:, :], d["time"].var[:, :], d["status"].var[:]),
                                              joinpath(d, "traj_U_m1.nc")))
            end
            delete!(raw, "compute")

            # Unordered particle file (reversed): all particles visited, whole
            # trajectories buffered; same trajectories (no diffusion: the noise
            # depends on the particle id, renumbered in the file).
            perm = 120:-1:1
            write_particle_file("particles_R.nc", (lon = s.lon[perm], lat = s.lat[perm], depth = s.depth[perm],
                                                   release_time = s.release_time[perm], source = s.source[perm]);
                                label = "R", time_origin = split(s.time_units, "since ")[2])
            raw["diffusion"]["kh_m2_s"] = 0.0
            raw["particles"]["labels"] = ["U", "R"]
            raw["output"]["directory"] = "out_nodiff"
            run_advection(validate_parameters(raw, "advect"); verbose = false)
            read3(f) = NCDataset(d -> (d["lon"].var[:, :], d["depth"].var[:, :], d["time"].var[:, :]), f)
            u, r = read3("out_nodiff/traj_U_m1.nc"), read3("out_nodiff/traj_R_m1.nc")
            @test all(isequal(a, b[:, perm]) for (a, b) in zip(u, r))

            # Errors: tracking duration not a multiple of the output interval;
            # without tracking duration, the output interval must divide the run.
            raw["advection"]["tracking_duration_s"] = 5400.0
            @test_throws ArgumentError run_advection(validate_parameters(raw, "advect"); verbose = false)
            raw["advection"]["tracking_duration_s"] = 0.0
            raw["advection"]["duration_s"] = 171000.0
            @test_throws ArgumentError run_advection(validate_parameters(raw, "advect"); verbose = false)
        end
    end
end

@testset "trajectory writer: blocks of observations per particle" begin
    # 6000 particles released one per step, 1100 observations each (one per
    # step): the buffer grows, holds 2 blocks of observations per particle
    # (not whole trajectories), and the window moves in several steps; values
    # encode (particle, observation).
    n, nobs = 6000, 1100
    p = Particles(zeros(n), zeros(n), zeros(n); release_time = 10.0 .* (1:n))
    p.status .= ACTIVE
    mktempdir() do dir
        path = joinpath(dir, "w.nc")
        w = open_trajectory_file(path, p, nobs; obs_interval_s = 10.0, time_units = "seconds since 2000-01-01")
        @test !w.by_obs && size(w.lon, 2) < n && size(w.lon, 1) == 16      # 2 blocks of 8 observations
        caps, firsts = Int[], Int[]
        for step in 1:(n + nobs - 1)
            for i in max(1, step - nobs + 1):min(n, step)
                k = step - i + 1
                p.lon[i] = i + 1e-4 * k
                record!(w, p, 10.0 * step, [i], k)
            end
            flush_done!(w, clamp(step - nobs + 1, 0, n))
            push!(caps, size(w.lon, 2)); push!(firsts, w.first_col)
        end
        @test length(unique(firsts)) > 3 && maximum(caps) < n          # several blocks, never all particles
        close_trajectory_file!(w, p)
        NCDataset(path) do ds
            @test ds["lon"].var[:, :] == [i + 1e-4 * k for k in 1:nobs, i in 1:n]
            @test ds["time"].var[:, :] == [10.0 * i + 10.0 * (k - 1) for k in 1:nobs, i in 1:n]
            @test ds.attrib["obs_interval_s"] == 10.0
        end
    end
end

@testset "trajectory writer: unordered release, tracers, observations not recorded" begin
    # Particles in random release order, groups of particles recorded per
    # observation as in the run loop; some lost (fill values after their
    # loss), the run stops before the last observations of the latest
    # particles. The file must hold exactly what was recorded.
    n, nobs, every = 700, 37, 3
    rng_perm = [mod(17i, n) + 1 for i in 1:n]           # a fixed permutation
    step0 = rng_perm .- 1                               # release step of each particle
    p = Particles(zeros(n), zeros(n), zeros(n); release_time = 5.0 .* step0)
    nsteps = 600                                        # particles released after step 600 - 108 lose observations
    lost_step = [i % 50 == 0 ? step0[i] + 40 : typemax(Int) for i in 1:n]
    expected_lon = fill(NaN, nobs, n)
    expected_tr = fill(NaN, nobs, n)
    mktempdir() do dir
        path = joinpath(dir, "u.nc")
        w = open_trajectory_file(path, p, nobs; obs_interval_s = 5.0 * every,
                                 time_units = "seconds since 2000-01-01",
                                 tracers = ["temp" => Dict{String, Any}("units" => "degC")])
        @test !w.by_obs && size(w.lon, 1) == 16
        for step in 0:nsteps
            for i in 1:n
                step >= step0[i] && step < lost_step[i] && (p.status[i] = ACTIVE)
                step >= lost_step[i] && (p.status[i] = LOST_COAST; p.time_lost[i] = 5.0 * lost_step[i])
            end
            groups = Dict{Int, Vector{Int}}()
            for i in 1:n
                age = step - step0[i]
                0 <= age <= (nobs - 1) * every && age % every == 0 || continue
                push!(get!(groups, age ÷ every + 1, Int[]), i)
            end
            for k in sort!(collect(keys(groups)))
                idx = groups[k]
                for i in idx
                    p.lon[i] = i + 1e-3 * k
                    if step <= lost_step[i]
                        expected_lon[k, i] = p.lon[i]
                        expected_tr[k, i] = -p.lon[i]
                    end
                end
                record!(w, p, 5.0 * step, idx, k, ([step <= lost_step[i] ? -p.lon[i] : NaN for i in idx],))
            end
            flush_done!(w, 0)                           # unordered: the window never moves
        end
        close_trajectory_file!(w, p)
        NCDataset(path) do ds
            @test isequal(ds["lon"].var[:, :], expected_lon)
            @test isequal(ds["temp"].var[:, :], expected_tr)
            t = ds["time"].var[:, :]
            @test isequal(t, [isnan(expected_lon[k, i]) ? NaN : 5.0 * step0[i] + 15.0 * (k - 1)
                              for k in 1:nobs, i in 1:n])
            @test count(isnan, expected_lon) > n             # observations missing (lost, end of run)
        end
    end
end
