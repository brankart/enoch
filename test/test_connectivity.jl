# Connectivity counts (src/Connectivity, src/Run/connectivity_run.jl).
using Enoch: DestinationCells, segment_cells, cell_coordinates, state_cell_coordinates, destination,
             ConnectivityBins, release_bin, delay_bin, ConnectivityCounts, CountBuffer, ParticlePath, add_particle!,
             new_stamps, ocean_cell,
             merge_counts!, run_connectivity, add_trajectory_file!, trajectory_run_info, connectivity_bins,
             RegularLonLatCGrid, RotatedFrame, rotated_lonlat_cgrid, grid_lonlat, grid_state,
             validate_parameters, run_seeding, run_advection, read_grid, ParameterError,
             NOT_RELEASED, ACTIVE, LOST_COAST, COMPLETED
using NCDatasets
using Random

# Cells crossed by a segment, from dense sampling: (I, J, first sample fraction).
function sampled_cells(c, u0, v0, u1, v1; n = 200_000)
    seen = Tuple{Int, Int, Float64}[]
    for k in 0:n
        s = k / n
        I, J = destination(c, u0 + s * (u1 - u0), v0 + s * (v1 - v0))
        I > 0 && !any(x -> x[1] == I && x[2] == J, seen) && push!(seen, (I, J, s))
    end
    return seen
end

function traversed_cells(c, u0, v0, u1, v1; max_cells = 50)
    out = Tuple{Int, Int, Float64}[]
    ok = segment_cells((I, J, s) -> push!(out, (I, J, s)), c, u0, v0, u1, v1; max_cells)
    return ok, out
end

@testset "connectivity" begin
    # 10 × 8 T cells of 1°, T point (i, j) at lon i − 1, lat j − 1: u = lon + 1.
    g = RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 9.0, lat_min_deg = 0.0, lat_max_deg = 7.0,
                             dlon_deg = 1.0, dlat_deg = 1.0, nz = 1, depth_max_m = 10.0, land_border = false)

    @testset "cells and segment traversal" begin
        c = DestinationCells(g)
        @test (c.nx, c.ny, c.levels[1].nbx, c.levels[1].nby) == (10, 8, 10, 8) && all(c.ocean) &&
              all(==(1), c.levels[1].ocean_cells)
        @test ocean_cell(c, 3.49, 5.0) == (3, 5)
        @test cell_coordinates(g, 2.3, 4.0) == (3.3, 5.0) && state_cell_coordinates(g, 2.3, 4.0) == (3.3, 5.0)
        @test destination(c, 3.49, 5.0) == (3, 5) && destination(c, 3.5, 5.0) == (4, 5)
        @test destination(c, 0.4, 5.0) == (0, 0) && destination(c, NaN, 1.0) == (0, 0)   # outside
        # Exact entries: (1, 1) → (3.2, 1).
        ok, cells = traversed_cells(c, 1.0, 1.0, 3.2, 1.0)
        @test ok && [x[1:2] for x in cells] == [(1, 1), (2, 1), (3, 1)]
        @test [x[3] for x in cells] ≈ [0.0, 0.5 / 2.2, 1.5 / 2.2]
        ok, cells = traversed_cells(c, 3.2, 1.0, 1.0, 1.0)                      # reversed
        @test [x[1:2] for x in cells] == [(3, 1), (2, 1), (1, 1)] && [x[3] for x in cells] ≈ [0.0, 0.7 / 2.2, 1.7 / 2.2]
        # Random segments: same cells, in the same order, entry within the sampling step.
        rng = Xoshiro(3)
        for _ in 1:200
            u0, v0 = 1 + 9 * rand(rng), 1 + 7 * rand(rng)
            u1, v1 = u0 + 6 * (rand(rng) - 0.5), v0 + 6 * (rand(rng) - 0.5)
            ok, cells = traversed_cells(c, u0, v0, u1, v1)
            ref = sampled_cells(c, u0, v0, u1, v1)
            @test ok && [x[1:2] for x in cells] == [x[1:2] for x in ref]
            @test maximum(abs.([x[3] for x in cells] .- [x[3] for x in ref]); init = 0.0) <= 1e-5
        end
        # Land cells and cells outside the grid are skipped; blocks of 2 × 2.
        land = deepcopy(g); land.tmask[2, 1, 1] = 0
        cl = DestinationCells(land)
        @test [x[1:2] for x in traversed_cells(cl, 1.0, 1.0, 3.2, 1.0)[2]] == [(1, 1), (3, 1)]
        @test [x[1:2] for x in traversed_cells(c, -1.0, 1.0, 1.2, 1.0)[2]] == [(1, 1)]
        cb = DestinationCells(land; blocks = [2, 1])
        l2 = cb.levels[1]
        @test (l2.nbx, l2.nby) == (5, 4) && l2.ocean_cells[1, 1] == 3 && l2.ocean_cells[2, 1] == 4
        @test l2.lon[1, 1] ≈ 0.5 && l2.lat[2, 3] ≈ 4.5 && cb.levels[2].block == 1
        @test destination(cb, 3.2, 1.0) == (2, 1) && destination(cb, 3.2, 1.0, 2) == (3, 1)
        @test destination(cb, 2.0, 1.0) == (0, 0)                                  # land cell
        @test_throws ArgumentError DestinationCells(g; blocks = [2, 2])
        @test_throws ArgumentError DestinationCells(g; blocks = Int[])
        # Implausible jump: not followed.
        @test traversed_cells(c, 1.0, 1.0, 9.0, 8.0; max_cells = 5) == (false, [])
        # Curvilinear grid: cell coordinates are the fractional T indices.
        r = rotated_lonlat_cgrid(RotatedFrame(0.0, 45.0, 30.0); lon_min_deg = -2.0, lon_max_deg = 2.0,
                                 lat_min_deg = -2.0, lat_max_deg = 2.0, dlon_deg = 0.25, dlat_deg = 0.25,
                                 nz = 1, depth_max_m = 10.0)
        for (ξ, η) in ((3.3, 4.7), (10.0, 2.5))
            u, v = cell_coordinates(r, grid_lonlat(r, ξ, η)...)
            @test u ≈ ξ atol = 1e-9
            @test v ≈ η atol = 1e-9
            @test state_cell_coordinates(r, ξ, η) == (ξ, η)
        end
    end

    @testset "bins" begin
        b = ConnectivityBins(0.0, "forward", 100.0, 10.0, 40.0, 3)
        @test b.nd == 4
        @test release_bin(b, 0.0) == 1 && release_bin(b, 99.99) == 1 && release_bin(b, 100.0) == 2
        @test release_bin(b, 100.0 - 1e-8) == 2 && release_bin(b, 300.0) == 0 && release_bin(b, -1.0) == 0
        @test delay_bin(b, 0.0) == 1 && delay_bin(b, 10.0) == 1 && delay_bin(b, 10.001) == 2
        @test delay_bin(b, 40.0) == 4 && delay_bin(b, 40.1) == 0
        bb = ConnectivityBins(1000.0, "backward", 100.0, 10.0, 40.0, 3)
        @test release_bin(bb, 1000.0) == 1 && release_bin(bb, 900.0) == 2 && release_bin(bb, 1001.0) == 0
        @test_throws ArgumentError ConnectivityBins(0.0, "forward", 100.0, 15.0, 40.0, 3)
    end

    @testset "counts of single particles" begin
        c = DestinationCells(g)
        bins = ConnectivityBins(0.0, "forward", 100.0, 10.0, 40.0, 3)
        new() = ConnectivityCounts(c, 3, 4; occupancy = true)
        acc = new()
        stamp = new_stamps(c)
        lat = fill(2.0, 5)
        time = 100.0 .+ 10.0 .* (0:4)
        # Released at 100 s (bin 2), positions along lat 2 (v = 3), every 10 s.
        p1 = ParticlePath([2.0, 3.0, 5.0, 5.2, 5.4], lat, collect(time), 100.0, COMPLETED, NaN, NaN, NaN)
        add_particle!(acc, stamp, 1, c, g, bins, p1; obs_interval_s = 10.0, occupancy_every = 1)
        # Cells (u = lon + 1): 3 at 0 s, 4 at 5 s, 5 at 12.5 s, 6 at 17.5 s.
        @test findall(!iszero, acc.first_arrival[1]) ==
              CartesianIndex.([(3, 3, 2, 1), (4, 3, 2, 1), (5, 3, 2, 2), (6, 3, 2, 2)])
        occ = acc.occupancy[1]
        @test occ[4, 3, 2, 1] == 1 && occ[6, 3, 2, 2] == occ[6, 3, 2, 4] == 1
        @test sum(occ) == 4 && acc.released == [0, 1, 0] && acc.incomplete == [0, 0, 0]
        # Blocks of 2 × 2 in the same pass: first arrival in the block (cells 3, 4 →
        # block 2 at 0 s; cells 5, 6 → block 3 at 12.5 s), not the sum over its cells.
        c12 = DestinationCells(g; blocks = [1, 2])
        a12 = ConnectivityCounts(c12, 3, 4; occupancy = true)
        add_particle!(a12, new_stamps(c12), 1, c12, g, bins, p1; obs_interval_s = 10.0, occupancy_every = 1)
        @test a12.first_arrival[1] == acc.first_arrival[1] && a12.occupancy[1] == occ
        @test findall(!iszero, a12.first_arrival[2]) == CartesianIndex.([(2, 2, 2, 1), (3, 2, 2, 2)])
        @test sum(a12.first_arrival[2]) == 2 && sum(a12.occupancy[2]) == 4 && a12.occupancy[2][3, 2, 2, 4] == 1
        # Points only: cell 5 (crossed between observations) is missed.
        pts = ConnectivityCounts(c, 3, 4)
        add_particle!(pts, new_stamps(c), 1, c, g, bins, p1; obs_interval_s = 10.0, detection = "points")
        @test findall(!iszero, pts.first_arrival[1]) == CartesianIndex.([(3, 3, 2, 1), (4, 3, 2, 1), (6, 3, 2, 2)])
        # Coming back to a cell: counted once (stamp of the particle).
        p2 = ParticlePath([2.0, 3.0, 2.0, 3.0, 2.0], lat, collect(time), 100.0, COMPLETED, NaN, NaN, NaN)
        add_particle!(acc, stamp, 2, c, g, bins, p2; obs_interval_s = 10.0)
        @test acc.first_arrival[1][3, 3, 2, 1] == 2 && acc.first_arrival[1][4, 3, 2, 1] == 2 && sum(acc.first_arrival[1]) == 6
        # Lost between observations: path to the loss position; lost count.
        p3 = ParticlePath([2.0, 3.0, 5.0, NaN, NaN], lat, collect(time), 100.0, LOST_COAST, 125.0, 6.9, 2.0)
        a3 = new()
        add_particle!(a3, new_stamps(c), 1, c, g, bins, p3; obs_interval_s = 10.0)
        @test a3.first_arrival[1][7, 3, 2, 3] == 1 && a3.first_arrival[1][8, 3, 2, 3] == 1      # 21.3 s, 23.9 s
        @test a3.lost == [0 0 0 0; 0 0 1 0; 0 0 0 0] && a3.incomplete == [0, 0, 0]
        # Followed for less than max_delay without loss: incomplete; release bin 3.
        p4 = ParticlePath([2.0, 3.0, NaN, NaN, NaN], lat, collect(time) .+ 100, 200.0, ACTIVE, NaN, NaN, NaN)
        add_particle!(a3, new_stamps(c), 1, c, g, bins, p4; obs_interval_s = 10.0)
        @test a3.released == [0, 1, 1] && a3.incomplete == [0, 0, 1] && a3.first_arrival[1][3, 3, 3, 1] == 1
        # Not released, or released outside the bins: not counted.
        p5 = ParticlePath(fill(NaN, 5), lat, fill(NaN, 5), 150.0, NOT_RELEASED, NaN, NaN, NaN)
        add_particle!(a3, new_stamps(c), 1, c, g, bins, p5; obs_interval_s = 10.0)
        p5b = ParticlePath(fill(2.0, 5), lat, collect(time) .+ 400, 500.0, ACTIVE, NaN, NaN, NaN)
        add_particle!(a3, new_stamps(c), 1, c, g, bins, p5b; obs_interval_s = 10.0)
        @test a3.released == [0, 1, 1]
        # Corrupted position (jump of 195 cells): segments to and from it not followed.
        p6 = ParticlePath([2.0, 3.0, 5.0, 200.0, 5.4], lat, collect(time), 100.0, COMPLETED, NaN, NaN, NaN)
        a6 = new()
        add_particle!(a6, new_stamps(c), 1, c, g, bins, p6; obs_interval_s = 10.0)
        @test a6.rejected[] == 2 && sum(a6.first_arrival[1]) == 4
        # Increment buffer (threads): same totals once merged.
        buf = CountBuffer(c, 3, 4; occupancy = true)
        stamp = new_stamps(c)
        for (id, p) in enumerate((p1, p2, p3, p4, p5, p6))
            add_particle!(buf, stamp, id, c, g, bins, p; obs_interval_s = 10.0, occupancy_every = 1)
        end
        tot, direct = new(), new()
        stamp = new_stamps(c)
        for (id, p) in enumerate((p1, p2, p3, p4, p5, p6))
            add_particle!(direct, stamp, id, c, g, bins, p; obs_interval_s = 10.0, occupancy_every = 1)
        end
        merge_counts!(tot, buf)
        @test all(f -> getfield(tot, f) == getfield(direct, f), (:first_arrival, :occupancy, :released, :lost, :incomplete))
        @test tot.rejected[] == direct.rejected[] == 2 && length(buf.arrivals[1]) == sum(direct.first_arrival[1])
    end

    @testset "from trajectory files" begin
        mktempdir() do dir
            cd(dir) do
                write_test_vortex("member01")
                seed = Dict("seeding" => Dict("method" => "gaussian", "label" => "U", "rng_seed" => 4,
                                              "grid_file" => "member01/vortex_mesh_mask.nc"),
                            "gaussian" => Dict("center_lon_deg" => [0.0, 2.6], "center_lat_deg" => [45.0, 45.5],
                                               "sigma_deg" => 0.3, "particles_per_center" => 150,
                                               "release" => "uniform", "release_step_s" => 1800.0,
                                               "release_times_s" => [0.0, 86400.0]))
                run_seeding(validate_parameters(seed, "seed"); verbose = false)
                raw = Dict("input" => Dict{String, Any}("grid_file" => "member01/vortex_mesh_mask.nc",
                                                        "u_files" => "member01/vortex_grid_U*.nc",
                                                        "v_files" => "member01/vortex_grid_V*.nc",
                                                        "w_files" => "member01/vortex_grid_W*.nc"),
                           "ensemble" => Dict("members" => [1]),
                           "particles" => Dict("labels" => ["U"]),
                           "advection" => Dict("timestep_s" => 1800.0, "duration_s" => 172800.0,
                                               "tracking_duration_s" => 86400.0),
                           "diffusion" => Dict("kh_m2_s" => 50.0),
                           "boundaries" => Dict("coast" => "lost"),          # losses exercise the path to the loss position
                           "output" => Dict{String, Any}("directory" => "traj", "output_interval_s" => 10800.0))
                params = validate_parameters(raw, "advect")
                run_advection(params; verbose = false)
                run_advection(params; nparts = 3, task = (1, 1), verbose = false)        # 3 part files

                conn = Dict("input" => Dict{String, Any}("trajectory_files" => "traj/traj_{label}_m{member}.nc",
                                                         "grid_file" => "member01/vortex_mesh_mask.nc"),
                            "ensemble" => Dict("members" => [1]),
                            "particles" => Dict("labels" => ["U"]),
                            "connectivity" => Dict{String, Any}("release_bin_s" => 21600.0, "delay_bin_s" => 10800.0,
                                                                "max_delay_s" => 86400.0, "occupancy" => true,
                                                                "cell_block" => [1, 3]),
                            "output" => Dict{String, Any}("directory" => "conn"))
                cp_ = validate_parameters(conn, "connectivity")
                path = only(run_connectivity(cp_; verbose = false))
                @test path == "conn/conn_U_m1.nc"
                read_all(f) = NCDataset(f) do ds
                    Dict(v => Array(ds[v].var) for v in keys(ds) if !startswith(v, "release_") && v != "delay_end")
                end
                full = read_all(path)
                # Bins: run of 2 days / 6 h = 8 release bins (4 with releases), 8 delay bins.
                @test size(full["first_arrival_b1"]) == (61, 61, 8, 8) && size(full["first_arrival_b3"]) == (21, 21, 8, 8)
                @test full["released"] == [75, 75, 75, 75, 0, 0, 0, 0] || sum(full["released"]) == 300

                # Independent reference from the file: dense sampling of each
                # segment (and of the path to the loss position), first arrival
                # per destination, binned.
                grid = read_grid("member01/vortex_mesh_mask.nc")
                c = DestinationCells(grid)
                c13 = DestinationCells(grid; blocks = [1, 3])
                ref = zeros(Int32, size(full["first_arrival_b1"]))
                ref3 = zeros(Int32, size(full["first_arrival_b3"]))           # blocks of 3 × 3: min over cells
                occ = zeros(Int32, size(full["occupancy_b1"]))
                rel, lost, inc = zeros(Int, 8), zeros(Int, 8, 8), zeros(Int, 8)
                NCDataset("traj/traj_U_m1.nc") do ds
                    lon, lat, t = ds["lon"].var[:, :], ds["lat"].var[:, :], ds["time"].var[:, :]
                    r, st = ds["release_time"].var[:], ds["status"].var[:]
                    tl, ll, pl = ds["time_lost"].var[:], ds["lon_lost"].var[:], ds["lat_lost"].var[:]
                    for i in axes(lon, 2)
                        b = floor(Int, r[i] / 21600) + 1
                        rel[b] += 1
                        first = Dict{Tuple{Int, Int}, Float64}()
                        pts = [(lon[k, i], lat[k, i], t[k, i]) for k in axes(lon, 1) if isfinite(lon[k, i])]
                        st[i] in (2, 3, 4) && tl[i] > pts[end][3] && push!(pts, (ll[i], pl[i], tl[i]))
                        for k in eachindex(pts)
                            (u1, v1) = cell_coordinates(grid, pts[k][1], pts[k][2])
                            (u0, v0, t0) = k == 1 ? (u1, v1, pts[1][3]) : (cell_coordinates(grid, pts[k-1][1], pts[k-1][2])..., pts[k-1][3])
                            for (I, J, s) in sampled_cells(c, u0, v0, u1, v1; n = 2000)
                                get!(first, (I, J), t0 + s * (pts[k][3] - t0))
                            end
                        end
                        first3 = Dict{Tuple{Int, Int}, Float64}()
                        for ((I, J), ta) in first
                            τ = ta - r[i]
                            τ <= 86400 * (1 + 1e-12) && (ref[I, J, b, clamp(ceil(Int, τ / 10800 - 1e-9), 1, 8)] += 1)
                            key = (div(I - 1, 3) + 1, div(J - 1, 3) + 1)
                            first3[key] = min(get(first3, key, Inf), ta)
                        end
                        for ((I, J), ta) in first3
                            τ = ta - r[i]
                            τ <= 86400 * (1 + 1e-12) && (ref3[I, J, b, clamp(ceil(Int, τ / 10800 - 1e-9), 1, 8)] += 1)
                        end
                        for a in 1:8
                            k = a + 1
                            if isfinite(lon[k, i])
                                I, J = destination(c, cell_coordinates(grid, lon[k, i], lat[k, i])...)
                                I > 0 && (occ[I, J, b, a] += 1)
                            end
                        end
                        st[i] in (2, 3, 4) && (lost[b, clamp(ceil(Int, (tl[i] - r[i]) / 10800 - 1e-9), 1, 8)] += 1)
                        st[i] == ACTIVE && (inc[b] += 1)
                    end
                end
                @test full["released"] == rel && full["lost"] == lost && full["incomplete"] == inc
                @test sum(lost) > 0 && sum(inc) == 0     # losses near the land border; last release + 1 day < end
                @test full["occupancy_b1"] == occ
                # Occupancy aggregates exactly over cells (one cell per particle at a time).
                agg(A) = [sum(A[3I-2:min(3I, 61), 3J-2:min(3J, 61), b, a]) for I in 1:21, J in 1:21, b in 1:8, a in 1:8]
                @test full["occupancy_b3"] == agg(occ)
                # Sampling every 1/2000 of a segment can only miss corner cuts or
                # shift an entry across a bin boundary: nearly all counts equal.
                d = full["first_arrival_b1"] .- ref
                @test sum(abs, d) <= 0.002 * sum(ref) && sum(ref) > 5 * sum(rel)    # several destinations per particle
                @test all(>=(0), sum(full["first_arrival_b1"]; dims = 4) .- sum(ref; dims = 4))   # reference ⊆ traversal
                # Blocks: first arrival in the block, identical to the reference; not
                # the sum of the cell counts (which counts a particle several times).
                @test sum(abs, full["first_arrival_b3"] .- ref3) <= 0.002 * sum(ref3) && sum(ref3) > 0
                @test sum(agg(full["first_arrival_b1"])) > 1.5 * sum(full["first_arrival_b3"])
                @test all(agg(full["first_arrival_b1"]) .>= full["first_arrival_b3"])

                # Same counts from the 3 part files; and whatever the blocks and chunks.
                conn["input"]["trajectory_files"] = "traj/traj_{label}_m{member}_p*of3.nc"
                conn["output"]["directory"] = "conn_parts"
                parts = read_all(only(run_connectivity(validate_parameters(conn, "connectivity"); verbose = false)))
                @test parts == full
                info = NCDataset(ds -> trajectory_run_info(ds, "traj/traj_U_m1.nc"), "traj/traj_U_m1.nc")
                bins = connectivity_bins(cp_["connectivity"], info)
                for (block, nchunks) in ((7, 1), (50, 5), (1000, 3))
                    acc = ConnectivityCounts(c13, bins.nb, bins.nd; occupancy = true)
                    add_trajectory_file!(acc, "traj/traj_U_m1.nc", c13, grid, bins, cp_["connectivity"], info, 1;
                                         block, nchunks)
                    @test acc.first_arrival == [full["first_arrival_b1"], full["first_arrival_b3"]]
                    @test acc.occupancy == [full["occupancy_b1"], full["occupancy_b3"]]
                end
                # Points: fewer arrivals than segments.
                conn["input"]["trajectory_files"] = "traj/traj_{label}_m{member}.nc"
                conn["connectivity"]["detection"] = "points"
                conn["output"]["directory"] = "conn_points"
                pts = read_all(only(run_connectivity(validate_parameters(conn, "connectivity"); verbose = false)))
                @test sum(pts["first_arrival_b1"]) < sum(full["first_arrival_b1"]) && pts["released"] == full["released"]
                # One block size alone: same counts as in the multi-size pass.
                conn["connectivity"]["detection"] = "segments"
                conn["connectivity"]["cell_block"] = [3]
                conn["output"]["directory"] = "conn_b3"
                alone = read_all(only(run_connectivity(validate_parameters(conn, "connectivity"); verbose = false)))
                @test alone["first_arrival_b3"] == full["first_arrival_b3"] && !haskey(alone, "first_arrival_b1")
                conn["connectivity"]["cell_block"] = [1, 3]
                NCDataset(path) do ds
                    @test ds.attrib["connectivity.detection"] == "segments" && ds.attrib["trajectories.obs_interval_s"] == 10800.0
                    @test ds["release_start"].var[:] == 21600.0 .* (0:7) && ds["delay_end"].var[:] == 10800.0 .* (1:8)
                    @test ds.attrib["rejected_segments"] == 0
                end

                # Distributed tasks: (member, label) units round robin; task 2 of 2 has none here.
                @test run_connectivity(cp_; task = (2, 2), verbose = false) == String[]
                tp = deepcopy(conn); tp["output"]["directory"] = "conn_task"; tp["connectivity"]["detection"] = "segments"
                @test run_connectivity(validate_parameters(tp, "connectivity"); task = (1, 2), verbose = false) ==
                      ["conn_task/conn_U_m1.nc"]
                # Errors.
                conn["connectivity"]["detection"] = "segments"
                bad(k, v) = (b = deepcopy(conn); b["connectivity"][k] = v; b["output"]["directory"] = "bad";
                             validate_parameters(b, "connectivity"))
                @test_throws ArgumentError run_connectivity(bad("max_delay_s", 2 * 86400.0); verbose = false)  # > tracking
                @test_throws ArgumentError run_connectivity(bad("release_bin_s", 1000.0); verbose = false)    # not on the clock
                @test_throws ArgumentError run_connectivity(bad("delay_bin_s", 5400.0); verbose = false)      # occupancy: not an output multiple
                @test_throws ParameterError bad("cell_block", [0])
                @test_throws ParameterError bad("cell_block", [1, 1])
                @test_throws ParameterError bad("cell_block", Int[])
                @test_throws ArgumentError run_connectivity(cp_; verbose = false)                             # output exists
                b2 = deepcopy(conn); b2["ensemble"]["members"] = [2]; b2["input"]["trajectory_files"] = "traj/traj_{label}_m1.nc"
                b2["output"]["directory"] = "bad2"
                @test_throws ArgumentError run_connectivity(validate_parameters(b2, "connectivity"); verbose = false)  # member attribute
                # Corrupted latitude (as found in a transferred file): reported, not followed.
                cp("traj/traj_U_m1.nc", "traj_bad.nc")
                NCDataset("traj_bad.nc", "a") do ds
                    ds["lat"].var[4, 10] = 0.0
                end
                b3 = deepcopy(conn); b3["input"]["trajectory_files"] = "traj_bad.nc"; b3["output"]["directory"] = "bad3"
                pb = only(run_connectivity(validate_parameters(b3, "connectivity"); verbose = false))
                @test NCDataset(ds -> ds.attrib["rejected_segments"], pb) == 2
            end
        end
    end
end
