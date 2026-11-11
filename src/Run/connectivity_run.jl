# `enoch connectivity`: connectivity counts from trajectory files, one output
# file per (member, label) (definitions: src/Connectivity/counts.jl).
#
# Input: the trajectory files of the member and label (all parts), written
# by `enoch advect` with time(trajectory, obs). Release bins start at the
# start of the advection run (attribute advection.start_time_s) and cover
# its duration; all files of a (member, label) must come from the same run
# configuration (checked).
# Work: particles are read in blocks; each block is split among the threads;
# each thread records its increments (CountBuffer), added to the totals after
# the block.

const CONNECTIVITY_SCHEMA = ParameterSchema(
    "connectivity",
    "Connectivity counts (first arrival in destination cells) from trajectory files.",
    [
        "input" => [
            ParameterSpec("trajectory_files", String, REQUIRED;
                          description = "trajectory file pattern: {label}, {member} replaced, '*' allowed " *
                                        "in the file name (e.g. \"output/traj_{label}_m{member}_p*.nc\", " *
                                        "or \"output/traj_{label}_m{member}.nc\" without parts)"),
            ParameterSpec("grid_file", String, REQUIRED; description = "model grid file used by the advection"),
            ParameterSpec("grid_type", String, "regular_lonlat"; allowed = GRID_TYPES,
                          description = "type of model grid"),
            ParameterSpec("vertical_file", String, "";
                          description = "croco only: file with the s-coordinate parameters (needed to read the grid)"),
        ],
        "ensemble" => [
            ParameterSpec("members", Vector{Int}, [1]; bounds = (0, 10^9), description = "ensemble member numbers"),
            ParameterSpec("member_digits", Int, 0; bounds = (0, 9),
                          description = "zero-padding of {member} in file names (0 = none)"),
        ],
        "particles" => [
            ParameterSpec("labels", Vector{String}, ["release"]; description = "labels of the particle sets"),
        ],
        "connectivity" => [
            ParameterSpec("destination", String, "cells"; allowed = ["cells"],
                          description = "destinations: disjoint blocks of model cells"),
            ParameterSpec("cell_block", Vector{Int}, [1]; bounds = (1, 10^4),
                          description = "block sizes n, counted in one pass: destination = block of n × n model " *
                                        "T cells (ocean cells only); e.g. [1, 3, 10]; output variables *_b<n>"),
            ParameterSpec("detection", String, "segments"; allowed = ["segments", "points"],
                          description = "segments: cells crossed between two observations (straight in grid " *
                                        "index space, uniform in time); points: cells of the observed positions only"),
            ParameterSpec("release_bin_s", Float64, 432000.0; units = "s", bounds = (1e-6, 1e12),
                          description = "width of the release bins (multiple of the advection time step)"),
            ParameterSpec("delay_bin_s", Float64, 432000.0; units = "s", bounds = (1e-6, 1e12),
                          description = "width of the delay bins"),
            ParameterSpec("max_delay_s", Float64, 15552000.0; units = "s", bounds = (1e-6, 1e12),
                          description = "maximum delay (multiple of delay_bin_s, at most the tracking duration)"),
            ParameterSpec("occupancy", Bool, false;
                          description = "also count the particles in each destination at ages k × delay_bin_s " *
                                        "(delay_bin_s multiple of the output interval)"),
            ParameterSpec("max_segment_cells", Int, 50; bounds = (1, 10^6),
                          description = "segments crossing more cells are not followed (implausible jump: " *
                                        "corrupted input), and counted"),
        ],
        "output" => [
            ParameterSpec("directory", String, "connectivity"; description = "output directory"),
            ParameterSpec("prefix", String, "conn"; description = "prefix of the output file names"),
            ParameterSpec("deflate_level", Int, 1; bounds = (0, 9),
                          description = "NetCDF compression level (counts are mostly zeros)"),
            ParameterSpec("overwrite", Bool, false; description = "overwrite existing output files"),
        ],
    ];
    checks = [
        p -> isempty(p["ensemble"]["members"]) ? "[ensemble] members is empty" : nothing,
        p -> isempty(p["particles"]["labels"]) ? "[particles] labels is empty" : nothing,
        p -> isempty(p["connectivity"]["cell_block"]) ? "[connectivity] cell_block is empty" :
             allunique(p["connectivity"]["cell_block"]) ? nothing : "[connectivity] cell_block values must be distinct",
        p -> occursin(r"^[A-Za-z0-9_.-]+$", p["output"]["prefix"]) ? nothing :
             "[output] prefix may only contain letters, digits, '_', '.', '-'",
    ],
)

register_schema!(CONNECTIVITY_SCHEMA)

# Run attributes that must agree between the files of one (member, label).
const RUN_ATTRIBUTES = ("advection.start_time_s", "advection.duration_s", "advection.direction",
                        "advection.timestep_s", "advection.tracking_duration_s", "obs_interval_s")

"""Run attributes and time units of a trajectory file (checks the layout)."""
function trajectory_run_info(ds, path)
    haskey(ds, "time") && dimnames(ds["time"]) == ("obs", "trajectory") ||
        throw(ArgumentError("$path: time(trajectory, obs) not found (trajectory file written before " *
                            "the layout of INSTRUCT9c?)"))
    for name in RUN_ATTRIBUTES
        haskey(ds.attrib, name) || throw(ArgumentError("$path: global attribute $name missing"))
    end
    info = Dict{String, Any}(name => ds.attrib[name] for name in RUN_ATTRIBUTES)
    info["time_units"] = ds["time"].attrib["units"]
    return info
end

"""
    run_connectivity(params; members = nothing, labels = nothing, task = nothing,
                     verbose = true) -> Vector{String}

Connectivity counts of every (member, label) unit (or of this task's units
with `task = (k, N)`, round robin as in `enoch advect --distribute`).
Returns the output files written.
"""
function run_connectivity(params; members = nothing, labels = nothing, task = nothing, verbose = true)
    members = members === nothing ? params["ensemble"]["members"] : members
    labels = labels === nothing ? params["particles"]["labels"] : labels
    units = [(m, l) for m in members for l in labels]
    task === nothing || (units = task_units(units, task...))
    if verbose && task !== nothing
        println("task $(task[1])/$(task[2]): ", isempty(units) ? "no work unit" :
                join(("member $m label $l" for (m, l) in units), ", "))
        flush(stdout)
    end
    isempty(units) && return String[]
    inp, con = params["input"], params["connectivity"]
    grid = read_grid(inp["grid_file"]; grid_type = inp["grid_type"], vertical_file = inp["vertical_file"])
    cells = DestinationCells(grid; blocks = con["cell_block"])
    return [connectivity_unit(params, grid, cells, m, l; verbose) for (m, l) in units]
end

function connectivity_path(params, member, label)
    out = params["output"]
    name = "$(out["prefix"])_$(label)_m$(member_string(member, params["ensemble"]["member_digits"])).nc"
    return joinpath(out["directory"], name)
end

function connectivity_unit(params, grid, cells, member, label; verbose = true)
    con, out = params["connectivity"], params["output"]
    pattern = replace(params["input"]["trajectory_files"], "{label}" => label)
    files = member_files(pattern, member, params["ensemble"]["member_digits"])
    path = connectivity_path(params, member, label)
    check_writable_later = isfile(path) && !out["overwrite"]
    check_writable_later && throw(ArgumentError("output file exists (set overwrite = true): $path"))
    elapsed = @elapsed begin
        # Run attributes: identical in all files.
        infos = map(files) do f
            NCDataset(f) do ds
                info = trajectory_run_info(ds, f)
                for (key, value) in (("member", member), ("label", label))
                    haskey(ds.attrib, key) && string(ds.attrib[key]) != string(value) &&
                        throw(ArgumentError("$f: $key = $(ds.attrib[key]), expected $value"))
                end
                info
            end
        end
        for (f, info) in zip(files, infos)
            info == infos[1] || throw(ArgumentError("$f: run attributes differ from $(files[1]) " *
                                                    "(files of different runs?)"))
        end
        info = infos[1]
        bins = connectivity_bins(con, info)
        occupancy_every = 0
        if con["occupancy"]
            occupancy_every = round(Int, con["delay_bin_s"] / abs(info["obs_interval_s"]))
            occupancy_every >= 1 && abs(occupancy_every * abs(info["obs_interval_s"]) - con["delay_bin_s"]) <=
                1e-9 * con["delay_bin_s"] ||
                throw(ArgumentError("occupancy needs delay_bin_s to be a multiple of the output interval " *
                                    "($(abs(info["obs_interval_s"])) s)"))
        end
        counts = ConnectivityCounts(cells, bins.nb, bins.nd; occupancy = con["occupancy"])
        nparticles = 0
        for f in files
            nparticles += add_trajectory_file!(counts, f, cells, grid, bins, con, info, occupancy_every)
        end
        write_connectivity(path, counts, cells, bins, params, member, label, files, info)
    end
    if verbose
        println("member $member, label $label: $(length(files)) file(s), $nparticles particles, ",
                "$(sum(counts.released)) released in $(bins.nb) release bins, ",
                "destinations reached: ", join(("$(count(>(0), sum(fa; dims = (3, 4)))) (block $(l.block))"
                                                for (fa, l) in zip(counts.first_arrival, cells.levels)), ", "), ", ",
                "$(seconds_string(elapsed)) -> $path")
        counts.rejected[] > 0 &&
            println("  warning: $(counts.rejected[]) segments longer than $(con["max_segment_cells"]) cells ",
                    "not followed (corrupted positions?)")
        flush(stdout)
    end
    counts.rejected[] > 0 &&
        @warn "member $member, label $label: $(counts.rejected[]) implausible segments not followed"
    return path
end

function connectivity_bins(con, info)
    dt = info["advection.timestep_s"]
    k = round(Int, con["release_bin_s"] / dt)
    k >= 1 && abs(k * dt - con["release_bin_s"]) <= 1e-9 * con["release_bin_s"] ||
        throw(ArgumentError("release_bin_s must be a multiple of the advection time step ($dt s)"))
    tracking = info["advection.tracking_duration_s"]
    tracking = tracking > 0 ? tracking : info["advection.duration_s"]
    con["max_delay_s"] <= tracking * (1 + 1e-12) ||
        throw(ArgumentError("max_delay_s = $(con["max_delay_s"]) s exceeds the tracking duration of the " *
                            "trajectories ($tracking s)"))
    nb = max(ceil(Int, info["advection.duration_s"] / con["release_bin_s"] - 1e-9), 1)
    return ConnectivityBins(info["advection.start_time_s"], info["advection.direction"],
                            con["release_bin_s"], con["delay_bin_s"], con["max_delay_s"], nb)
end

const CONNECTIVITY_BLOCK = 2^16        # particles read at once

# Add the particles of one trajectory file; returns their number.
# `block` (particles read at once) and `nchunks` (tasks per block) do not
# change the counts (tested).
function add_trajectory_file!(counts, path, cells, grid, bins, con, info, occupancy_every;
                              block = CONNECTIVITY_BLOCK, nchunks = 2 * Threads.nthreads())
    NCDataset(path) do ds
        ntraj, nobs = ds.dim["trajectory"], ds.dim["obs"]
        kmax = min(nobs, floor(Int, bins.max_delay_s / abs(info["obs_interval_s"]) + 1e-9) + 1)
        for first in 1:block:ntraj
            cols = first:min(first + block - 1, ntraj)
            lon = Float64.(ds["lon"].var[1:kmax, cols])
            lat = Float64.(ds["lat"].var[1:kmax, cols])
            time = Float64.(ds["time"].var[1:kmax, cols])
            release = Float64.(ds["release_time"].var[cols])
            status = Int8.(ds["status"].var[cols])
            tl, ll, pl = (Float64.(ds[v].var[cols]) for v in ("time_lost", "lon_lost", "lat_lost"))
            add_block!(counts, cells, grid, bins, con, info, occupancy_every,
                       lon, lat, time, release, status, tl, ll, pl; nchunks)
        end
        return ntraj
    end
end

function add_block!(counts, cells, grid, bins, con, info, occupancy_every,
                    lon, lat, time, release, status, tl, ll, pl; nchunks = 2 * Threads.nthreads())
    n = length(release)
    bin = [release_bin(bins, r) for r in release]
    order = sortperm(bin)                                  # chunks of nearby releases
    nchunks = clamp(nchunks, 1, max(n, 1))
    chunks = [order[(div((c - 1) * n, nchunks) + 1):div(c * n, nchunks)] for c in 1:nchunks]
    buffers = [CountBuffer(cells, bins.nb, bins.nd; occupancy = counts.occupancy !== nothing)
               for _ in 1:nchunks]
    Threads.@threads for c in 1:nchunks
        acc = buffers[c]
        stamps = new_stamps(cells)
        for (id, i) in enumerate(chunks[c])
            bin[i] == 0 && continue          # release outside the bins of the run (none for its files)
            path = ParticlePath(view(lon, :, i), view(lat, :, i), view(time, :, i), release[i], status[i],
                                tl[i], ll[i], pl[i])
            add_particle!(acc, stamps, id, cells, grid, bins, path;
                          detection = con["detection"], obs_interval_s = info["obs_interval_s"],
                          occupancy_every, max_cells = con["max_segment_cells"])
        end
    end
    foreach(b -> merge_counts!(counts, b), buffers)
    return counts
end

function write_connectivity(path, counts, cells, bins, params, member, label, files, info)
    out, con = params["output"], params["connectivity"]
    dir = dirname(path)
    isempty(dir) || mkpath(dir)
    check_writable(path, out["overwrite"])
    origin_units = info["time_units"]
    NCDataset(path, "c") do ds
        ds.attrib["title"] = "EnOCH connectivity counts"
        ds.attrib["source"] = "Enoch.jl v$(ENOCH_VERSION), enoch connectivity"
        ds.attrib["member"] = member
        ds.attrib["label"] = label
        ds.attrib["comment"] =
            "first_arrival_b<n>(x_b<n>, y_b<n>, release, delay): number of particles released in release " *
            "bin b whose first entry in an ocean cell of destination (x, y), a block of n x n model cells, " *
            "occurs at a delay in delay bin a (exact for each n: blocks must not be aggregated from smaller " *
            "ones). " *
            "Connectivity of a source window = sum over its release bins of first_arrival / sum of released; " *
            "cumulated over delay: fraction reaching the destination before the delay."
        ds.attrib["input_files"] = join(files, ", ")
        ds.attrib["rejected_segments"] = counts.rejected[]
        for (k, v) in con
            ds.attrib["connectivity.$k"] = v isa Bool ? string(v) : v
        end
        for (k, v) in info
            k == "time_units" || (ds.attrib["trajectories.$k"] = v)
        end
        z = out["deflate_level"]
        defDim(ds, "release", bins.nb)
        defDim(ds, "delay", bins.nd)
        b = 1:bins.nb
        defVar(ds, "release_start", bins.t0 .+ bins.sign .* (b .- 1) .* bins.release_bin_s, ("release",);
               attrib = ["units" => origin_units, "long_name" => "start of the release bin (run direction)"])
        defVar(ds, "release_end", bins.t0 .+ bins.sign .* b .* bins.release_bin_s, ("release",);
               attrib = ["units" => origin_units, "long_name" => "end of the release bin (excluded)"])
        defVar(ds, "delay_end", collect(1:bins.nd) .* bins.delay_bin_s, ("delay",);
               attrib = ["units" => "s", "long_name" => "upper bound of the delay bin (included); " *
                                                        "bin 1 includes delay 0"])
        defVar(ds, "released", counts.released, ("release",);
               attrib = ["long_name" => "number of particles released in the bin"])
        defVar(ds, "lost", counts.lost, ("release", "delay");
               attrib = ["long_name" => "number of particles of the release bin lost (coast, bottom, open " *
                                        "boundary) with a loss delay in the bin"])
        defVar(ds, "incomplete", counts.incomplete, ("release",);
               attrib = ["long_name" => "number of particles of the release bin followed for less than " *
                                        "max_delay_s without being lost (end of the run)"])
        for (l, level) in enumerate(cells.levels)
            n = level.block
            x, y = "x_b$n", "y_b$n"
            defDim(ds, x, level.nbx)
            defDim(ds, y, level.nby)
            defVar(ds, "lon_b$n", level.lon, (x, y); deflatelevel = z, attrib = ["units" => "degrees_east",
                   "long_name" => "mean longitude of the T points of the destination ($n x $n cells)"])
            defVar(ds, "lat_b$n", level.lat, (x, y); deflatelevel = z, attrib = ["units" => "degrees_north",
                   "long_name" => "mean latitude of the T points of the destination ($n x $n cells)"])
            defVar(ds, "ocean_cells_b$n", level.ocean_cells, (x, y); deflatelevel = z,
                   attrib = ["long_name" => "number of ocean model cells in the destination"])
            chunks = [level.nbx, level.nby, 1, 1]
            defVar(ds, "first_arrival_b$n", counts.first_arrival[l], (x, y, "release", "delay");
                   deflatelevel = z, chunksizes = chunks,
                   attrib = ["long_name" => "number of particles whose first arrival in the destination " *
                                            "($n x $n cells) is in the delay bin",
                             "coordinates" => "lon_b$n lat_b$n"])
            if counts.occupancy !== nothing
                defVar(ds, "occupancy_b$n", counts.occupancy[l], (x, y, "release", "delay");
                       deflatelevel = z, chunksizes = chunks,
                       attrib = ["long_name" => "number of particles in the destination ($n x $n cells) " *
                                                "at age delay_end", "coordinates" => "lon_b$n lat_b$n"])
            end
        end
    end
    return path
end
