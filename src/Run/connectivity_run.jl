# `enoch connectivity`: connectivity counts from trajectory files, one output
# file per (member, label) (definitions: src/Connectivity/counts.jl for the
# cell destinations, src/Connectivity/destinations.jl for the destinations
# defined by a condition).
#
# Input: the trajectory files of the member and label (all parts), written
# by `enoch advect` with time(trajectory, obs). Release bins start at the
# start of the advection run (attribute advection.start_time_s) and cover
# its duration; all files of a (member, label) must come from the same run
# configuration (checked).
# Work: the release bins are processed in groups whose dense counts by
# destination cell fit in max_memory_gb, each written when complete; the
# particles of a group are read in blocks (block_memory_mb; the time variable
# is not read: observation k is at release + (k − 1) Δ_obs); each block is
# split among the threads; each thread records its increments (CountBuffer,
# ConditionBuffer), added to the totals after the block.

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
            ParameterSpec("destination", String, "cells"; allowed = ["cells", "none"],
                          description = "cell destinations: disjoint blocks of model cells (first_arrival_b<n>), " *
                                        "or none (only the destinations of [destinations])"),
            ParameterSpec("cell_block", Vector{Int}, [1]; bounds = (1, 10^4),
                          description = "block sizes n, counted in one pass: destination = block of n × n model " *
                                        "T cells (ocean cells only); e.g. [1, 3, 10]; output variables *_b<n> " *
                                        "(also the cells of the maps of [destinations])"),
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
            ParameterSpec("max_memory_gb", Float64, 16.0; units = "GB", bounds = (1e-6, 1e6),
                          description = "memory for the counts by destination cell (cells, occupancy, maps): " *
                                        "the release bins are processed in groups that fit, each written when " *
                                        "complete (error if one release bin does not fit)"),
            ParameterSpec("block_memory_mb", Int, 512; units = "MB", bounds = (1, 10^6),
                          description = "memory of the particles read at once (positions and variables of all " *
                                        "observations up to max_delay_s, as stored)"),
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
        p -> check_destination_tables(p["destinations"], p["areas"]),
        p -> p["connectivity"]["destination"] == "none" && isempty(p["destinations"]) ?
             "[connectivity] destination = \"none\" needs at least one entry in [destinations]" : nothing,
    ],
    free_sections = [
        "destinations" => "Destinations defined by a condition, one per name: name = \"condition\", or " *
                          "name = { condition = \"...\", map = \"none\"|\"arrival\"|\"first\", " *
                          "reset = \"none\"|\"year\"|\"month\", year_start = \"MM-DD\", " *
                          "count = \"first\"|\"entries\", occupancy = false, table = true }.\n" *
                          "Condition: comparisons (< <= > >=) of lon, lat, depth, age_days, year, month, doy or a " *
                          "tracer of the trajectory files with a number; 'variable in [a, b]'; " *
                          "'month in {12, 1, 2}'; 'in <area>'; combined with and, or, not, parentheses.\n" *
                          "Example: depth600 = \"depth > 600\"; deep_winter = { condition = \"depth > 600 and " *
                          "month in {12, 1, 2, 3, 4}\", reset = \"year\", year_start = \"08-01\" }.",
        "areas" => "Areas for 'in <area>': name = \"polygon file\" (one 'lon lat' per line) or " *
                   "name = [[lon, lat], ...]; an area is the set of ocean cells whose T point is inside the polygon.",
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
    isfile(path) && !out["overwrite"] && throw(ArgumentError("output file exists (set overwrite = true): $path"))
    local counts_total, cs, ccount, reached, nparticles, bins, nwindows, cell_levels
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
        available = NCDataset(files[1]) do ds
            [String(v) for v in keys(ds) if dimnames(ds[v]) == ("obs", "trajectory")]
        end
        cs = ConditionSet(params, cells, grid, info, available)
        cell_levels = con["destination"] == "cells"
        ccells = cell_levels ? cells : DestinationCells(cells.nx, cells.ny, cells.ocean, DestinationLevel[])
        cell_occupancy = con["occupancy"] && cell_levels
        occupancy_every = 0
        if cell_occupancy || (cs !== nothing && any(d -> d.occupancy, cs.dests))
            occupancy_every = round(Int, con["delay_bin_s"] / abs(info["obs_interval_s"]))
            occupancy_every >= 1 && abs(occupancy_every * abs(info["obs_interval_s"]) - con["delay_bin_s"]) <=
                1e-9 * con["delay_bin_s"] ||
                throw(ArgumentError("occupancy needs delay_bin_s to be a multiple of the output interval " *
                                    "($(abs(info["obs_interval_s"])) s)"))
        end
        # Groups of release bins (windows) whose dense counts by destination fit in max_memory_gb.
        per_bin = window_bytes_per_bin(cells, cell_levels, con["occupancy"], cs, bins.nd)
        limit = con["max_memory_gb"] * 1e9
        per_bin > limit &&
            throw(ArgumentError("one release bin needs $(round(per_bin / 1e9; digits = 2)) GB of counts by " *
                                "destination cell (× $(bins.nb) release bins: $(round(per_bin * bins.nb / 1e9; digits = 1)) GB), " *
                                "more than max_memory_gb = $(con["max_memory_gb"]): use larger cell blocks, larger " *
                                "delay bins, fewer maps, or raise max_memory_gb"))
        W = per_bin == 0 ? bins.nb : clamp(floor(Int, limit / per_bin), 1, bins.nb)
        windows = [b:min(b + W - 1, bins.nb) for b in 1:W:bins.nb]
        nwindows = length(windows)
        # Particles of the files: release bins (to read only the particles of each window).
        fileinfo = map(files) do f
            NCDataset(f) do ds
                r = Float64.(ds["release_time"].var[:])
                (r, Int8.(ds["status"].var[:]), Int64.(ds["trajectory"].var[:]))
            end
        end
        nparticles = sum(length(fi[1]) for fi in fileinfo)
        rbins = [[release_bin(bins, x) for x in fi[1]] for fi in fileinfo]
        if nwindows > 1
            for (f, rb) in zip(files, rbins)
                issorted(filter(>(0), rb)) ||
                    @warn "$f: particles not ordered by release time: each of the $nwindows groups of release " *
                          "bins reads the particles spanning its bins (slower)"
            end
        end
        if verbose
            println("member $member, label $label: counts by destination cell ",
                    "$(round(per_bin * bins.nb / 1e9; digits = 2)) GB for $(bins.nb) release bins; ",
                    nwindows == 1 ? "one pass" : "$nwindows groups of $W release bins (max_memory_gb = $(con["max_memory_gb"]))")
            flush(stdout)
        end
        dir = dirname(path)
        isempty(dir) || mkpath(dir)
        check_writable(path, out["overwrite"])
        tmp = path * ".part"
        isfile(tmp) && rm(tmp)
        counts_total = ConnectivityCounts(DestinationCells(cells.nx, cells.ny, cells.ocean, DestinationLevel[]),
                                          bins.nb, bins.nd)
        reached = [falses(l.nbx, l.nby) for l in ccells.levels]
        ccount = cs === nothing ? nothing : ConditionCounts(cs, cells, bins.nb, bins.nd, 0)
        NCDataset(tmp, "c") do ds
            define_connectivity_file!(ds, cells, cell_levels, cell_occupancy, cs, bins, params, member, label,
                                      files, info, fileinfo)
            for win in windows
                counts = ConnectivityCounts(ccells, bins.nb, bins.nd; occupancy = cell_occupancy, window = win)
                ccount === nothing || (ccount = new_window(ccount, cs, cells, bins.nd, length(win)))
                row0 = 0
                for (f, fi, rb) in zip(files, fileinfo, rbins)
                    i1 = findfirst(b -> b in win, rb)
                    if i1 !== nothing
                        span = i1:findlast(b -> b in win, rb)
                        add_trajectory_file!(counts, f, ccells, grid, bins, con, info, occupancy_every; span,
                                             conds = cs, ccounts = ccount, map_cells = cells, table_ds = ds,
                                             row_offset = row0, block_memory_mb = con["block_memory_mb"])
                    end
                    row0 += length(fi[1])
                end
                write_window!(ds, counts, ccount, cells, cell_levels, cs, win)
                for (l, fa) in enumerate(counts.first_arrival)
                    reached[l] .|= dropdims(any(>(0), fa; dims = (3, 4)); dims = (3, 4))
                end
                counts_total.released .+= counts.released
                counts_total.lost .+= counts.lost
                counts_total.incomplete .+= counts.incomplete
                counts_total.rejected[] += counts.rejected[]
            end
            write_totals!(ds, counts_total, ccount, cs)
        end
        mv(tmp, path; force = true)
    end
    if verbose
        println("member $member, label $label: $(length(files)) file(s), $nparticles particles, ",
                "$(sum(counts_total.released)) released in $(bins.nb) release bins",
                cell_levels ? ", destinations reached: " *
                    join(("$(count(r)) (block $(l.block))" for (r, l) in zip(reached, cells.levels)), ", ") : "",
                cs === nothing ? "" : ", events: " *
                    join(("$(d.name) $(sum(e))" for (d, e) in zip(cs.dests, ccount.event)), ", "),
                ", $(seconds_string(elapsed)) -> $path")
        rejected = counts_total.rejected[] + (ccount === nothing ? 0 : ccount.rejected[])
        rejected > 0 &&
            println("  warning: $rejected segments longer than $(con["max_segment_cells"]) cells ",
                    "not followed (corrupted positions?)")
        ccount !== nothing && ccount.overflow[] > 0 &&
            println("  warning: $(ccount.overflow[]) segments where a condition held on more than ",
                    "$ISET_CAPACITY separate intervals (merged)")
        flush(stdout)
    end
    rejected = counts_total.rejected[] + (ccount === nothing ? 0 : ccount.rejected[])
    rejected > 0 && @warn "member $member, label $label: $rejected implausible segments not followed"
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


const CONNECTIVITY_BLOCK = 2^16        # particles read at once, at most

"""
    add_trajectory_file!(counts, path, cells, grid, bins, con, info, occupancy_every;
                         block = nothing, nchunks, span = nothing, conds = nothing,
                         ccounts = nothing, map_cells = cells, table_ds = nothing,
                         row_offset = 0, block_memory_mb = 512) -> number of particles of the file

Add the particles `span` (default: all) of one trajectory file to `counts`
(`ConnectivityCounts`: only those of its window of release bins count), and
to `ccounts` for the destinations `conds` (`ConditionSet`), writing their
per-particle table rows (row_offset + index in the file) to `table_ds`.
Positions and values are read as stored (Float32 or Float64); the `time`
variable is not read (observation k is at release + (k − 1) Δ_obs).
`block` (particles read at once; default: from `block_memory_mb`) and
`nchunks` (tasks per block) do not change the counts (tested).
"""
function add_trajectory_file!(counts, path, cells, grid, bins, con, info, occupancy_every;
                              block = nothing, nchunks = 2 * Threads.nthreads(), span = nothing,
                              conds = nothing, ccounts = nothing, map_cells = cells, table_ds = nothing,
                              row_offset = 0, block_memory_mb = 512)
    NCDataset(path) do ds
        ntraj, nobs = ds.dim["trajectory"], ds.dim["obs"]
        kmax = min(nobs, floor(Int, bins.max_delay_s / abs(info["obs_interval_s"]) + 1e-9) + 1)
        fvars = conds === nothing ? String[] : conds.file_vars
        if block === nothing
            bytes = kmax * sum(sizeof(eltype(ds[v].var)) for v in ("lon", "lat", fvars...))
            block = clamp(fld(block_memory_mb * 2^20, max(bytes, 1)), 256, CONNECTIVITY_BLOCK)
        end
        span = span === nothing ? (1:ntraj) : span
        for first in span.start:block:span.stop
            cols = first:min(first + block - 1, span.stop)
            lon = ds["lon"].var[1:kmax, cols]
            lat = ds["lat"].var[1:kmax, cols]
            fvals = [ds[v].var[1:kmax, cols] for v in fvars]
            release = Float64.(ds["release_time"].var[cols])
            status = Int8.(ds["status"].var[cols])
            tl, ll, pl = (Float64.(ds[v].var[cols]) for v in ("time_lost", "lon_lost", "lat_lost"))
            dl = conds !== nothing && conds.depth_slot > 0 ? Float64.(ds["depth_lost"].var[cols]) : fill(NaN, length(cols))
            table = conds !== nothing && table_ds !== nothing && any(d -> d.table, conds.dests) ?
                    ConditionTable(conds, length(cols)) : nothing
            add_block!(counts, cells, grid, bins, con, info, occupancy_every,
                       lon, lat, release, status, tl, ll, pl; nchunks, conds, ccounts, map_cells,
                       fvals, depth_lost = dl, table)
            table === nothing || write_table_rows!(table_ds, conds, table, counts, bins, release, status,
                                                   row_offset .+ cols)
        end
        return ntraj
    end
end

function add_block!(counts, cells, grid, bins, con, info, occupancy_every,
                    lon, lat, release, status, tl, ll, pl; nchunks = 2 * Threads.nthreads(),
                    conds = nothing, ccounts = nothing, map_cells = cells, fvals = (),
                    depth_lost = fill(NaN, length(release)), table = nothing)
    n = length(release)
    bin = [release_bin(bins, r) for r in release]
    order = sortperm(bin)                                  # chunks of nearby releases
    nchunks = clamp(nchunks, 1, max(n, 1))
    chunks = [order[(div((c - 1) * n, nchunks) + 1):div(c * n, nchunks)] for c in 1:nchunks]
    window = counts.b0:(counts.b0 + counts.nw - 1)
    buffers = [CountBuffer(cells, bins.nb, bins.nd; occupancy = counts.occupancy !== nothing, window)
               for _ in 1:nchunks]
    cbuffers = conds === nothing ? nothing : [ConditionBuffer(conds, map_cells, window) for _ in 1:nchunks]
    need_uv = !isempty(cells.levels) || (conds !== nothing && conds.needs_cells)
    kmax = size(lon, 1)
    Threads.@threads for c in 1:nchunks
        acc = buffers[c]
        stamps = new_stamps(cells)
        work = conds === nothing ? nothing : ConditionWork(conds, map_cells)
        ub, vb = fill(NaN, kmax), fill(NaN, kmax)
        for (id, i) in enumerate(chunks[c])
            (bin[i] == 0 || !in_window(acc, bin[i])) && continue
            path = ParticlePath(view(lon, :, i), view(lat, :, i), nothing, release[i], status[i],
                                tl[i], ll[i], pl[i])
            uv = nothing
            if need_uv
                for k in 1:kmax
                    x, y = Float64(lon[k, i]), Float64(lat[k, i])
                    (isfinite(x) && isfinite(y)) || break
                    ub[k], vb[k] = cell_coordinates(grid, x, y)
                end
                uv = (ub, vb)
            end
            add_particle!(acc, stamps, id, cells, grid, bins, path;
                          detection = con["detection"], obs_interval_s = info["obs_interval_s"],
                          occupancy_every, max_cells = con["max_segment_cells"], uv)
            if conds !== nothing
                add_conditions!(cbuffers[c], work, id, conds, map_cells, grid, bins, path,
                                [view(v, :, i) for v in fvals]; obs_interval_s = info["obs_interval_s"],
                                detection = con["detection"], occupancy_every,
                                max_cells = con["max_segment_cells"], uv, depth_lost = depth_lost[i],
                                table, col = i, count_rejected = isempty(cells.levels))
            end
        end
    end
    foreach(b -> merge_counts!(counts, b), buffers)
    cbuffers === nothing || foreach(b -> merge_counts!(ccounts, b), cbuffers)
    return counts
end

# Per-particle table rows of a block: only the particles of the current
# window (the others are written with their own window).
function write_table_rows!(ds, cs, table, counts, bins, release, status, rows)
    inw = [(b = release_bin(bins, r); b > 0 && st != NOT_RELEASED && in_window(counts, b))
           for (r, st) in zip(release, status)]
    k = 1
    n = length(inw)
    while k <= n
        if !inw[k]
            k += 1; continue
        end
        e = k
        while e < n && inw[e + 1]
            e += 1
        end
        r = rows[k]:rows[e]
        ds["particle_followed_until"].var[r] = table.followed_until[k:e]
        for (d, dest) in enumerate(cs.dests)
            dest.table || continue
            for (suffix, A) in (("time", table.time[d]), ("lon", table.lon[d]), ("lat", table.lat[d]),
                                ("depth", table.depth[d]))
                v = ds["$(dest.name)_$suffix"].var
                dest.reset == "none" ? (v[r] = A[1, k:e]) : (v[:, r] = A[:, k:e])
            end
        end
        k = e + 1
    end
    return nothing
end

# Output file: dimensions, coordinates, attributes and all variables; the
# counts by destination cell are written window by window (write_window!),
# the totals at the end (write_totals!).
function define_connectivity_file!(ds, cells, cell_levels, cell_occupancy, cs, bins, params, member, label,
                                   files, info, fileinfo)
    out, con = params["output"], params["connectivity"]
    origin_units = info["time_units"]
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
        "cumulated over delay: fraction reaching the destination before the delay." *
        (cs === nothing ? "" : " Destinations defined by a condition: event_<name>(release, delay) and the " *
                               "other variables <name>; see docs/src/connectivity.md.")
    ds.attrib["input_files"] = join(files, ", ")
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
    defVar(ds, "released", Int64, ("release",);
           attrib = ["long_name" => "number of particles released in the bin"])
    defVar(ds, "lost", Int64, ("release", "delay");
           attrib = ["long_name" => "number of particles of the release bin lost (coast, bottom, open " *
                                    "boundary) with a loss delay in the bin"])
    defVar(ds, "incomplete", Int64, ("release",);
           attrib = ["long_name" => "number of particles of the release bin followed for less than " *
                                    "max_delay_s without being lost (end of the run)"])
    maps = cs !== nothing && any(d -> d.map != "none", cs.dests)
    for level in cells.levels
        (cell_levels || maps) || break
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
        if cell_levels
            defVar(ds, "first_arrival_b$n", Int32, (x, y, "release", "delay");
                   deflatelevel = z, chunksizes = chunks,
                   attrib = ["long_name" => "number of particles whose first arrival in the destination " *
                                            "($n x $n cells) is in the delay bin",
                             "coordinates" => "lon_b$n lat_b$n"])
            if cell_occupancy
                defVar(ds, "occupancy_b$n", Int32, (x, y, "release", "delay");
                       deflatelevel = z, chunksizes = chunks,
                       attrib = ["long_name" => "number of particles in the destination ($n x $n cells) " *
                                                "at age delay_end", "coordinates" => "lon_b$n lat_b$n"])
            end
        end
    end
    cs === nothing && return ds
    ds.attrib["destinations"] = join((d.name for d in cs.dests), " ")
    isempty(cs.area_names) || (ds.attrib["areas"] = join(cs.area_names, " "))
    for (k, d) in enumerate(cs.dests)
        meta = ["condition" => d.text, "count" => d.count, "reset" => d.reset, "map" => d.map]
        d.reset == "year" && push!(meta, "year_start" => join(lpad.(d.year_start, 2, "0"), "-"))
        defVar(ds, "event_$(d.name)", Int32, ("release", "delay"); deflatelevel = z,
               attrib = ["long_name" => (d.count == "first" ? "number of particles whose first fulfilment" *
                                         (d.reset == "none" ? "" : " in a period") :
                                         "number of entries (false to true)") *
                                        " of the condition is in the delay bin", meta...])
        if d.reset != "none"
            pd = "period_$(d.name)"
            defDim(ds, pd, cs.nperiods[k])
            defVar(ds, "$(pd)_start", [period_start(d, cs.cal, cs.pfirst[k] + q - 1) for q in 1:cs.nperiods[k]],
                   (pd,); attrib = ["units" => origin_units, "long_name" => "start of the period ($(d.reset))"])
            defVar(ds, "event_period_$(d.name)", Int32, ("release", pd); deflatelevel = z,
                   attrib = ["long_name" => "the same as event_$(d.name), by period of the event", meta...])
        end
        d.occupancy && defVar(ds, "holds_$(d.name)", Int32, ("release", "delay"); deflatelevel = z,
                              attrib = ["long_name" => "number of particles for which the condition holds " *
                                                       "at age delay_end (observations)", meta...])
        for level in cells.levels
            n = level.block
            x, y = "x_b$n", "y_b$n"
            if d.map == "arrival"
                defVar(ds, "map_arrival_$(d.name)_b$n", Int32, (x, y, "release", "delay"); deflatelevel = z,
                       chunksizes = [level.nbx, level.nby, 1, 1],
                       attrib = ["long_name" => "number of particles whose first entry in the destination " *
                                                "($n x $n cells) while the condition holds is in the delay bin",
                                 "coordinates" => "lon_b$n lat_b$n", meta...])
            elseif d.map == "first"
                defVar(ds, "map_first_$(d.name)_b$n", Int32, (x, y, "release"); deflatelevel = z,
                       chunksizes = [level.nbx, level.nby, 1],
                       attrib = ["long_name" => "number of events of the condition in the destination " *
                                                "($n x $n cells)", "coordinates" => "lon_b$n lat_b$n", meta...])
            end
        end
    end
    any(d -> d.table, cs.dests) || return ds
    # Per-particle table (all particles of the files, in file order).
    np = sum(length(fi[1]) for fi in fileinfo)
    defDim(ds, "particle", np)
    ck = [min(np, 2^16)]
    defVar(ds, "particle_trajectory", reduce(vcat, (fi[3] for fi in fileinfo)), ("particle",);
           deflatelevel = z, chunksizes = ck, attrib = ["long_name" => "particle id (trajectory) in its file"])
    defVar(ds, "particle_release_time", reduce(vcat, (fi[1] for fi in fileinfo)), ("particle",);
           deflatelevel = z, chunksizes = ck, attrib = ["units" => origin_units, "long_name" => "release time"])
    defVar(ds, "particle_status", reduce(vcat, (fi[2] for fi in fileinfo)), ("particle",);
           deflatelevel = z, chunksizes = ck, attrib = ["long_name" => "final status (as in the trajectory files)"])
    defVar(ds, "particle_followed_until", Float64, ("particle",); fillvalue = NaN, deflatelevel = z,
           chunksizes = ck, attrib = ["units" => origin_units,
                                      "long_name" => "time of the last observation within max_delay_s, or of " *
                                                     "the loss (NaN: not counted, e.g. outside the release bins)"])
    for (k, d) in enumerate(cs.dests)
        d.table || continue
        dims, chunks = ("particle",), ck
        if d.reset != "none"
            sd = "slot_$(d.name)"
            defDim(ds, sd, cs.nslots[k])
            dims, chunks = (sd, "particle"), [cs.nslots[k], min(np, 2^14)]
        end
        what = d.count == "first" ? "first fulfilment" : "first entry"
        per = d.reset == "none" ? "" : " in period slot j, i.e. period(release_time) + j - 1 ($(d.reset))"
        for (suffix, T, attrib) in (("time", Float64, ["units" => origin_units]),
                                    ("lon", Float32, ["units" => "degrees_east"]),
                                    ("lat", Float32, ["units" => "degrees_north"]),
                                    ("depth", Float32, ["units" => "m", "positive" => "down"]))
            defVar(ds, "$(d.name)_$suffix", T, dims; fillvalue = T(NaN), deflatelevel = z, chunksizes = chunks,
                   attrib = [attrib..., "long_name" => "$suffix of the $what of the condition$per (NaN: none)",
                             "condition" => d.text])
        end
    end
    return ds
end

function write_window!(ds, counts, ccount, cells, cell_levels, cs, win)
    for (l, level) in enumerate(cells.levels)
        n = level.block
        if cell_levels
            ds["first_arrival_b$n"].var[:, :, win, :] = counts.first_arrival[l]
            counts.occupancy === nothing || (ds["occupancy_b$n"].var[:, :, win, :] = counts.occupancy[l])
        end
        cs === nothing && continue
        for (k, d) in enumerate(cs.dests)
            d.map == "arrival" && (ds["map_arrival_$(d.name)_b$n"].var[:, :, win, :] = ccount.map_arrival[k][l])
            d.map == "first" && (ds["map_first_$(d.name)_b$n"].var[:, :, win] = ccount.map_first[k][l])
        end
    end
    return nothing
end

function write_totals!(ds, counts, ccount, cs)
    ds["released"].var[:] = counts.released
    ds["lost"].var[:, :] = counts.lost
    ds["incomplete"].var[:] = counts.incomplete
    ds.attrib["rejected_segments"] = counts.rejected[] + (ccount === nothing ? 0 : ccount.rejected[])
    cs === nothing && return nothing
    ds.attrib["condition_overflow_segments"] = ccount.overflow[]
    for (k, d) in enumerate(cs.dests)
        ds["event_$(d.name)"].var[:, :] = ccount.event[k]
        d.reset == "none" || (ds["event_period_$(d.name)"].var[:, :] = ccount.event_period[k])
        d.occupancy && (ds["holds_$(d.name)"].var[:, :] = ccount.holds[k])
    end
    return nothing
end
