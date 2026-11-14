# Destinations defined by a condition (ICONNECT2/2a): definitions from the
# [destinations] table, per-particle evaluation, counts.
#
# A destination is a name and a condition (src/Connectivity/conditions.jl).
# For the particles of release bin b (same bins as the cell destinations),
# it counts (all are numbers of particles or events; fractions,
# cumulated values and confidence intervals are computed when read):
#   event[b, a]           first fulfilment of the condition (count = "first")
#                         or each passage false → true (count = "entries"),
#                         by delay bin a; with reset, first fulfilment in each
#                         period (year from year_start, or month)
#   event_period[b, p]    the same by period p (reset only; exact period)
#   holds[b, a]           (occupancy) condition true at age a Δdt (observed
#                         positions and values)
#   map_arrival[x, y, b, a]  (map = "arrival") first entry in each destination
#                         cell block while the condition holds
#   map_first[x, y, b]    (map = "first") cell block where each event occurs
#   per-particle table    (table) time, lon, lat, depth of the first event (in
#                         each period with reset); NaN if none
# "First fulfilment" includes the release (delay 0) when the condition holds
# there; with count = "entries", a state that holds at the release is not an
# entry.
# Detection: as for the cells, along the segment between two observations
# (detection = "segments") or at the observations (detection = "points").
# The path from the last observation to the loss position is followed for
# conditions on position, depth, age and calendar only (tracers are not
# known there).

const DESTINATION_OPTIONS = ("condition", "map", "reset", "year_start", "count", "occupancy", "table")

"""One destination defined by a condition."""
struct ConditionDestination
    name :: String
    text :: String
    node :: CondNode
    map :: String            # "none", "arrival", "first"
    reset :: String          # "none", "year", "month"
    year_start :: Tuple{Int, Int}
    count :: String          # "first", "entries"
    occupancy :: Bool
    table :: Bool
end

"""
    parse_destination(name, value) -> ConditionDestination

`value`: a condition string, or a table with `condition` and options
(map, reset, year_start, count, occupancy, table). Throws ArgumentError or
ConditionSyntaxError.
"""
function parse_destination(name::AbstractString, value)
    occursin(r"^[A-Za-z][A-Za-z0-9_]*$", name) ||
        throw(ArgumentError("destination name '$name': letters, digits and '_' only, starting with a letter"))
    opts = value isa AbstractString ? Dict{String, Any}("condition" => value) :
           value isa AbstractDict ? Dict{String, Any}(String(k) => v for (k, v) in value) :
           throw(ArgumentError("destination $name: expected a condition string or a table"))
    for k in keys(opts)
        k in DESTINATION_OPTIONS ||
            throw(ArgumentError("destination $name: unknown option '$k' (known: $(join(DESTINATION_OPTIONS, ", ")))"))
    end
    haskey(opts, "condition") || throw(ArgumentError("destination $name: 'condition' missing"))
    function opt(k, default, allowed = nothing)
        v = get(opts, k, default)
        typeof(v) == typeof(default) || throw(ArgumentError("destination $name: $k must be a $(typeof(default))"))
        allowed === nothing || v in allowed ||
            throw(ArgumentError("destination $name: $k = $(repr(v)) not in $(collect(allowed))"))
        return v
    end
    text = opt("condition", "")
    map = opt("map", "none", ("none", "arrival", "first"))
    reset = opt("reset", "none", ("none", "year", "month"))
    count = opt("count", "first", ("first", "entries"))
    ys = opt("year_start", "01-01")
    m = match(r"^(\d\d)-(\d\d)$", ys)
    ok = m !== nothing && valid_date(2001, parse(Int, m[1]), parse(Int, m[2]))
    ok || throw(ArgumentError("destination $name: year_start = \"$ys\" must be MM-DD (a date of a non-leap year)"))
    haskey(opts, "year_start") && reset != "year" &&
        throw(ArgumentError("destination $name: year_start needs reset = \"year\""))
    map == "arrival" && (reset != "none" || count != "first") &&
        throw(ArgumentError("destination $name: map = \"arrival\" needs reset = \"none\" and count = \"first\""))
    node = parse_condition(text)
    return ConditionDestination(String(name), text, node, map, reset, (parse(Int, m[1]), parse(Int, m[2])), count,
                                opt("occupancy", false), opt("table", true))
end

"""Errors of the [destinations] and [areas] tables (parameter check), or nothing."""
function check_destination_tables(dest, areas)
    msgs = String[]
    for (name, value) in dest
        try
            d = parse_destination(name, value)
            _, used = condition_names(d.node)
            for a in used
                haskey(areas, a) || push!(msgs, "[destinations] $name: area '$a' not defined in [areas]")
            end
        catch e
            e isa Union{ArgumentError, ConditionSyntaxError} || rethrow()
            push!(msgs, "[destinations] " * sprint(showerror, e))
        end
    end
    for (name, value) in areas
        occursin(r"^[A-Za-z][A-Za-z0-9_]*$", name) || push!(msgs, "[areas] name '$name': letters, digits and '_' only")
        value isa Union{AbstractString, AbstractVector} ||
            push!(msgs, "[areas] $name: expected a polygon file name or a list of [lon, lat] pairs")
    end
    return isempty(msgs) ? nothing : join(msgs, "; ")
end

# Period index of a time (reset): hydrological year (year in which the period
# starts) or month (12 year + month − 1).
@inline function period_index(d::ConditionDestination, cal, t)
    y, m, dd, _ = cal_date(cal, t)
    if d.reset == "year"
        (m, dd) < d.year_start && (y -= 1)
        return y
    end
    return 12 * y + m - 1
end

@inline period_start(d::ConditionDestination, cal, p) =
    d.reset == "year" ? cal_time(cal, p, d.year_start...) : cal_time(cal, fld(p, 12), mod(p, 12) + 1, 1)

"""
All destinations of a run, compiled for the variables of the trajectory
files. Numeric variable slots: 1 lon, 2 lat, 3 age_days, 3 + k file_vars[k].
"""
struct ConditionSet
    dests :: Vector{ConditionDestination}
    progs :: Vector{Vector{CondOp}}
    file_vars :: Vector{String}            # variables (obs, trajectory) read from the files
    tracers :: Vector{Bool}                # per destination: uses a variable other than lon, lat, depth, age, calendar
    area_names :: Vector{String}
    areas :: Vector{Matrix{Bool}}
    cal :: Union{Nothing, ConditionCalendar}
    needs_cells :: Bool                    # areas or maps: cell coordinates of the observations
    stack_depth :: Int
    pfirst :: Vector{Int}                  # per destination: first period of event_period (reset)
    nperiods :: Vector{Int}
    nslots :: Vector{Int}                  # per destination: table entries per particle
    depth_slot :: Int                      # slot of depth (0: not read)
end

"""
    ConditionSet(params, cells, grid, info, available) -> ConditionSet or nothing

Compile the [destinations] of `params` (nothing if none). `available`:
names of the variables (obs, trajectory) of the trajectory files; `info`:
run attributes of the files (`trajectory_run_info`).
"""
function ConditionSet(params, cells, grid, info, available)
    dt = get(params, "destinations", Dict{String, Any}())
    isempty(dt) && return nothing
    dests = [parse_destination(n, dt[n]) for n in sort!(collect(keys(dt)))]
    area_spec = get(params, "areas", Dict{String, Any}())
    area_names = sort!(collect(keys(area_spec)))
    areas = Matrix{Bool}[]
    for a in area_names
        mask = area_mask(cells, grid, read_polygon(area_spec[a]))
        any(mask) || throw(ArgumentError("area $a: no ocean cell has its T point inside the polygon"))
        push!(areas, mask)
    end
    file_vars = String[]
    reserved = ("time", "lon", "lat")
    function slot(name)
        name == "lon" && return 1
        name == "lat" && return 2
        name == "age_days" && return 3
        (name in reserved || !(name in available)) && return nothing
        k = findfirst(==(name), file_vars)
        k === nothing && (push!(file_vars, name); k = length(file_vars))
        return 3 + k
    end
    area_index(name) = findfirst(==(name), area_names)
    progs, depth, tracers = Vector{CondOp}[], 0, Bool[]
    uses_cal = false
    for d in dests
        prog, dd = compile_condition(d.node, slot, area_index)
        push!(progs, prog)
        depth = max(depth, dd)
        vars, _ = condition_names(d.node)
        push!(tracers, any(v -> !(v in ("lon", "lat", "depth", "age_days", COND_CALENDAR...)), vars))
        uses_cal |= d.reset != "none" || any(v -> v in COND_CALENDAR, vars)
    end
    if info["advection.direction"] == "backward"
        any(d -> d.reset != "none", dests) && throw(ArgumentError("reset is not available for backward runs"))
    end
    # Depth is read when a table is written (position of the events), if present.
    "depth" in available && any(d -> d.table, dests) && slot("depth")
    depth_slot = something(findfirst(==("depth"), file_vars), -3) + 3
    cal = uses_cal ? condition_calendar(info["time_units"]) : nothing
    needs_cells = !isempty(areas) || any(d -> d.map != "none", dests)
    t_a = info["advection.start_time_s"]
    t_b = t_a + (info["advection.direction"] == "backward" ? -1 : 1) * info["advection.duration_s"]
    pfirst, nper, nslots = Int[], Int[], Int[]
    for d in dests
        if d.reset == "none"
            push!(pfirst, 0); push!(nper, 0); push!(nslots, 1)
        else
            p1, p2 = minmax(period_index(d, cal, t_a), period_index(d, cal, t_b))
            push!(pfirst, p1); push!(nper, p2 - p1 + 1)
            shortest = d.reset == "year" ? 365 * 86400.0 : 28 * 86400.0
            tracking = info["advection.tracking_duration_s"] > 0 ? info["advection.tracking_duration_s"] :
                       info["advection.duration_s"]
            push!(nslots, floor(Int, tracking / shortest) + 2)
        end
    end
    return ConditionSet(dests, progs, file_vars, tracers, area_names, areas, cal, needs_cells, depth,
                        pfirst, nper, nslots, depth_slot)
end

"""Increments of the destination counts recorded by one task (linear indices), merged afterwards."""
struct ConditionBuffer
    event :: Vector{Vector{Int}}                   # per destination: (nb, nd)
    event_period :: Vector{Vector{Int}}            # (nb, nperiods)
    holds :: Vector{Vector{Int}}                   # (nb, nd)
    map_arrival :: Vector{Vector{Vector{Int}}}     # per destination, per level: (nbx, nby, nw, nd)
    map_first :: Vector{Vector{Vector{Int}}}       # (nbx, nby, nw)
    overflow :: Base.RefValue{Int}                 # segments where an interval set overflowed
    rejected :: Base.RefValue{Int}                 # implausible jumps (when no cell destination counts them)
    b0 :: Int
    nw :: Int
end

function ConditionBuffer(cs::ConditionSet, cells, window)
    D, L = length(cs.dests), length(cells.levels)
    lv() = [[Int[] for _ in 1:L] for _ in 1:D]
    return ConditionBuffer([Int[] for _ in 1:D], [Int[] for _ in 1:D], [Int[] for _ in 1:D], lv(), lv(),
                           Ref(0), Ref(0), first(window), length(window))
end

"""Totals of the destination counts (the map arrays hold the release bins of a window)."""
struct ConditionCounts
    event :: Vector{Matrix{Int32}}
    event_period :: Vector{Matrix{Int32}}
    holds :: Vector{Matrix{Int32}}
    map_arrival :: Vector{Vector{Array{Int32, 4}}}
    map_first :: Vector{Vector{Array{Int32, 3}}}
    overflow :: Base.RefValue{Int}
    rejected :: Base.RefValue{Int}
end

function ConditionCounts(cs::ConditionSet, cells, nb, nd, nw)
    ev = [zeros(Int32, nb, nd) for _ in cs.dests]
    ep = [zeros(Int32, nb, cs.nperiods[k]) for k in eachindex(cs.dests)]
    ho = [d.occupancy ? zeros(Int32, nb, nd) : zeros(Int32, 0, 0) for d in cs.dests]
    ma = [d.map == "arrival" ? [zeros(Int32, l.nbx, l.nby, nw, nd) for l in cells.levels] : Array{Int32, 4}[]
          for d in cs.dests]
    mf = [d.map == "first" ? [zeros(Int32, l.nbx, l.nby, nw) for l in cells.levels] : Array{Int32, 3}[]
          for d in cs.dests]
    return ConditionCounts(ev, ep, ho, ma, mf, Ref(0), Ref(0))
end

"""Start a new window of release bins: map arrays for `nw` bins (scalar counts kept)."""
function new_window(c::ConditionCounts, cs::ConditionSet, cells, nd, nw)
    ma = [d.map == "arrival" ? [zeros(Int32, l.nbx, l.nby, nw, nd) for l in cells.levels] : Array{Int32, 4}[]
          for d in cs.dests]
    mf = [d.map == "first" ? [zeros(Int32, l.nbx, l.nby, nw) for l in cells.levels] : Array{Int32, 3}[]
          for d in cs.dests]
    return ConditionCounts(c.event, c.event_period, c.holds, ma, mf, c.overflow, c.rejected)
end

function merge_counts!(dest::ConditionCounts, src::ConditionBuffer)
    for k in eachindex(dest.event)
        add!(A, idx) = (@inbounds for li in idx; A[li] += Int32(1); end)
        add!(dest.event[k], src.event[k])
        add!(dest.event_period[k], src.event_period[k])
        add!(dest.holds[k], src.holds[k])
        for l in eachindex(dest.map_arrival[k])
            add!(dest.map_arrival[k][l], src.map_arrival[k][l])
        end
        for l in eachindex(dest.map_first[k])
            add!(dest.map_first[k][l], src.map_first[k][l])
        end
    end
    dest.overflow[] += src.overflow[]
    dest.rejected[] += src.rejected[]
    return dest
end

"""
Per-particle table of a block of particles: for each destination with a
table, time (Float64), lon, lat, depth (Float32) of the first event (per
period slot), NaN if none; and the time until which each particle was
followed (last observation or loss).
"""
struct ConditionTable
    time :: Vector{Matrix{Float64}}        # per destination: (nslots, n) (0 × n without table)
    lon :: Vector{Matrix{Float32}}
    lat :: Vector{Matrix{Float32}}
    depth :: Vector{Matrix{Float32}}
    followed_until :: Vector{Float64}
end

function ConditionTable(cs::ConditionSet, n)
    sz(k) = cs.dests[k].table ? cs.nslots[k] : 0
    D = eachindex(cs.dests)
    return ConditionTable([fill(NaN, sz(k), n) for k in D], [fill(NaN32, sz(k), n) for k in D],
                          [fill(NaN32, sz(k), n) for k in D], [fill(NaN32, sz(k), n) for k in D], fill(NaN, n))
end

"""Work arrays of one task for `add_conditions!`."""
struct ConditionWork
    stack :: Vector{ISet}
    pieces :: Vector{CellPiece}
    point :: Vector{CellPiece}
    v0 :: Vector{Float64}
    v1 :: Vector{Float64}
    stamps :: Vector{Vector{Matrix{Int}}}  # per destination (map = "arrival"), per level
    done :: Vector{Int}                    # per destination: last period with an event (typemin: none)
    held :: Vector{Bool}                   # per destination: condition true at the end of the previous segment
end

ConditionWork(cs::ConditionSet, cells) =
    ConditionWork(fill(ISET_EMPTY, max(cs.stack_depth, 1)), CellPiece[], CellPiece[(0, 0, 0.0, 1.0)],
                  zeros(3 + length(cs.file_vars)), zeros(3 + length(cs.file_vars)),
                  [d.map == "arrival" ? [zeros(Int, l.nbx, l.nby) for l in cells.levels] : Matrix{Int}[]
                   for d in cs.dests],
                  fill(typemin(Int), length(cs.dests)), fill(false, length(cs.dests)))

"""
    add_conditions!(buf, work, id, cs, cells, grid, bins, p, vars; obs_interval_s,
                    detection, occupancy_every, max_cells, uv, depth_lost,
                    table, col, count_rejected)

Evaluate the destinations of `cs` for one particle (path `p`, values of
the file variables `vars[k]` over obs) and record the counts in `buf`
(`ConditionBuffer`) and its table entries in column `col` of `table`
(`ConditionTable` or nothing). `id` (> 0) identifies the particle for the
stamps of the arrival maps (distinct for each particle of a task).
"""
function add_conditions!(buf::ConditionBuffer, w::ConditionWork, id, cs::ConditionSet, cells, grid,
                         bins::ConnectivityBins, p::ParticlePath, vars; obs_interval_s, detection = "segments",
                         occupancy_every = 0, max_cells = 50, uv = nothing, depth_lost = NaN,
                         table = nothing, col = 0, count_rejected = false)
    b = release_bin(bins, p.release)
    (b == 0 || p.status == NOT_RELEASED) && return buf
    in_window(buf, b) || return buf
    bw = b - buf.b0 + 1
    release = p.release
    fill!(w.done, typemin(Int)); fill!(w.held, false)
    nobs = length(p.lon)
    kmax = min(nobs, floor(Int, bins.max_delay_s / abs(obs_interval_s) + 1e-9) + 1)
    nf = length(cs.file_vars)
    v0, v1 = w.v0, w.v1
    u0, vv0, t0 = NaN, NaN, NaN
    last = 0
    points = detection == "points"
    for k in 1:kmax
        @inbounds lon, lat = Float64(p.lon[k]), Float64(p.lat[k])
        (isfinite(lon) && isfinite(lat)) || break
        t = obs_time(p, k, obs_interval_s)
        v1[1], v1[2], v1[3] = lon, lat, abs(t - release) / 86400
        @inbounds for f in 1:nf
            v1[3 + f] = Float64(vars[f][k])
        end
        u, vv = NaN, NaN
        if cs.needs_cells
            u, vv = uv === nothing ? cell_coordinates(grid, lon, lat) : (@inbounds (uv[1][k], uv[2][k]))
            ci, cj = ocean_cell(cells, u, vv)
            w.point[1] = (ci, cj, 0.0, 1.0)
        end
        if k == 1 || points
            seg = SegmentValues(v1, v1, t, t, w.point)
            for d in eachindex(cs.dests)
                condition_segment!(buf, w, d, cs, cells, bins, seg, b, bw, release, id, table, col, k == 1)
            end
        else
            skip = false
            if cs.needs_cells
                if segment_jump(u0, vv0, u, vv, max_cells)
                    skip = true
                    count_rejected && (buf.rejected[] += 1)
                else
                    segment_pieces!(w.pieces, u0, vv0, u, vv)
                end
            end
            if !skip
                seg = SegmentValues(v0, v1, t0, t, w.pieces)
                for d in eachindex(cs.dests)
                    condition_segment!(buf, w, d, cs, cells, bins, seg, b, bw, release, id, table, col, false)
                end
            end
        end
        # Condition true at age ka Δdt (observation k).
        if occupancy_every > 0 && k > 1 && (k - 1) % occupancy_every == 0
            ka = (k - 1) ÷ occupancy_every
            if ka <= bins.nd
                seg = SegmentValues(v1, v1, t, t, w.point)
                for d in eachindex(cs.dests)
                    cs.dests[d].occupancy || continue
                    s = condition_set(cs.progs[d], w.stack, seg, cells, cs.areas, cs.cal)
                    s.n > 0 && push!(buf.holds[d], b + bins.nb * (ka - 1))
                end
            end
        end
        v0 .= v1
        u0, vv0, t0, last = u, vv, t, k
    end
    followed = last > 0 ? t0 : NaN
    # Path from the last observation to the loss position (no tracer known there).
    lost = is_lost(p.status) && isfinite(p.time_lost)
    lost && last > 0 && (followed = p.time_lost)
    if lost && !points && last > 0 && abs(p.time_lost - release) > abs(t0 - release) &&
       delay_bin(bins, abs(p.time_lost - release)) > 0
        t = p.time_lost
        v1[1], v1[2], v1[3] = p.lon_lost, p.lat_lost, abs(t - release) / 86400
        for f in 1:nf
            v1[3 + f] = 3 + f == cs.depth_slot ? depth_lost : NaN
        end
        skip = false
        if cs.needs_cells
            u, vv = cell_coordinates(grid, p.lon_lost, p.lat_lost)
            if segment_jump(u0, vv0, u, vv, max_cells)
                skip = true
                count_rejected && (buf.rejected[] += 1)
            else
                segment_pieces!(w.pieces, u0, vv0, u, vv)
            end
        end
        if !skip
            seg = SegmentValues(v0, v1, t0, t, w.pieces)
            for d in eachindex(cs.dests)
                cs.tracers[d] && continue
                condition_segment!(buf, w, d, cs, cells, bins, seg, b, bw, release, id, table, col, false)
            end
        end
    end
    table === nothing || (table.followed_until[col] = followed)
    return buf
end

# Events of destination d on one segment (or at the release point: `first`).
function condition_segment!(buf, w, d, cs, cells, bins, seg, b, bw, release, id, table, col, first)
    dest = cs.dests[d]
    # Nothing more to find: first fulfilment already found, no reset, no map of arrivals.
    dest.count == "first" && dest.reset == "none" && dest.map != "arrival" && w.done[d] != typemin(Int) &&
        return nothing
    S = condition_set(cs.progs[d], w.stack, seg, cells, cs.areas, cs.cal)
    S.overflow && (buf.overflow[] += 1)
    time(s) = seg.t0 + s * (seg.t1 - seg.t0)
    if dest.count == "entries"
        if first
            w.held[d] = S.n > 0
            return nothing
        end
        for k in 1:S.n
            lo = S.lo[k]
            lo == 0.0 && w.held[d] && continue          # continuation from the previous segment
            condition_event!(buf, w, d, cs, cells, bins, seg, lo, time(lo), b, bw, release, table, col)
        end
        w.held[d] = S.n > 0 && S.hi[S.n] >= 1.0
    else
        if dest.reset == "none"
            if S.n > 0 && w.done[d] == typemin(Int)
                condition_event!(buf, w, d, cs, cells, bins, seg, S.lo[1], time(S.lo[1]), b, bw, release, table, col)
                w.done[d] = 0
            end
        else
            for k in 1:S.n
                tlo, thi = time(S.lo[k]), time(S.hi[k])
                p = period_index(dest, cs.cal, tlo)
                if p > w.done[d]
                    condition_event!(buf, w, d, cs, cells, bins, seg, S.lo[k], tlo, b, bw, release, table, col)
                    w.done[d] = p
                end
                # Periods starting while the condition holds: event at their start.
                tb = period_start(dest, cs.cal, p + 1)
                while tb <= thi
                    pb = p + 1
                    if pb > w.done[d]
                        s = seg.t1 == seg.t0 ? 0.0 : (tb - seg.t0) / (seg.t1 - seg.t0)
                        condition_event!(buf, w, d, cs, cells, bins, seg, s, tb, b, bw, release, table, col)
                        w.done[d] = pb
                    end
                    p = pb
                    tb = period_start(dest, cs.cal, p + 1)
                end
            end
        end
    end
    # First entry in each cell (block) while the condition holds.
    if dest.map == "arrival" && S.n > 0
        levels = cells.levels
        for (i, j, s_in, s_out) in seg.pieces
            ci, cj = checked_ocean_cell(cells, i, j)
            ci > 0 || continue
            s = NaN
            for k in 1:S.n
                if S.hi[k] >= s_in && S.lo[k] <= s_out
                    s = max(S.lo[k], s_in); break
                end
            end
            isnan(s) && continue
            a = delay_bin(bins, abs(time(s) - release))
            a == 0 && continue
            for l in eachindex(levels)
                I, J = block_index(levels[l].block, ci, cj)
                st = w.stamps[d][l]
                @inbounds st[I, J] == id && continue
                @inbounds st[I, J] = id
                L = levels[l]
                push!(buf.map_arrival[d][l], linear_index4((L.nbx, L.nby, buf.nw, bins.nd), I, J, bw, a))
            end
        end
    end
    return nothing
end

# One event of destination d at fraction s (time t) of the segment.
function condition_event!(buf, w, d, cs, cells, bins, seg, s, t, b, bw, release, table, col)
    dest = cs.dests[d]
    a = delay_bin(bins, abs(t - release))
    a == 0 && return nothing
    push!(buf.event[d], b + bins.nb * (a - 1))
    p = 0
    if dest.reset != "none"
        p = period_index(dest, cs.cal, t)
        q = p - cs.pfirst[d] + 1
        1 <= q <= cs.nperiods[d] && push!(buf.event_period[d], b + bins.nb * (q - 1))
    end
    if dest.map == "first"
        # Cell entered at s: the last piece starting at or before s.
        ci = cj = 0
        for (i, j, s_in, _) in seg.pieces
            s_in <= s || break
            ci, cj = checked_ocean_cell(cells, i, j)
        end
        if ci > 0
            for (l, L) in enumerate(cells.levels)
                I, J = block_index(L.block, ci, cj)
                push!(buf.map_first[d][l], I + L.nbx * ((J - 1) + L.nby * (bw - 1)))
            end
        end
    end
    if table !== nothing && dest.table
        slot = dest.reset == "none" ? 1 : p - period_index(dest, cs.cal, release) + 1
        if 1 <= slot <= cs.nslots[d] && isnan(table.time[d][slot, col])
            at(k) = seg.v0[k] + s * (seg.v1[k] - seg.v0[k])
            table.time[d][slot, col] = t
            table.lon[d][slot, col] = at(1)
            table.lat[d][slot, col] = at(2)
            table.depth[d][slot, col] = cs.depth_slot > 0 ? at(cs.depth_slot) : NaN
        end
    end
    return nothing
end

"""Bytes of the dense arrays by destination cell, per release bin (cells and maps)."""
function window_bytes_per_bin(cells, cell_levels::Bool, occupancy, cs, nd)
    bytes = 0
    for L in cells.levels
        cell_levels && (bytes += L.nbx * L.nby * nd * 4 * (occupancy ? 2 : 1))
        cs === nothing && continue
        for d in cs.dests
            d.map == "arrival" && (bytes += L.nbx * L.nby * nd * 4)
            d.map == "first" && (bytes += L.nbx * L.nby * 4)
        end
    end
    return bytes
end
