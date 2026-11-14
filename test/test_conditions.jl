# Destinations defined by a condition (src/Connectivity/conditions.jl,
# destinations.jl) and the release-bin groups of `enoch connectivity`.
using Enoch: parse_condition, compile_condition, condition_names, ConditionSyntaxError, CondOp,
             ISet, ISET_EMPTY, ISET_FULL, iset_add, iset_intersect, iset_union, iset_complement, linear_compare,
             condition_set, SegmentValues, days_from_civil, civil_from_days, condition_calendar, cal_date,
             calendar_set, CAL_YEAR, CAL_MONTH, CAL_DOY, read_polygon, inside_polygon, area_mask,
             ConditionSet, ConditionBuffer, ConditionWork, ConditionCounts, ConditionTable, add_conditions!,
             parse_destination, segment_pieces!, segment_jump, CellPiece, checked_ocean_cell,
             DestinationCells, ConnectivityBins, ConnectivityCounts, merge_counts!, ParticlePath, add_particle!,
             new_stamps, cell_coordinates, run_connectivity, validate_parameters, run_seeding, run_advection,
             read_grid, RegularLonLatCGrid, ParameterError, COMPLETED, LOST_COAST, ACTIVE, NOT_RELEASED
using NCDatasets
using Random

# Membership of s in an interval set.
in_iset(S, s) = any(k -> S.lo[k] - 1e-12 <= s <= S.hi[k] + 1e-12, 1:S.n)

@testset "conditions" begin
    @testset "parser" begin
        n = parse_condition("depth > 600 and (voavt >= 0.1 or not in pit) and month in {12, 1, 2}")
        vars, areas = condition_names(n)
        @test sort(vars) == ["depth", "month", "voavt"] && areas == ["pit"]
        @test parse_condition("true") isa Enoch.CondTrue
        @test parse_condition("lat in [-1.5e1, 40.5]") == Enoch.CondRange("lat", -15.0, 40.5)
        @test parse_condition("x<=-3") == Enoch.CondCompare("x", 4, -3.0)
        for bad in ("", "depth >", "depth = 600", "depth > 600 and", "(depth > 1", "depth > 1)", "month in {13}",
                    "lat in [3, 2]", "depth in {1, 2}", "depth > abc", "in", "depth > 1 depth < 2", "a > 1 # c")
            @test_throws ConditionSyntaxError parse_condition(bad)
        end
        # Compilation: reverse Polish, stack depth, unknown names.
        slot(name) = name == "depth" ? 4 : name == "lon" ? 1 : nothing
        prog, depth = compile_condition(parse_condition("depth > 1 and (lon < 2 or in a)"), slot, x -> x == "a" ? 1 : nothing)
        @test [op.kind for op in prog] == Int8[2, 2, 5, 8, 7] && depth == 3
        @test_throws ArgumentError compile_condition(parse_condition("temp > 1"), slot, x -> nothing)
        @test_throws ArgumentError compile_condition(parse_condition("in b"), slot, x -> nothing)
        # Destination options.
        d = parse_destination("deep_w", Dict("condition" => "depth > 600", "reset" => "year", "year_start" => "08-01"))
        @test d.reset == "year" && d.year_start == (8, 1) && d.count == "first" && d.table && !d.occupancy
        for bad in (("1x", "depth > 1"), ("a", Dict("condition" => "depth > 1", "colour" => 1)),
                    ("a", Dict("map" => "first")), ("a", Dict("condition" => "depth > 1", "map" => "both")),
                    ("a", Dict("condition" => "depth > 1", "year_start" => "08-01")),
                    ("a", Dict("condition" => "depth > 1", "reset" => "year", "year_start" => "02-30")),
                    ("a", Dict("condition" => "depth > 1", "map" => "arrival", "reset" => "year")),
                    ("a", Dict("condition" => "depth > 1", "map" => "arrival", "count" => "entries")),
                    ("a", Dict("condition" => "depth > 1", "occupancy" => "yes")), ("a", 3))
            @test_throws Union{ArgumentError, ConditionSyntaxError} parse_destination(bad...)
        end
    end

    @testset "interval sets and linear comparisons" begin
        rng = MersenneTwister(5)
        # Random sets built by additions: membership = union of the added intervals.
        for _ in 1:2000
            S, added = ISET_EMPTY, Tuple{Float64, Float64}[]
            for _ in 1:rand(rng, 0:3)
                a = rand(rng); b = a + 0.3 * rand(rng)
                S = iset_add(S, a, b); push!(added, (a, min(b, 1.0)))
            end
            T = iset_add(iset_add(ISET_EMPTY, rand(rng) * 0.5, 0.5 + rand(rng) * 0.5), 0.9, 1.0)
            for s in range(0, 1; length = 101)
                inS = any(x -> x[1] <= s <= x[2], added)
                @test in_iset(S, s) == inS
                @test in_iset(iset_intersect(S, T), s) == (inS && in_iset(T, s))
                @test in_iset(iset_union(S, T), s) == (inS || in_iset(T, s))
                # Complement: boundaries belong to both sides (closed intervals).
                onb = any(k -> abs(s - S.lo[k]) < 1e-12 || abs(s - S.hi[k]) < 1e-12, 1:S.n)
                onb || @test in_iset(iset_complement(S), s) == !inS
            end
            @test issorted(collect(S.lo[1:S.n])) && all(k -> S.hi[k] < S.lo[k + 1], 1:S.n - 1)
        end
        @test iset_complement(ISET_EMPTY).n == 1 && iset_complement(ISET_FULL).n == 0
        # Capacity: more pieces than the capacity are merged, and flagged.
        S = ISET_EMPTY
        for k in 0:9
            S = iset_add(S, k / 10, k / 10 + 0.01)
        end
        @test S.n == 8 && S.overflow && in_iset(S, 0.905)
        # Linear comparisons against dense sampling.
        for _ in 1:20000
            v0, v1, c = rand(rng, -1:0.25:1), rand(rng, -1:0.25:1), rand(rng, -1:0.25:1)   # ties included
            rand(rng) < 0.5 && (v0 += rand(rng); v1 -= rand(rng))
            for op in 1:4
                holds(v) = op == 1 ? v > c : op == 2 ? v >= c : op == 3 ? v < c : v <= c
                S = linear_compare(v0, v1, op, c)
                for s in range(0, 1; length = 51)
                    v = v0 + s * (v1 - v0)
                    # Away from the crossing point the membership is exact.
                    abs(v - c) > 1e-9 && @test in_iset(S, s) == holds(v)
                end
            end
        end
        @test linear_compare(NaN, 1.0, 1, 0.0).n == 0
        @test linear_compare(1.0, 3.0, 1, 3.0).n == 0          # > 3 never strictly
        S = linear_compare(1.0, 3.0, 2, 3.0)                     # >= 3 at s = 1 only
        @test S.n == 1 && S.lo[1] == 1.0 && S.hi[1] == 1.0
    end

    @testset "calendar" begin
        @test days_from_civil(1970, 1, 1) == 0 && days_from_civil(1949, 12, 1) == -7336
        @test days_from_civil(2000, 3, 1) == 11017 && civil_from_days(11016) == (2000, 2, 29)
        for z in -800_000:997:800_000
            @test days_from_civil(civil_from_days(z)...) == z
        end
        # Consecutive days: dates increase by one day, months and years roll over.
        prev = civil_from_days(-10)
        for z in -9:20000
            y, m, d = civil_from_days(z)
            @test (y, m, d) > prev && (d == prev[3] + 1 || d == 1)
            prev = (y, m, d)
        end
        cal = condition_calendar("seconds since 1949-12-01 00:00:00")
        @test cal_date(cal, 933336000.0)[1:3] == (1979, 6, 29)          # T0 of the MED12 run (job 164911)
        @test cal_date(condition_calendar("seconds since 2000-01-01"), -1.0)[1:3] == (1999, 12, 31)
        @test cal_date(condition_calendar("seconds since 2000-01-01 12:30:00"), 41400.0)[1:3] == (2000, 1, 2)
        @test_throws ArgumentError condition_calendar("days since 2000-01-01")
        @test_throws ArgumentError condition_calendar("seconds since yesterday")
        # Calendar sets against dense sampling (segments up to 70 days, both directions).
        rng = MersenneTwister(2)
        for _ in 1:300
            t0 = rand(rng) * 4e8; t1 = t0 + (rand(rng) - 0.3) * 70 * 86400
            for (code, test) in ((CAL_MONTH, v -> v in (12.0, 1.0, 2.0)), (CAL_DOY, v -> v >= 100),
                                 (CAL_YEAR, v -> v >= 1955))
                S = calendar_set(test, code, cal, t0, t1)
                for s in range(0, 1; length = 400)
                    y, m, d, day = cal_date(cal, t0 + s * (t1 - t0))
                    v = code == CAL_MONTH ? m : code == CAL_YEAR ? y : day - days_from_civil(y, 1, 1) + 1
                    in_iset(S, s) == test(v) || (@test in_iset(S, s) == test(v))
                end
            end
        end
    end

    @testset "segments: pieces and conditions against dense sampling" begin
        g = RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 9.0, lat_min_deg = 0.0, lat_max_deg = 7.0,
                                 dlon_deg = 1.0, dlat_deg = 1.0, nz = 1, depth_max_m = 10.0, land_border = false)
        c = DestinationCells(g)
        pieces = CellPiece[]
        rng = MersenneTwister(9)
        for _ in 1:500
            u0, v0 = 1 + 9 * rand(rng), 1 + 7 * rand(rng)
            u1, v1 = u0 + 4 * (rand(rng) - 0.5), v0 + 4 * (rand(rng) - 0.5)
            segment_jump(u0, v0, u1, v1, 50) && continue
            segment_pieces!(pieces, u0, v0, u1, v1)
            @test pieces[1][3] == 0.0 && pieces[end][4] == 1.0
            @test all(k -> pieces[k][4] == pieces[k + 1][3], 1:length(pieces) - 1)
            for s in range(0, 1; length = 300)
                i, j = floor(Int, u0 + s * (u1 - u0) + 0.5), floor(Int, v0 + s * (v1 - v0) + 0.5)
                k = findlast(p -> p[3] <= s, pieces)
                # Away from cell edges, the piece containing s is the cell of the point.
                (abs(s - pieces[k][3]) > 1e-9 && abs(s - pieces[k][4]) > 1e-9) && @test (pieces[k][1], pieces[k][2]) == (i, j)
            end
        end
        @test segment_pieces!(pieces, 2.2, 3.1, 2.2, 3.1) == [(2, 3, 0.0, 1.0)]
        # A compound condition with an area and a calendar test, on random segments.
        area = [[2.6, 1.6], [6.4, 1.6], [6.4, 4.4], [2.6, 4.4]]          # T points lon 3..6, lat 2..4
        mask = area_mask(c, g, read_polygon(area))
        @test count(mask) == 12 && mask[4, 3] && !mask[3, 3]
        cal = condition_calendar("seconds since 2000-01-01 00:00:00")
        slot(n) = n == "lon" ? 1 : n == "lat" ? 2 : n == "age_days" ? 3 : n == "depth" ? 4 : nothing
        text = "(depth > 100 and in box) or (not (lat < 3) and doy >= 3 and age_days <= 2.5)"
        prog, sd = compile_condition(parse_condition(text), slot, x -> 1)
        stack = fill(ISET_EMPTY, sd)
        cond(lon, lat, age, depth, t) = begin
            i, j = floor(Int, lon + 1.5), floor(Int, lat + 1.5)
            inbox = 1 <= i <= 10 && 1 <= j <= 8 && mask[i, j]
            y, m, d, day = cal_date(cal, t)
            (depth > 100 && inbox) || (!(lat < 3) && day - days_from_civil(y, 1, 1) + 1 >= 3 && age <= 2.5)
        end
        nfirst = 0
        for _ in 1:3000
            x0, y0 = 9 * rand(rng), 7 * rand(rng)
            x1, y1 = clamp(x0 + 3 * (rand(rng) - 0.5), 0, 9), clamp(y0 + 3 * (rand(rng) - 0.5), 0, 7)
            d0, d1 = 200 * rand(rng), 200 * rand(rng)
            t0 = 86400 * 4 * rand(rng); t1 = t0 + 86400
            a0 = 3 * rand(rng); a1 = a0 + 1
            segment_pieces!(pieces, cell_coordinates(g, x0, y0)..., cell_coordinates(g, x1, y1)...)
            seg = SegmentValues([x0, y0, a0, d0], [x1, y1, a1, d1], t0, t1, pieces)
            S = condition_set(prog, stack, seg, c, [mask], cal)
            ss = range(0, 1; length = 2001)
            truth = [cond(x0 + s * (x1 - x0), y0 + s * (y1 - y0), a0 + s, d0 + s * (d1 - d0), t0 + s * 86400) for s in ss]
            # Same first point (to the sampling step), same membership away from boundaries.
            kf = findfirst(truth)
            if kf === nothing
                @test S.n == 0 || (S.hi[S.n] - S.lo[1] < 1e-3 || all(k -> S.hi[k] - S.lo[k] < 1e-3, 1:S.n))
            else
                nfirst += 1
                @test S.n > 0 && abs(S.lo[1] - ss[kf]) <= 1e-3
            end
            mism = count(k -> in_iset(S, ss[k]) != truth[k], eachindex(ss))
            @test mism <= 6                       # only at the boundaries of the pieces
        end
        @test nfirst > 500
        # Polygons from a file; even–odd rule.
        mktempdir() do dir
            f = joinpath(dir, "box.txt")
            write(f, "# box\n2.6 1.6\n6.4, 1.6\n6.4\t4.4\n2.6 4.4  # last\n")
            @test read_polygon("box.txt", dir) == [(2.6, 1.6), (6.4, 1.6), (6.4, 4.4), (2.6, 4.4)]
            write(f, "1 2 3\n")
            @test_throws ArgumentError read_polygon("box.txt", dir)
            @test_throws ArgumentError read_polygon("missing.txt", dir)
            @test_throws ArgumentError read_polygon([[1, 2], [3, 4]])
        end
        @test inside_polygon([(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)], 1.0, 1.0)
        @test !inside_polygon([(0.0, 0.0), (2.0, 0.0), (1.0, 1.0), (2.0, 2.0), (0.0, 2.0)], 1.5, 1.0)
    end

    @testset "single particles" begin
        g = RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 9.0, lat_min_deg = 0.0, lat_max_deg = 7.0,
                                 dlon_deg = 1.0, dlat_deg = 1.0, nz = 1, depth_max_m = 10.0, land_border = false)
        c = DestinationCells(g)
        info = Dict{String, Any}("advection.direction" => "forward", "time_units" => "seconds since 2000-01-01 00:00:00",
                                 "advection.start_time_s" => 0.0, "advection.duration_s" => 300.0,
                                 "advection.tracking_duration_s" => 40.0)
        dests = Dict{String, Any}("deep" => "depth > 40",
                                  "deepent" => Dict("condition" => "depth > 40", "count" => "entries", "occupancy" => true),
                                  "east" => Dict("condition" => "lon > 3.5 and depth > 20", "map" => "first"),
                                  "eastarr" => Dict("condition" => "depth >= 30", "map" => "arrival"),
                                  "box" => "in box", "warm" => "temp > 15", "always" => "true")
        params = Dict("destinations" => dests,
                      "areas" => Dict{String, Any}("box" => [[3.6, 1.5], [4.6, 1.5], [4.6, 2.5], [3.6, 2.5]]))
        cs = ConditionSet(params, c, g, info, ["depth", "temp", "other"])
        @test [d.name for d in cs.dests] == ["always", "box", "deep", "deepent", "east", "eastarr", "warm"]
        @test cs.file_vars == ["depth", "temp"] && cs.needs_cells && cs.depth_slot == 4
        @test cs.tracers == [false, false, false, false, false, false, true]
        idx(n) = findfirst(d -> d.name == n, cs.dests)
        bins = ConnectivityBins(0.0, "forward", 100.0, 10.0, 40.0, 3)
        run1(p, vars; points = false, depth_lost = NaN) = begin
            buf = ConditionBuffer(cs, c, 1:3); w = ConditionWork(cs, c); tab = ConditionTable(cs, 1)
            add_conditions!(buf, w, 1, cs, c, g, bins, p, vars; obs_interval_s = 10.0, occupancy_every = 1,
                            table = tab, col = 1, detection = points ? "points" : "segments", depth_lost)
            tot = ConditionCounts(cs, c, 3, 4, 3)
            merge_counts!(tot, buf)
            tot, tab
        end
        lat = fill(2.0, 5)
        # Released at 100 s (bin 2), along lat 2, every 10 s; depth 10 30 50 30 50.
        p = ParticlePath([2.0, 3.0, 5.0, 5.2, 5.4], lat, nothing, 100.0, COMPLETED, NaN, NaN, NaN)
        depth, temp = [10.0, 30.0, 50.0, 30.0, 50.0], [14.0, 14.0, 14.0, 16.0, 16.0]
        tot, tab = run1(p, [depth, temp])
        ev(n) = findall(!iszero, tot.event[idx(n)])
        # depth > 40 first at 115 s (depth 30 → 50 between 110 and 120 s): delay 15, bin 2.
        @test ev("deep") == [CartesianIndex(2, 2)] && tab.time[idx("deep")][1] == 115.0
        @test tab.lon[idx("deep")][1] == 4.0f0 && tab.depth[idx("deep")][1] == 40.0f0 && tab.lat[idx("deep")][1] == 2.0f0
        # Entries: 115 s and 135 s; condition at ages 20 s and 40 s (occupancy).
        @test ev("deepent") == [CartesianIndex(2, 2), CartesianIndex(2, 4)] && tab.time[idx("deepent")][1] == 115.0
        @test findall(!iszero, tot.holds[idx("deepent")]) == [CartesianIndex(2, 2), CartesianIndex(2, 4)]
        # Area: T point (lon 4, lat 2) = cell (5, 3), entered at lon 3.5 (112.5 s).
        @test ev("box") == [CartesianIndex(2, 2)] && tab.time[idx("box")][1] == 112.5 && tab.depth[idx("box")][1] == 35.0f0
        @test ev("east") == [CartesianIndex(2, 2)] && findall(!iszero, tot.map_first[idx("east")][1]) == [CartesianIndex(5, 3, 2)]
        # Arrival map while depth >= 30: cell 4 at 110 s (s = 1 of the first segment), 5 at 112.5 s, 6 at 117.5 s.
        @test findall(!iszero, tot.map_arrival[idx("eastarr")][1]) ==
              CartesianIndex.([(4, 3, 2, 1), (5, 3, 2, 2), (6, 3, 2, 2)])
        @test ev("eastarr") == [CartesianIndex(2, 1)]
        # Tracer: temp 14 → 16 between 120 and 130 s, > 15 from 125 s; true at the release (delay 0).
        @test tab.time[idx("warm")][1] == 125.0 && ev("warm") == [CartesianIndex(2, 3)]
        @test ev("always") == [CartesianIndex(2, 1)] && tab.time[idx("always")][1] == 100.0
        # Points: the passages between observations are missed (depth > 40 only at 120 s;
        # no observed position in the box cell: lon 2, 3, 5, 5.2, 5.4).
        tot, tab = run1(p, [depth, temp]; points = true)
        @test tab.time[idx("deep")][1] == 120.0 && isnan(tab.time[idx("box")][1]) &&
              findall(!iszero, tot.event[idx("deepent")]) == [CartesianIndex(2, 2), CartesianIndex(2, 4)]
        # Entries: a condition true at the release is not an entry; true until the end: one entry.
        tot, tab = run1(p, [[50.0, 50.0, 30.0, 50.0, 50.0], temp])
        @test findall(!iszero, tot.event[idx("deepent")]) == [CartesianIndex(2, 3)] &&
              tab.time[idx("deepent")][1] == 125.0 && tab.time[idx("deep")][1] == 100.0
        # Lost after the third observation (at 125 s, depth 70, lon 6.5): the path to the loss
        # position counts for position and depth conditions, not for tracers (depth 30 → 70
        # between 120 and 125 s: 40 m at 121.25 s).
        pl = ParticlePath([2.0, 3.0, 5.0, NaN, NaN], lat, nothing, 100.0, LOST_COAST, 125.0, 6.5, 2.0)
        tot, tab = run1(pl, [[10.0, 30.0, 30.0, NaN, NaN], [14.0, 14.0, 14.0, NaN, NaN]]; depth_lost = 70.0)
        @test tab.time[idx("deep")][1] == 121.25 && isnan(tab.time[idx("warm")][1])
        @test tab.followed_until[1] == 125.0
        # Not released, or outside the bins or the window: nothing.
        pn = ParticlePath(fill(NaN, 5), lat, nothing, 150.0, NOT_RELEASED, NaN, NaN, NaN)
        tot, tab = run1(pn, [depth, temp])
        @test all(e -> sum(e) == 0, tot.event) && isnan(tab.followed_until[1])
        buf = ConditionBuffer(cs, c, 3:3)
        add_conditions!(buf, ConditionWork(cs, c), 1, cs, c, g, bins, p, [depth, temp]; obs_interval_s = 10.0)
        @test all(isempty, buf.event)
    end

    @testset "reset by year and month" begin
        g = RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 9.0, lat_min_deg = 0.0, lat_max_deg = 7.0,
                                 dlon_deg = 1.0, dlat_deg = 1.0, nz = 1, depth_max_m = 10.0, land_border = false)
        c = DestinationCells(g)
        day = 86400.0
        # Origin 2000-01-01; observations every 30 days for 3 years from 2000-01-01.
        info = Dict{String, Any}("advection.direction" => "forward", "time_units" => "seconds since 2000-01-01",
                                 "advection.start_time_s" => 0.0, "advection.duration_s" => 1200 * day,
                                 "advection.tracking_duration_s" => 1110 * day)
        dests = Dict{String, Any}(
            "winter" => Dict("condition" => "depth > 600 and month in {12, 1, 2, 3}", "reset" => "year",
                             "year_start" => "08-01", "occupancy" => true),
            "deep_y" => Dict("condition" => "depth > 600", "reset" => "year"),
            "deep_m" => Dict("condition" => "depth > 600", "reset" => "month", "map" => "first"),
            "deep_e" => Dict("condition" => "depth > 600", "count" => "entries", "reset" => "year"))
        cs = ConditionSet(Dict("destinations" => dests, "areas" => Dict{String, Any}()), c, g, info, ["depth"])
        idx(n) = findfirst(d -> d.name == n, cs.dests)
        @test cs.pfirst[idx("winter")] == 1999 && cs.nperiods[idx("winter")] == 4          # from 1 Aug 1999, 1 Aug 2002
        @test cs.pfirst[idx("deep_y")] == 2000 && cs.nperiods[idx("deep_y")] == 4
        @test cs.pfirst[idx("deep_m")] == 12 * 2000 && cs.nslots[idx("deep_y")] == 5
        nobs = 38
        times = (0:nobs - 1) .* 30 * day
        # Deep (700 m) all the time: first fulfilment at the release, then at each period start.
        depth = fill(700.0, nobs)
        bins = ConnectivityBins(0.0, "forward", 100 * day, 30 * day, 1110 * day, 12)
        p = ParticlePath(fill(4.0, nobs), fill(2.0, nobs), nothing, 0.0, COMPLETED, NaN, NaN, NaN)
        buf = ConditionBuffer(cs, c, 1:12); w = ConditionWork(cs, c); tab = ConditionTable(cs, 1)
        add_conditions!(buf, w, 1, cs, c, g, bins, p, [depth]; obs_interval_s = 30 * day, occupancy_every = 1,
                        table = tab, col = 1)
        tot = ConditionCounts(cs, c, 12, 37, 12); merge_counts!(tot, buf)
        cal = cs.cal
        t(y, m, d) = (days_from_civil(y, m, d) - days_from_civil(2000, 1, 1)) * day
        # Years: 2000-01-01 (release), 2001-01-01, 2002-01-01, 2003-01-01 (≤ 1110 days).
        @test isequal(tab.time[idx("deep_y")][:, 1], [0.0, t(2001, 1, 1), t(2002, 1, 1), t(2003, 1, 1), NaN])
        @test vec(sum(tot.event_period[idx("deep_y")]; dims = 1)) == [1, 1, 1, 1]
        # Months: one event per month (37 months within 1110 days: Jan 2000 .. Jan 2003).
        @test sum(tot.event[idx("deep_m")]) == 37 && sum(tot.map_first[idx("deep_m")][1]) == 37
        # Winter (Dec–Mar) from 1 August: release (Jan 2000, period 1999), then 1 Dec 2000, 2001, 2002.
        @test isequal(tab.time[idx("winter")][:, 1], [0.0, t(2000, 12, 1), t(2001, 12, 1), t(2002, 12, 1), NaN])
        @test vec(sum(tot.event_period[idx("winter")]; dims = 1)) == [1, 1, 1, 1]
        # Entries: none (deep from the release).
        @test sum(tot.event[idx("deep_e")]) == 0
        # Occupancy: condition true at the observations in Dec–Mar.
        @test sum(tot.holds[idx("winter")]) == count(k -> cal_date(cal, times[k])[2] in (12, 1, 2, 3), 2:nobs)
        # Deep only in Feb 2001 and Feb 2002 (one observation each), shallow otherwise.
        feb = [cal_date(cal, x)[1:2] in ((2001, 2), (2002, 2)) for x in times]
        depth2 = [f ? 700.0 : 100.0 for f in feb]
        buf = ConditionBuffer(cs, c, 1:12); w = ConditionWork(cs, c); tab = ConditionTable(cs, 1)
        add_conditions!(buf, w, 1, cs, c, g, bins, p, [depth2]; obs_interval_s = 30 * day, table = tab, col = 1)
        tot = ConditionCounts(cs, c, 12, 37, 12); merge_counts!(tot, buf)
        @test sum(tot.event[idx("deep_e")]) == 2 && vec(sum(tot.event_period[idx("deep_e")]; dims = 1)) == [0, 1, 1, 0]
        # Feb 2001 is in the winter period 2000 (from 1 Aug 2000), Feb 2002 in 2001.
        @test vec(sum(tot.event_period[idx("winter")]; dims = 1)) == [0, 1, 1, 0]
        wt = tab.time[idx("winter")][:, 1]
        @test isnan(wt[1]) && isnan(wt[4]) && isnan(wt[5])
        @test cal_date(cal, wt[2])[1] == 2001 && cal_date(cal, wt[2])[2] in (1, 2)     # crossing 600 m in Jan or Feb
        @test cal_date(cal, wt[3])[1] == 2002 && cal_date(cal, wt[3])[2] in (1, 2)
        # Backward runs: no reset.
        ib = copy(info); ib["advection.direction"] = "backward"
        @test_throws ArgumentError ConditionSet(Dict("destinations" => dests, "areas" => Dict{String, Any}()), c, g, ib, ["depth"])
    end

    @testset "from trajectory files" begin
        mktempdir() do dir
            cd(dir) do
                write_test_vortex("member01")
                seed = Dict("seeding" => Dict("method" => "gaussian", "label" => "U", "rng_seed" => 4,
                                              "grid_file" => "member01/vortex_mesh_mask.nc"),
                            "gaussian" => Dict("center_lon_deg" => [0.0, 1.2], "center_lat_deg" => [45.0, 45.5],
                                               "sigma_deg" => 0.4, "particles_per_center" => 150,
                                               "release" => "uniform", "release_step_s" => 1800.0,
                                               "release_times_s" => [0.0, 86400.0]))
                run_seeding(validate_parameters(seed, "seed"); verbose = false)
                raw = Dict("input" => Dict{String, Any}("grid_file" => "member01/vortex_mesh_mask.nc",
                                                        "u_files" => "member01/vortex_grid_U*.nc",
                                                        "v_files" => "member01/vortex_grid_V*.nc",
                                                        "w_files" => "member01/vortex_grid_W*.nc"),
                           "ensemble" => Dict("members" => [1]),
                           "particles" => Dict("labels" => ["U"]),
                           "tracers" => Dict("names" => ["angdist"], "files" => ["member01/vortex_grid_T_*.nc"]),
                           "advection" => Dict("timestep_s" => 1800.0, "duration_s" => 172800.0,
                                               "tracking_duration_s" => 86400.0),
                           "diffusion" => Dict("kh_m2_s" => 2000.0),
                           "boundaries" => Dict("coast" => "lost"),
                           "output" => Dict{String, Any}("directory" => "traj", "output_interval_s" => 10800.0))
                params = validate_parameters(raw, "advect")
                run_advection(params; verbose = false)
                run_advection(params; nparts = 3, task = (1, 1), verbose = false)        # 3 part files
                raw32 = deepcopy(raw); raw32["output"]["directory"] = "traj32"; raw32["output"]["precision"] = "float32"
                run_advection(validate_parameters(raw32, "advect"); verbose = false)

                box = [[0.3, 44.6], [1.1, 44.6], [1.1, 45.4], [0.3, 45.4]]
                dests = Dict{String, Any}(
                    "east" => "lon > 0.5",
                    "ring" => Dict("condition" => "angdist in [0.6, 0.8]", "occupancy" => true),
                    "inbox" => Dict("condition" => "in box", "map" => "first"),
                    "boxarr" => Dict("condition" => "lat > 45 or in box", "map" => "arrival"),
                    "north" => Dict("condition" => "lat > 45.3", "count" => "entries", "occupancy" => true),
                    "day2" => "doy >= 2 and lon < 0")
                conn = Dict("input" => Dict{String, Any}("trajectory_files" => "traj/traj_{label}_m{member}.nc",
                                                         "grid_file" => "member01/vortex_mesh_mask.nc"),
                            "ensemble" => Dict("members" => [1]),
                            "particles" => Dict("labels" => ["U"]),
                            "connectivity" => Dict{String, Any}("release_bin_s" => 21600.0, "delay_bin_s" => 10800.0,
                                                                "max_delay_s" => 86400.0, "occupancy" => true,
                                                                "cell_block" => [1, 3]),
                            "destinations" => dests,
                            "areas" => Dict{String, Any}("box" => box),
                            "output" => Dict{String, Any}("directory" => "conn"))
                path = only(run_connectivity(validate_parameters(conn, "connectivity"); verbose = false))
                read_all(f) = NCDataset(f) do ds
                    Dict(v => Array(ds[v].var) for v in keys(ds))
                end
                full = read_all(path)
                @test haskey(full, "first_arrival_b1") && haskey(full, "event_east") && haskey(full, "map_first_inbox_b3")
                @test size(full["event_east"]) == (8, 8) && size(full["map_arrival_boxarr_b1"]) == (61, 61, 8, 8)
                @test length(full["particle_trajectory"]) == 300 && !haskey(full, "time")

                # Independent reference from the file: dense sampling of every segment
                # (and of the path to the loss position for conditions without
                # tracers), conditions evaluated on the interpolated values.
                grid = read_grid("member01/vortex_mesh_mask.nc")
                c = DestinationCells(grid; blocks = [1, 3])
                mask = area_mask(c, grid, read_polygon(box))
                cal = condition_calendar("seconds since 2000-01-01 00:00:00")
                incell(lon, lat) = (cc = Enoch.ocean_cell(c, cell_coordinates(grid, lon, lat)...); cc[1] > 0 ? cc : nothing)
                inbox(lon, lat) = (cc = incell(lon, lat); cc !== nothing && mask[cc...])
                conds = Dict("east" => (lon, lat, a, t) -> lon > 0.5,
                             "ring" => (lon, lat, a, t) -> 0.6 <= a <= 0.8,
                             "inbox" => (lon, lat, a, t) -> inbox(lon, lat),
                             "boxarr" => (lon, lat, a, t) -> lat > 45 || inbox(lon, lat),
                             "north" => (lon, lat, a, t) -> lat > 45.3,
                             "day2" => (lon, lat, a, t) -> (cd = cal_date(cal, t); cd[4] - days_from_civil(cd[1], 1, 1) + 1 >= 2 && lon < 0))
                tracer_dest = Dict("ring" => true)
                dbin(τ) = τ <= 86400 * (1 + 1e-12) ? clamp(ceil(Int, τ / 10800 - 1e-9), 1, 8) : 0
                ref_event = Dict(n => zeros(Int32, 8, 8) for n in keys(conds))
                ref_time = Dict(n => fill(NaN, 300) for n in keys(conds))
                ref_holds = Dict(n => zeros(Int32, 8, 8) for n in ("ring", "north"))
                ref_first = zeros(Int32, 61, 61, 8)
                n = 2000
                NCDataset("traj/traj_U_m1.nc") do ds
                    lon, lat, ang = ds["lon"].var[:, :], ds["lat"].var[:, :], ds["angdist"].var[:, :]
                    r, st = ds["release_time"].var[:], ds["status"].var[:]
                    tl, ll, pl = ds["time_lost"].var[:], ds["lon_lost"].var[:], ds["lat_lost"].var[:]
                    for i in axes(lon, 2)
                        b = floor(Int, r[i] / 21600) + 1
                        K = [k for k in axes(lon, 1) if isfinite(lon[k, i])]
                        pts = [(lon[k, i], lat[k, i], ang[k, i], r[i] + (k - 1) * 10800.0) for k in K]
                        lostpt = st[i] in (2, 3, 4) && tl[i] > pts[end][4] ? (ll[i], pl[i], NaN, tl[i]) : nothing
                        for (name, f) in conds
                            seq = Tuple{Float64, Bool}[(pts[1][4], f(pts[1]...))]
                            plist = haskey(tracer_dest, name) || lostpt === nothing ? pts : [pts; lostpt]
                            for k in 2:length(plist)
                                a, z = plist[k - 1], plist[k]
                                for q in 1:n
                                    s = q / n
                                    push!(seq, (a[4] + s * (z[4] - a[4]),
                                                f(a[1] + s * (z[1] - a[1]), a[2] + s * (z[2] - a[2]),
                                                  a[3] + s * (z[3] - a[3]), a[4] + s * (z[4] - a[4]))))
                                end
                            end
                            if name == "north"                      # entries
                                for q in 2:length(seq)
                                    seq[q][2] && !seq[q - 1][2] && (a = dbin(seq[q][1] - r[i]); a > 0 && (ref_event[name][b, a] += 1))
                                end
                                q = findfirst(q -> seq[q][2] && !seq[q - 1][2], 2:length(seq))
                                q === nothing || (ref_time[name][i] = seq[q + 1][1])
                            else
                                q = findfirst(x -> x[2], seq)
                                if q !== nothing && dbin(seq[q][1] - r[i]) > 0
                                    ref_event[name][b, dbin(seq[q][1] - r[i])] += 1
                                    ref_time[name][i] = seq[q][1]
                                end
                            end
                        end
                        for a in 1:8
                            k = a + 1
                            isfinite(lon[k, i]) || continue
                            ref_holds["ring"][b, a] += 0.6 <= ang[k, i] <= 0.8
                            ref_holds["north"][b, a] += lat[k, i] > 45.3
                        end
                    end
                end
                # Event counts: identical up to the sampling step (a crossing near a bin edge).
                for name in keys(conds)
                    d = full["event_$name"] .- ref_event[name]
                    @test sum(abs, d) <= max(2, 0.01 * sum(ref_event[name]))
                    @test sum(ref_event[name]) > 10
                end
                # Table: same particles, same times within one sampling step (10800 s / 2000).
                ids = full["particle_trajectory"]
                for name in keys(conds)
                    tt = full["$(name)_time"]
                    both = isfinite.(tt) .& isfinite.(ref_time[name][ids])
                    @test count(isfinite, tt) - count(isfinite, ref_time[name]) in 0:2
                    @test maximum(abs.(tt[both] .- ref_time[name][ids][both])) <= 10800 / n + 1e-6
                end
                @test full["holds_ring"] == ref_holds["ring"] && full["holds_north"] == ref_holds["north"]
                # Place of the event inside the box (map_first: cells of the area only).
                mf = full["map_first_inbox_b1"]
                @test sum(mf) == sum(full["event_inbox"]) && all(mf[.!repeat(mask, 1, 1, 8)] .== 0)
                @test sum(full["map_first_inbox_b3"]) == sum(mf)
                # Arrival map: every cell of the box reached in it, at most once per particle and cell.
                ma = full["map_arrival_boxarr_b1"]
                @test sum(ma) > sum(full["event_boxarr"]) && all(sum(ma; dims = 4) .<= sum(full["released"]))
                # Cell destinations unchanged by the conditions.
                conn0 = deepcopy(conn); delete!(conn0, "destinations"); delete!(conn0, "areas")
                conn0["output"]["directory"] = "conn0"
                plain = read_all(only(run_connectivity(validate_parameters(conn0, "connectivity"); verbose = false)))
                @test all(plain[v] == full[v] for v in keys(plain))
                # Only conditions: same events; no cell variables.
                conn1 = deepcopy(conn); conn1["connectivity"]["destination"] = "none"; conn1["output"]["directory"] = "conn1"
                only1 = read_all(only(run_connectivity(validate_parameters(conn1, "connectivity"); verbose = false)))
                @test !haskey(only1, "first_arrival_b1") && haskey(only1, "lon_b1")
                @test all(isequal(only1[v], full[v]) for v in keys(only1))
                # Groups of release bins (small memory limit): identical file.
                cg = deepcopy(conn); cg["connectivity"]["max_memory_gb"] = 1e-3; cg["output"]["directory"] = "conng"
                pg = only(run_connectivity(validate_parameters(cg, "connectivity"); verbose = false))
                grouped = read_all(pg)
                @test all(isequal(grouped[v], full[v]) for v in keys(full)) && keys(grouped) == keys(full)
                @test NCDataset(ds -> ds.attrib["connectivity.max_memory_gb"], pg) == 1e-3
                # Part files, block sizes and threads: identical counts (table rows in file order).
                cp3 = deepcopy(conn); cp3["input"]["trajectory_files"] = "traj/traj_{label}_m{member}_p*of3.nc"
                cp3["output"]["directory"] = "connp"
                parts = read_all(only(run_connectivity(validate_parameters(cp3, "connectivity"); verbose = false)))
                o1, o3 = sortperm(full["particle_trajectory"]), sortperm(parts["particle_trajectory"])
                for v in keys(full)
                    if startswith(v, "particle_") || any(x -> startswith(v, x * "_"), keys(conds))
                        @test isequal(selectdim(parts[v], ndims(parts[v]), o3), selectdim(full[v], ndims(full[v]), o1))
                    else
                        @test isequal(parts[v], full[v])
                    end
                end
                vp = validate_parameters(conn, "connectivity")
                info = NCDataset(ds -> Enoch.trajectory_run_info(ds, "traj/traj_U_m1.nc"), "traj/traj_U_m1.nc")
                bins = Enoch.connectivity_bins(vp["connectivity"], info)
                cs = ConditionSet(vp, c, grid, info, ["depth", "angdist"])
                for (block, nchunks) in ((7, 1), (50, 5), (1000, 3))
                    counts = ConnectivityCounts(c, bins.nb, bins.nd; occupancy = true)
                    cc = ConditionCounts(cs, c, bins.nb, bins.nd, bins.nb)
                    Enoch.add_trajectory_file!(counts, "traj/traj_U_m1.nc", c, grid, bins, vp["connectivity"], info, 1;
                                               block, nchunks, conds = cs, ccounts = cc, map_cells = c)
                    for (k, d) in enumerate(cs.dests)
                        @test cc.event[k] == full["event_$(d.name)"]
                        d.map == "first" && @test cc.map_first[k][1] == full["map_first_$(d.name)_b1"]
                        d.map == "arrival" && @test cc.map_arrival[k][2] == full["map_arrival_$(d.name)_b3"]
                    end
                    @test counts.first_arrival[1] == full["first_arrival_b1"]
                end
                # Float32 trajectories: same particles, nearly the same events.
                c32 = deepcopy(conn); c32["input"]["trajectory_files"] = "traj32/traj_{label}_m{member}.nc"
                c32["output"]["directory"] = "conn32"
                f32 = read_all(only(run_connectivity(validate_parameters(c32, "connectivity"); verbose = false)))
                @test f32["released"] == full["released"]
                for name in keys(conds)
                    @test abs(sum(f32["event_$name"]) - sum(full["event_$name"])) <= 2
                end

                # Errors: memory, parameters.
                bad = deepcopy(conn); bad["connectivity"]["max_memory_gb"] = 1e-6; bad["output"]["directory"] = "bad"
                @test_throws ArgumentError run_connectivity(validate_parameters(bad, "connectivity"); verbose = false)
                @test !isfile("bad/conn_U_m1.nc") && !isfile("bad/conn_U_m1.nc.part")
                for (k, v) in (("destinations", Dict{String, Any}("x" => "depth >")),
                               ("destinations", Dict{String, Any}("x" => "in nowhere")),
                               ("areas", Dict{String, Any}("1a" => box)), ("areas", Dict{String, Any}("a" => 3)))
                    b = deepcopy(conn); b[k] = v
                    @test_throws ParameterError validate_parameters(b, "connectivity")
                end
                b = deepcopy(conn); b["connectivity"]["destination"] = "none"; delete!(b, "destinations")
                @test_throws ParameterError validate_parameters(b, "connectivity")
                for d in (Dict{String, Any}("x" => "temperature > 1"),                   # not in the files
                          Dict{String, Any}("x" => "time > 1"))                          # reserved
                    b = deepcopy(conn); b["destinations"] = d; b["output"]["directory"] = "bad2"
                    @test_throws ArgumentError run_connectivity(validate_parameters(b, "connectivity"); verbose = false)
                end
                b = deepcopy(conn); b["areas"]["box"] = [[10.0, 10.0], [11.0, 10.0], [11.0, 11.0]]; b["output"]["directory"] = "bad3"
                @test_throws ArgumentError run_connectivity(validate_parameters(b, "connectivity"); verbose = false)
            end
        end
    end
end
