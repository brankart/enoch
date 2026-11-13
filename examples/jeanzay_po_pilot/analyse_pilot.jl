# Analysis of the Po pilot (SIMUMED2).
#
#   julia --project=<env with Enoch, NCDatasets> analyse_pilot.jl <traj.nc> <mesh_mask.nc> <outdir>
#
# Candidate measures of the transfer to deep water (no definition of "deep
# water" is fixed here), losses, and water crossing the Strait of Otranto,
# from the daily trajectory output (lon, lat, depth, votemper, vosaline,
# voavt). One pass over the trajectory file, by blocks of particles.
#
# Outputs in <outdir>:
#   summary.md               tables (also printed)
#   events.nc                per particle: release, status, loss; first passage
#                            below each depth (age, position, Kv, length of the
#                            first stay); first southward crossing of Otranto
#   first_passage_map.nc     number of first passages below each depth per
#                            model T cell, split by the Kv sampled at the passage
#   daily_depth_fractions.csv  particles released, with a position, and below
#                            each depth, per day of the run
#
# Conventions and limits:
# - Depths and tracers are those of the daily outputs: an excursion below a
#   depth between two outputs is not seen.
# - "First passage below d": first output with depth >= d. Kv at the passage:
#   largest of the values sampled at that output and at the previous one.
# - Otranto section: straight segment (lon, lat) from A = (18.45°E, 40.078°N,
#   Salento, just inland of Capo d'Otranto) to B = (19.30°E, 40.43°N,
#   Karaburun). A southward crossing is detected between consecutive outputs
#   (or between the last output and the loss position of a particle lost at
#   the open boundary). T, S and depth at the crossing: linear interpolation
#   between the two outputs, or the last output before the crossing when the
#   second point is the loss position.
using NCDatasets, Dates, Printf, Statistics
using Enoch

const DEPTHS = (100.0, 200.0, 400.0, 600.0)                 # m
const KV_LEVELS = (1e-4, 1e-3, 1e-2, 1e-1, 1.0)             # m² s⁻¹
const KV_MAP = 1e-2                                         # split of the maps: Kv ≥ KV_MAP / < KV_MAP
const AGES_D = (30, 91, 182, 365, 730, 1095, 1461, 1826)    # ages of the cumulative tables
const OTRANTO_A = (18.45, 40.078)
const OTRANTO_B = (19.30, 40.43)
const DEPTH_CLASSES = ((0.0, 50.0), (50.0, 150.0), (150.0, 400.0), (400.0, Inf))
const BLOCK = 10_000                                        # particles per block
const TRACERS = ("votemper", "vosaline", "voavt")           # T, S, Kv (NaN if absent from the file)
# flag_values of the status (docs/src/file_formats.md)
const STATUS_NAMES = ("not_released", "active", "lost_coast", "lost_bottom", "lost_open_boundary", "completed")

# Side of the Otranto section: > 0 on the Adriatic (north) side.
side(lon, lat) = (OTRANTO_B[1] - OTRANTO_A[1]) * (lat - OTRANTO_A[2]) -
                 (OTRANTO_B[2] - OTRANTO_A[2]) * (lon - OTRANTO_A[1])
# Southward crossing of the section by the move P -> Q: fraction along PQ, or nothing.
function crossing(plon, plat, qlon, qlat)
    sp, sq = side(plon, plat), side(qlon, qlat)
    (sp > 0 && sq <= 0) || return nothing
    f = sp / (sp - sq)
    lon, lat = plon + f * (qlon - plon), plat + f * (qlat - plat)
    # within the segment AB (projection parameter in [0, 1])
    ux, uy = OTRANTO_B[1] - OTRANTO_A[1], OTRANTO_B[2] - OTRANTO_A[2]
    s = ((lon - OTRANTO_A[1]) * ux + (lat - OTRANTO_A[2]) * uy) / (ux^2 + uy^2)
    return 0 <= s <= 1 ? f : nothing
end
north_crossing(plon, plat, qlon, qlat) = crossing(qlon, qlat, plon, plat)   # Q -> P southward

nanmax(a, b) = isnan(a) ? b : isnan(b) ? a : max(a, b)
interp(a, b, f) = isnan(b) ? a : isnan(a) ? b : a + f * (b - a)
pct(x) = @sprintf("%.3g %%", 100x)
fmt(x) = isnan(x) ? "–" : @sprintf("%.3g", x)
med(x) = (y = filter(!isnan, x); isempty(y) ? NaN : median(y))
quants(x) = (y = filter(!isnan, x); isempty(y) ? "–" : join(fmt.(quantile(y, (0.05, 0.25, 0.5, 0.75, 0.95))), " / "))
relerr(p, N) = p > 0 ? pct(sqrt((1 - p) / (p * N))) * @sprintf(" (%.0f events)", p * N) : "–"
age_days(k) = k - 1                                       # daily outputs, observation 1 = release

# Nearest model T cell of a position (nothing outside the grid).
function cell(grid, lon, lat)
    x, y = Enoch.grid_state(grid, lon, lat)
    (isfinite(x) && isfinite(y)) || return nothing
    i, j = floor(Int, x + 0.5), floor(Int, y + 0.5)
    return (1 <= i <= grid.nx && 1 <= j <= grid.ny) ? (i, j) : nothing
end

# Events and counts of the particles i1 .. i1 + size(dep, 2) - 1 (arrays (obs, particle)
# of one block). A separate function: the arrays read from the file get concrete types.
function scan_block!(a, grid, i1, lon, lat, dep, T, S, K, p, Δ, T0)
    nobs = size(dep, 1)
    for b in axes(dep, 2)
        i = i1 + b - 1
        lastk = 0
        for k in 1:nobs
            z = dep[k, b]
            isnan(z) && continue
            day = floor(Int, (p.release[i] + (k - 1) * Δ - T0) / 86400) + 1
            a.n_pos[day] += 1
            for (m, d) in enumerate(DEPTHS)
                z >= d || continue
                a.n_below[m, day] += 1
                if a.first_k[m, i] == 0
                    a.first_k[m, i] = k
                    a.first_lon[m, i], a.first_lat[m, i] = lon[k, b], lat[k, b]
                    a.first_kv[m, i] = k > 1 ? nanmax(K[k, b], K[k - 1, b]) : K[k, b]
                    stay = 0
                    while k + stay <= nobs && !isnan(dep[k + stay, b]) && dep[k + stay, b] >= d
                        stay += 1
                    end
                    a.first_stay[m, i] = stay
                    c = cell(grid, lon[k, b], lat[k, b])
                    if c !== nothing
                        mp = a.first_kv[m, i] >= KV_MAP ? a.map_hi : a.map_lo
                        mp[c[1], c[2], m] += 1
                    end
                end
            end
            # Otranto: southward crossing between the previous output and this one
            if lastk > 0
                if isnan(a.cross_time[i])
                    f = crossing(lon[lastk, b], lat[lastk, b], lon[k, b], lat[k, b])
                    if f !== nothing
                        a.cross_time[i] = p.release[i] + (lastk - 1 + f * (k - lastk)) * Δ
                        a.cross_lon[i] = lon[lastk, b] + f * (lon[k, b] - lon[lastk, b])
                        a.cross_depth[i] = interp(dep[lastk, b], dep[k, b], f)
                        a.cross_T[i] = interp(T[lastk, b], T[k, b], f)
                        a.cross_S[i] = interp(S[lastk, b], S[k, b], f)
                    end
                elseif north_crossing(lon[lastk, b], lat[lastk, b], lon[k, b], lat[k, b]) !== nothing
                    a.recross_north[i] = true
                end
            end
            lastk = k
        end
        # Lost at the open boundary after the last output: crossing towards the loss position
        if lastk > 0 && isnan(a.cross_time[i]) && STATUS_NAMES[p.status[i] + 1] == "lost_open_boundary"
            f = crossing(lon[lastk, b], lat[lastk, b], p.lon_lost[i], p.lat_lost[i])
            if f !== nothing
                t_last = p.release[i] + (lastk - 1) * Δ
                a.cross_time[i] = t_last + f * (p.time_lost[i] - t_last)
                a.cross_lon[i] = lon[lastk, b] + f * (p.lon_lost[i] - lon[lastk, b])
                a.cross_depth[i], a.cross_T[i], a.cross_S[i] = dep[lastk, b], T[lastk, b], S[lastk, b]
            end
        end
    end
    return a
end

function main(traj_path, mesh_path, outdir)

mkpath(outdir)
grid = Enoch.read_grid(mesh_path; grid_type = "curvilinear")
ds = NCDataset(traj_path)
nobs = ds.dim["obs"]
n = ds.dim["trajectory"]
Δ = Float64(ds.attrib["obs_interval_s"])
units = ds["time"].attrib["units"]
origin = DateTime(replace(split(units, "since ")[2], " " => "T")[1:19])
when(t) = origin + Millisecond(round(Int64, 1000t))
release = Float64.(ds["release_time"].var[:])
status = Int.(ds["status"].var[:])
time_lost = Float64.(ds["time_lost"].var[:])
lon_lost, lat_lost = Float64.(ds["lon_lost"].var[:]), Float64.(ds["lat_lost"].var[:])
T0 = minimum(release)
track_s = (nobs - 1) * Δ
ndays = floor(Int, (maximum(release) + track_s - T0) / 86400) + 1
missing_tracers = filter(v -> !haskey(ds, v), TRACERS)
isempty(missing_tracers) || println("not in the file (NaN): ", join(missing_tracers, ", "))
println("$n particles, $nobs daily outputs per particle, releases $(when(T0)) - $(when(maximum(release)))")

# Per-particle events
nd = length(DEPTHS)
first_k = zeros(Int32, nd, n)                 # output index of the first passage (0: never)
first_lon = fill(NaN32, nd, n); first_lat = fill(NaN32, nd, n)
first_kv = fill(NaN32, nd, n)                 # max Kv at the passage output and the previous one
first_stay = zeros(Int32, nd, n)              # outputs in the first stay below d
cross_time = fill(NaN, n); cross_depth = fill(NaN32, n)
cross_T = fill(NaN32, n); cross_S = fill(NaN32, n); cross_lon = fill(NaN32, n)
recross_north = falses(n)                     # back into the Adriatic after the first southward crossing
# Daily series and maps
n_pos = zeros(Int, ndays); n_below = zeros(Int, nd, ndays)
map_hi = zeros(Int32, grid.nx, grid.ny, nd); map_lo = zeros(Int32, grid.nx, grid.ny, nd)

acc = (; first_k, first_lon, first_lat, first_kv, first_stay, cross_time, cross_lon, cross_depth,
         cross_T, cross_S, recross_north, n_pos, n_below, map_hi, map_lo)
part = (; release, status, time_lost, lon_lost, lat_lost)
elapsed = @elapsed for i1 in 1:BLOCK:n
    i2 = min(i1 + BLOCK - 1, n)
    lon = ds["lon"].var[:, i1:i2]; lat = ds["lat"].var[:, i1:i2]; dep = ds["depth"].var[:, i1:i2]
    T, S, K = (haskey(ds, v) ? ds[v].var[:, i1:i2] : fill(NaN32, size(dep)) for v in TRACERS)
    scan_block!(acc, grid, i1, lon, lat, dep, T, S, K, part, Δ, T0)
    i1 == 1 && println("first block of $(i2 - i1 + 1) particles read")
end
close(ds)
println(@sprintf("trajectories read in %.0f s", elapsed))

# ---------------------------------------------------------------------------
# Tables

io = IOBuffer()
months = month.(when.(release))
println(io, "# Po pilot: analysis\n")
println(io, "File `$(basename(traj_path))`: $n particles released $(Date(when(T0))) – ",
        "$(Date(when(maximum(release)))), tracked $(round(Int, track_s / 86400)) days each, ",
        "daily outputs. Depths and tracers are sampled at the outputs only.\n")

println(io, "## Final status\n")
println(io, "| status | particles | fraction |\n|---|---|---|")
for (s, name) in enumerate(STATUS_NAMES)
    c = count(==(s - 1), status)
    c > 0 && println(io, "| $name | $c | $(pct(c / n)) |")
end

println(io, "\n## Fraction still active (not lost) by age\n")
lifetime = [isnan(time_lost[i]) ? Inf : time_lost[i] - release[i] for i in 1:n]
println(io, "| age | still active | lost at coast | lost at bottom | lost at open boundary |\n|---|---|---|---|---|")
for a in AGES_D
    lost = [count(i -> status[i] == s && lifetime[i] <= a * 86400, 1:n) / n for s in 2:4]   # coast, bottom, open boundary
    println(io, "| $a d | $(pct(count(>(a * 86400), lifetime) / n)) | $(pct(lost[1])) | $(pct(lost[2])) | $(pct(lost[3])) |")
end
τ = mean(min.(lifetime, track_s))                       # mean time in flight per particle
println(io, "\nMean time in flight per particle (until loss or end of tracking): ",
        @sprintf("%.0f days (%.2f years)", τ / 86400, τ / (365.25 * 86400)), ".")

println(io, "\n## Particles that reached a depth at least once (cumulative, by age)\n")
println(io, "Fraction of all released particles whose first output below the depth came at or before the age.\n")
println(io, "| age | ", join(["≥ $(Int(d)) m" for d in DEPTHS], " | "), " |\n|---|", repeat("---|", nd))
for a in AGES_D
    println(io, "| $a d | ", join([pct(count(k -> 0 < k && age_days(k) <= a, first_k[m, :]) / n) for m in 1:nd], " | "), " |")
end
p_full = [count(>(0), first_k[m, :]) / n for m in 1:nd]

println(io, "\n### By release month (whole tracking)\n")
println(io, "| release month | particles | ", join(["≥ $(Int(d)) m" for d in DEPTHS], " | "), " |\n|---|---|", repeat("---|", nd))
for mo in 1:12
    sel = findall(==(mo), months)
    isempty(sel) && continue
    println(io, "| $(monthname(mo)) | $(length(sel)) | ",
            join([pct(count(>(0), first_k[m, sel]) / length(sel)) for m in 1:nd], " | "), " |")
end

println(io, "\n## First passage below each depth: where, Kv, length of the first stay\n")
bands = ((44.5, 90.0, "north of 44.5°N (northern shelf)"), (43.5, 44.5, "43.5–44.5°N"),
         (42.5, 43.5, "42.5–43.5°N (Middle Adriatic pits)"), (40.5, 42.5, "40.5–42.5°N (South Adriatic Pit)"),
         (-90.0, 40.5, "south of 40.5°N (Otranto, Ionian)"))
for (m, d) in enumerate(DEPTHS)
    sel = findall(>(0), first_k[m, :])
    println(io, "### Below $(Int(d)) m: $(length(sel)) particles ($(pct(length(sel) / n)))\n")
    isempty(sel) && continue
    println(io, "| latitude band | first passages |\n|---|---|")
    for (lo, hi, name) in bands
        c = count(i -> lo <= first_lat[m, i] < hi, sel)
        c > 0 && println(io, "| $name | $c ($(pct(c / length(sel)))) |")
    end
    kv = first_kv[m, sel]
    println(io, "\nKv at the passage (largest of the outputs at and before it): median $(fmt(med(kv))) m²/s; ",
            join(["$(pct(count(≥(l), kv) / length(sel))) ≥ $(l)" for l in KV_LEVELS], ", "), ".\n")
    st = first_stay[m, sel]
    println(io, "Length of the first stay below $(Int(d)) m (outputs): 1 day $(pct(count(==(1), st) / length(sel))), ",
            "2–5 days $(pct(count(x -> 2 <= x <= 5, st) / length(sel))), ",
            "6–30 days $(pct(count(x -> 6 <= x <= 30, st) / length(sel))), ",
            "> 30 days $(pct(count(>(30), st) / length(sel))).\n")
end

println(io, "## Southward crossing of the Strait of Otranto\n")
crossed = findall(!isnan, cross_time)
println(io, "$(length(crossed)) particles crossed ($(pct(length(crossed) / n)) of the released); ",
        "$(count(recross_north)) of them came back into the Adriatic later.")
if !isempty(crossed)
    ages = (cross_time[crossed] .- release[crossed]) ./ 86400
    println(io, "Age at the crossing: median $(fmt(median(ages))) days, 5–95 %: $(fmt(quantile(ages, 0.05)))–$(fmt(quantile(ages, 0.95))) days.")
    deep_before = count(i -> first_k[2, i] > 0 && release[i] + age_days(first_k[2, i]) * Δ <= cross_time[i], crossed)
    println(io, "Crossers that had been below 200 m before the crossing: $deep_before ($(pct(deep_before / length(crossed)))).\n")
    println(io, "Quantiles 5 / 25 / 50 / 75 / 95 %:\n")
    println(io, "| crossing depth | particles | T (°C) | S |\n|---|---|---|---|")
    println(io, "| all | $(length(crossed)) | $(quants(cross_T[crossed])) | $(quants(cross_S[crossed])) |")
    for (lo, hi) in DEPTH_CLASSES
        sel = filter(i -> lo <= cross_depth[i] < hi, crossed)
        isempty(sel) || println(io, "| $(Int(lo))–$(isinf(hi) ? "" : Int(hi)) m | $(length(sel)) | $(quants(cross_T[sel])) | $(quants(cross_S[sel])) |")
    end
    println(io, "\n| season of crossing | particles | T (°C) | S | depth (m) |\n|---|---|---|---|---|")
    for (name, ms) in (("DJF", (12, 1, 2)), ("MAM", (3, 4, 5)), ("JJA", (6, 7, 8)), ("SON", (9, 10, 11)))
        sel = filter(i -> month(when(cross_time[i])) in ms, crossed)
        isempty(sel) || println(io, "| $name | $(length(sel)) | $(quants(cross_T[sel])) | $(quants(cross_S[sel])) | $(quants(cross_depth[sel])) |")
    end
end

println(io, "\n## Expected precision for the full study (counting error only)\n")
month_s = 365.25 * 86400 / 12
R_plan = 1e6 / (track_s / month_s)                   # per month: 10⁶ in range (lost or not)
R_loss = 1e6 / (τ / month_s)                         # per month: 10⁶ active, with the pilot's losses
println(io, @sprintf("Release rates per member: %.0f per month keep about 10⁶ particles in range ", R_plan),
        "(released and not yet at the end of their tracking, lost or not); ",
        @sprintf("%.0f per month keep about 10⁶ active, with the losses of this pilot (mean time in flight %.2f years). ",
                 R_loss, τ / (365.25 * 86400)),
        "The cost follows mainly the particles in range: lost particles stay in the stepping range until the end of ",
        "their tracking and still cost a large part of an active one (Po pilot, Jean Zay job 147056: with 10⁶ particles ",
        "in range, the GPU stepping fell only from 2.12 to 1.51 s per model day while the active fraction fell from ",
        "62 % to 13 %). The output also writes every particle in range (NaN once lost).\n")
println(io, "Relative error √((1 − p)/(p N)) of the probability p of reaching each depth within the tracking (p from this pilot):\n")
println(io, "| depth | p | rate / month | member × season | member × year | 30 members × season |\n|---|---|---|---|---|---|")
for (m, d) in enumerate(DEPTHS), R in (R_plan, R_loss)
    p = p_full[m]
    println(io, "| $(Int(d)) m | $(pct(p)) | $(round(Int, R)) | $(relerr(p, 3R)) | $(relerr(p, 12R)) | $(relerr(p, 90R)) |")
end

summary = String(take!(io))
write(joinpath(outdir, "summary.md"), summary)
print(summary)

# ---------------------------------------------------------------------------
# Files

open(joinpath(outdir, "daily_depth_fractions.csv"), "w") do f
    println(f, "day,date,released,with_position,", join(["below_$(Int(d))m" for d in DEPTHS], ","))
    for day in 1:ndays
        t = T0 + (day - 1) * 86400
        println(f, day, ",", Date(when(t)), ",", count(<(t + 86400), release), ",", n_pos[day], ",",
                join(n_below[:, day], ","))
    end
end

NCDataset(joinpath(outdir, "events.nc"), "c") do out
    out.attrib["source"] = "examples/jeanzay_po_pilot/analyse_pilot.jl, from $(basename(traj_path))"
    out.attrib["depths_m"] = collect(DEPTHS)
    out.attrib["otranto_section"] = "($(OTRANTO_A[1]) E, $(OTRANTO_A[2]) N) - ($(OTRANTO_B[1]) E, $(OTRANTO_B[2]) N)"
    defDim(out, "trajectory", n); defDim(out, "depth", nd)
    defVar(out, "depth", collect(DEPTHS), ("depth",); attrib = ["units" => "m"])
    defVar(out, "release_time", release, ("trajectory",); attrib = ["units" => units])
    defVar(out, "status", Int8.(status), ("trajectory",); attrib = ["flag_meanings" => join(STATUS_NAMES, " ")])
    defVar(out, "time_lost", time_lost, ("trajectory",); attrib = ["units" => units, "_FillValue" => NaN])
    defVar(out, "first_age", Float32.(ifelse.(first_k .> 0, first_k .- 1, NaN)), ("depth", "trajectory");
           attrib = ["units" => "days", "long_name" => "age at the first output below the depth"])
    defVar(out, "first_lon", first_lon, ("depth", "trajectory"); attrib = ["units" => "degrees_east"])
    defVar(out, "first_lat", first_lat, ("depth", "trajectory"); attrib = ["units" => "degrees_north"])
    defVar(out, "first_kv", first_kv, ("depth", "trajectory");
           attrib = ["units" => "m2 s-1", "long_name" => "largest Kv at the first output below the depth and the previous one"])
    defVar(out, "first_stay", first_stay, ("depth", "trajectory");
           attrib = ["units" => "days", "long_name" => "consecutive daily outputs below the depth from the first passage"])
    defVar(out, "otranto_time", cross_time, ("trajectory",); attrib = ["units" => units, "_FillValue" => NaN])
    defVar(out, "otranto_lon", cross_lon, ("trajectory",); attrib = ["units" => "degrees_east"])
    defVar(out, "otranto_depth", cross_depth, ("trajectory",); attrib = ["units" => "m"])
    defVar(out, "otranto_T", cross_T, ("trajectory",); attrib = ["units" => "degC"])
    defVar(out, "otranto_S", cross_S, ("trajectory",); attrib = ["units" => "1e-3"])
    defVar(out, "otranto_back", Int8.(recross_north), ("trajectory",);
           attrib = ["long_name" => "1 if the particle crossed back northward after its first southward crossing"])
end

NCDataset(joinpath(outdir, "first_passage_map.nc"), "c") do out
    out.attrib["source"] = "examples/jeanzay_po_pilot/analyse_pilot.jl, from $(basename(traj_path))"
    out.attrib["kv_split_m2_s"] = KV_MAP
    defDim(out, "x", grid.nx); defDim(out, "y", grid.ny); defDim(out, "depth", nd)
    defVar(out, "depth", collect(DEPTHS), ("depth",); attrib = ["units" => "m"])
    defVar(out, "nav_lon", grid.lon.t, ("x", "y"); attrib = ["units" => "degrees_east"])
    defVar(out, "nav_lat", grid.lat.t, ("x", "y"); attrib = ["units" => "degrees_north"])
    defVar(out, "tmask", Int8.(grid.tmask[:, :, 1]), ("x", "y"))
    defVar(out, "count_high_kv", map_hi, ("x", "y", "depth");
           attrib = ["long_name" => "first passages below the depth with Kv >= kv_split_m2_s"])
    defVar(out, "count_low_kv", map_lo, ("x", "y", "depth");
           attrib = ["long_name" => "first passages below the depth with Kv < kv_split_m2_s"])
end
println("wrote $(joinpath(outdir, "summary.md")), events.nc, first_passage_map.nc, daily_depth_fractions.csv")
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 3 || error("usage: julia analyse_pilot.jl <traj.nc> <mesh_mask.nc> <outdir>")
    main(ARGS[1], ARGS[2], ARGS[3])
end
