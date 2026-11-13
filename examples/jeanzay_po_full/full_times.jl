# Times of the full Po run of one member, from its input files, and checks
# of those files.
#
#   julia full_times.jl <data dir> <member (e.g. 001)> <release start: YYYY-MM-DD or "first">
#                       <tail_days> <track_days> <particles per 30 days>
#
# Prints, on one line (whole seconds since the time origin of the files, and
# the number of particles):
#   T0        first U record at or after the release start: start of the run
#             and of the releases
#   T1        end of the release period: T_end - tail_days
#   DURATION  T_end - T0, with T_end the last record of the files (the same
#             for U, V, W and T): the run goes to the end of the files
#   TRACK     track_days days
#   NPART     particles released over [T0, T1): rate × (T1 - T0) / 30 days
# Stops with an error, before anything is run, if for any of the grids U, V,
# W, T: no file; time axis not in seconds since 1949-12-01 or not on a
# Gregorian calendar; record times not increasing over the files (in name
# order); a gap or an irregular spacing between records over the run (a
# missing file); a last record or record times different from those of U
# over the run; or if the release period is empty.
using NCDatasets, Dates

const ORIGIN = DateTime(1949, 12, 1)
const UNITS = "seconds since 1949-12-01 00:00:00"
when(t) = ORIGIN + Second(round(Int, t))

function record_times(dir, member, grid)
    pat = Regex("^$(member)ENS04_5d_.*_grid$(grid)_\\.nc\$")
    files = sort(filter(f -> occursin(pat, f), readdir(dir)))     # names hold the dates: name order = date order
    isempty(files) && error("no $(member)ENS04_5d_*_grid$(grid)_.nc file in $dir")
    times = Float64[]
    for f in files
        NCDataset(joinpath(dir, f)) do ds
            v = ds["time_counter"]
            units = get(v.attrib, "units", "")
            units == UNITS || error("$f: time_counter units are '$units', expected '$UNITS'")
            cal = lowercase(get(v.attrib, "calendar", "gregorian"))
            cal in ("gregorian", "standard", "proleptic_gregorian") ||
                error("$f: calendar '$cal' (the release dates assume a Gregorian calendar)")
            append!(times, Float64.(v.var[:]))
        end
    end
    issorted(times) && allunique(times) ||
        error("grid $grid of member $member: record times not increasing over the files (in name order)")
    return times, length(files)
end

function main(args)
    length(args) == 6 || error("usage: julia full_times.jl <data dir> <member> <start|first> <tail_days> <track_days> <rate>")
    dir, member, start = args[1], args[2], args[3]
    tail_days, track_days = parse(Int, args[4]), parse(Int, args[5])
    rate = parse(Float64, args[6])
    tail_days >= 0 && track_days > 0 && rate > 0 || error("tail_days ≥ 0, track_days > 0 and rate > 0 required")

    grids = ("U", "V", "W", "T")
    rec = Dict(g => record_times(dir, member, g) for g in grids)
    u = rec["U"][1]
    t_start = start == "first" ? u[1] : Dates.value(DateTime(start) - ORIGIN) / 1000
    k0 = findfirst(>=(t_start), u)
    k0 === nothing && error("no U record at or after $start (last record: $(when(u[end])))")
    t0 = u[k0]
    ends = Dict(g => rec[g][1][end] for g in grids)
    allequal(values(ends)) ||
        error("member $member: the grids end at different records (" *
              join(("$g $(when(ends[g]))" for g in grids), ", ") * "); missing file?")
    t_end = ends["U"]                                        # last record: end of the run
    run = filter(t -> t0 <= t <= t_end, u)
    # Regular spacing of the U records over the run (a gap = a missing file).
    steps = diff(run)
    isempty(steps) && error("fewer than two U records between $(when(t0)) and $(when(t_end))")
    dt = minimum(steps)
    for (j, s) in enumerate(steps)
        s == dt || error("member $member: U records not regular over the run: $(when(run[j])) -> $(when(run[j + 1])) " *
                         "($(s / 86400) days instead of $(dt / 86400)); missing file?")
    end
    # Same records for V, W, T over the run.
    for g in ("V", "W", "T")
        r = filter(t -> t0 <= t <= t_end, rec[g][1])
        if r != run
            i = findfirst(i -> i > length(r) || r[i] != run[i], eachindex(run))
            at = i === nothing ? "after $(when(run[end]))" : "at $(when(run[i]))"
            error("member $member: grid $g records differ from grid U between $(when(t0)) and $(when(t_end)) " *
                  "($(length(r)) against $(length(run)) records; first difference $at); missing file?")
        end
    end
    t1 = t_end - tail_days * 86400
    t1 > t0 || error("empty release period: the files end at $(when(t_end)), tail $tail_days days")
    for (name, v) in (("T0", t0), ("T_end", t_end))
        isinteger(v) || error("$name = $v s is not a whole number of seconds")
    end
    npart = round(Int, rate * (t1 - t0) / (30 * 86400))
    println(Int(t0), " ", Int(t1), " ", Int(t_end - t0), " ", track_days * 86400, " ", npart)
    println(stderr, "member $member: run $(when(t0)) to $(when(t_end)) ($(round(Int, (t_end - t0) / 86400)) days, ",
            "$(length(run)) records every $(dt / 86400) days, grids U V W T: ",
            join(("$g $(rec[g][2]) files" for g in grids), ", "), "); releases until $(when(t1)): ",
            "$npart particles ($(rate) per 30 days), tracking $track_days days ",
            "(fully tracked: releases until $(when(t_end - track_days * 86400)))")
end

main(ARGS)
