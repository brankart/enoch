# Times of the pilot run from the input files.
#
#   julia start_time.jl <YYYY-MM-DD> <release_days> <track_days> <u file> [<u file> ...]
#
# Prints, on one line, in whole seconds since the time origin of the files:
#   T0        first record at or after <YYYY-MM-DD> 00:00 (centre of a 5-day
#             mean): start of the run and of the releases
#   T1        T0 + release_days: end of the release period
#   DURATION  (release_days + track_days) days: length of the run
#   TRACK     track_days days: tracking duration of each particle
# Stops with an error if the files do not cover [T0, T0 + DURATION], if the
# time axis is not in seconds since 1949-12-01 (as the seeding file assumes),
# or if the calendar is not Gregorian.
using NCDatasets, Dates

date = Date(ARGS[1])
release_days = parse(Int, ARGS[2])
track_days = parse(Int, ARGS[3])
files = sort(ARGS[4:end])                # names contain the dates: name order = date order
isempty(files) && error("no u file given")
release_days > 0 && track_days > 0 || error("release_days and track_days must be positive")

const ORIGIN = DateTime(1949, 12, 1)
when(t) = ORIGIN + Second(round(Int, t))
times = Float64[]
for f in files
    NCDataset(f) do ds
        v = ds["time_counter"]
        units = get(v.attrib, "units", "")
        units == "seconds since 1949-12-01 00:00:00" ||
            error("$f: time_counter units are '$units', expected 'seconds since 1949-12-01 00:00:00'")
        cal = lowercase(get(v.attrib, "calendar", "gregorian"))
        cal in ("gregorian", "standard", "proleptic_gregorian") ||
            error("$f: calendar '$cal' (the release dates assume a Gregorian calendar)")
        append!(times, Float64.(v.var[:]))
    end
end
issorted(times) || error("record times are not increasing over the files (in name order)")

target = Dates.value(DateTime(date) - ORIGIN) / 1000      # ms -> s
k = findfirst(>=(target), times)
k === nothing && error("no record at or after $date in the files (last record: $(when(times[end])))")
t0 = times[k]
isinteger(t0) || error("record time $t0 s is not a whole number of seconds")
duration = (release_days + track_days) * 86400
t0 + duration <= times[end] ||
    error("the files end at $(when(times[end])): the run needs records until $(when(t0 + duration))")
println(Int(t0), " ", Int(t0) + release_days * 86400, " ", duration, " ", track_days * 86400)
println(stderr, "start $(when(t0)), releases until $(when(t0 + release_days * 86400)), ",
        "end $(when(t0 + duration)) (files from $(when(times[1])) to $(when(times[end])))")
