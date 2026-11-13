# Spread between members of the Po ensemble pilot (SIMUMED3a).
#
#   julia --project=<env with NCDatasets> ensemble_spread.jl <outdir> <events.nc> <events.nc> ...
#
# Reads the events.nc written by analyse_pilot.jl for each member (same
# releases, different members) and compares, for several candidate
# indicators, the spread between members with the counting noise of the
# particles.
#
# Indicators, each a fraction p_m = k_m / N_m of the N_m particles released by member m:
# - reached z at least once within the tracking (daily outputs): all releases,
#   and by release season;
# - first passage below z during winter w (December to April; w = year of the
#   January), and the same restricted to first stays longer than 30 days;
# - first southward crossing of Otranto below 400 m during calendar year y,
#   and all first southward crossings during year y.
# Depths z: those of analyse_pilot.jl (100, 200, 400, 600 m).
#
# Statistics over the M members, for each indicator:
#   mean p̄; observed variance s² = Σ (p_m − p̄)² / (M − 1);
#   counting variance v = mean of p_m (1 − p_m) / N_m (binomial: given the
#   flow of a member, the particles are independent);
#   spread between members σ² = s² − v (an unbiased estimate; negative values
#   mean that no spread is seen above the counting noise);
#   F = s² / v, and its 95 % point F95 when there is no spread
#   (χ²_{M−1} / (M − 1), Wilson–Hilferty approximation): "spread seen" if F > F95;
#   95 % interval of σ² (χ² interval of s², minus v);
#   N_req = 9 p̄ (1 − p̄) / σ²: particles per released cohort for which the
#   counting noise is a third of the spread (a ninth of its variance).
#
# Outputs in <outdir>: summary_ensemble.md (also printed), indicators.csv
# (one line per indicator and member: k, N, p).
using NCDatasets, Dates, Printf, Statistics

const ORIGIN = DateTime(1949, 12, 1)
when(t) = ORIGIN + Millisecond(round(Int64, 1000 * t))
const SEASONS = (("DJF", (12, 1, 2)), ("MAM", (3, 4, 5)), ("JJA", (6, 7, 8)), ("SON", (9, 10, 11)))
const WINTER_MONTHS = (12, 1, 2, 3, 4)
const OTRANTO_DEEP_M = 400.0
const STAY_LONG_D = 30
const Z95 = 1.959964

# Quantile of χ²_k (Wilson–Hilferty), z: standard normal quantile.
chi2q(k, z) = k * (1 - 2 / (9k) + z * sqrt(2 / (9k)))^3
winter_of(d::DateTime) = month(d) == 12 ? year(d) + 1 : (month(d) in WINTER_MONTHS ? year(d) : 0)

struct Member
    file::String
    release::Vector{Float64}
    first_t::Matrix{Float64}      # (depth, particle): time of the first output below the depth (NaN: never)
    first_stay::Matrix{Int32}
    otranto_time::Vector{Float64}
    otranto_depth::Vector{Float64}
end

function read_member(path)
    NCDataset(path) do ds
        release = Float64.(ds["release_time"].var[:])                       # s since 1949-12-01 (raw)
        age = Float64.(coalesce.(ds["first_age"].var[:, :], NaN))          # days, (depth, particle)
        first_t = release' .+ 86400 .* age
        Member(path, release, first_t, Int32.(ds["first_stay"].var[:, :]),
               Float64.(coalesce.(ds["otranto_time"].var[:], NaN)),
               Float64.(coalesce.(ds["otranto_depth"].var[:], NaN)))
    end
end

function main(args)
    length(args) >= 3 || error("usage: julia ensemble_spread.jl <outdir> <events.nc> <events.nc> ...")
    outdir, paths = args[1], args[2:end]
    mkpath(outdir)
    mem = [read_member(p) for p in paths]
    M = length(mem)
    depths = NCDataset(ds -> Float64.(ds["depth"].var[:]), paths[1])
    t0s = [minimum(m.release) for m in mem]
    all(==(t0s[1]), t0s) || error("the members do not start their releases at the same time: $(when.(t0s))")
    Ns = [length(m.release) for m in mem]

    # indicators: name => counts per member (the denominator is N_m)
    names = String[]; counts = Vector{Vector{Int}}()
    add!(name, f) = (push!(names, name); push!(counts, [f(m) for m in mem]))
    # winters and years that may contain events (releases + 6 years)
    first_year, last_year = year(when(t0s[1])), year(when(maximum(maximum(m.release) for m in mem))) + 6
    for (k, z) in enumerate(depths)
        zs = @sprintf("%d m", z)
        add!("reached $zs, all releases", m -> count(!isnan, m.first_t[k, :]))
        for (s, ms) in SEASONS
            add!("reached $zs, released in $s", m -> count(i -> month(when(m.release[i])) in ms && !isnan(m.first_t[k, i]),
                                                       eachindex(m.release)))
        end
    end
    for (k, z) in enumerate(depths), w in first_year:last_year
        zs = @sprintf("%d m", z)
        c = [count(t -> !isnan(t) && winter_of(when(t)) == w, m.first_t[k, :]) for m in mem]
        sum(c) == 0 && continue
        push!(names, "first below $zs, winter $(w - 1)-$(w)"); push!(counts, c)
        push!(names, "first below $zs with first stay > $STAY_LONG_D d, winter $(w - 1)-$(w)")
        push!(counts, [count(i -> !isnan(m.first_t[k, i]) && winter_of(when(m.first_t[k, i])) == w &&
                                  m.first_stay[k, i] > STAY_LONG_D, eachindex(m.release)) for m in mem])
    end
    for y in first_year:last_year
        c = [count(t -> !isnan(t) && year(when(t)) == y, m.otranto_time) for m in mem]
        sum(c) == 0 && continue
        push!(names, "Otranto southward, year $y"); push!(counts, c)
        push!(names, "Otranto southward below $(Int(OTRANTO_DEEP_M)) m, year $y")
        push!(counts, [count(i -> !isnan(m.otranto_time[i]) && year(when(m.otranto_time[i])) == y &&
                                  m.otranto_depth[i] >= OTRANTO_DEEP_M, eachindex(m.release)) for m in mem])
    end

    io = IOBuffer()
    println(io, "# Po ensemble pilot: spread between members\n")
    println(io, "$M members, releases from $(Date(when(t0s[1]))), particles per member: ",
            join(unique(Ns), ", "), ". Files: ", join(basename.(dirname.(paths)), ", "), ".\n")
    println(io, "Fractions are of the particles released by each member, in %. ",
            "σ_count: counting noise of one member (binomial); σ_spread: spread between members after removing it ",
            "(\"—\" when the observed spread does not exceed the counting noise); F = s²/v and F95 its 95 % point ",
            "without spread; N_req: particles per one-year cohort for σ_count = σ_spread / 3.\n")
    F95 = chi2q(M - 1, Z95) / (M - 1)
    println(io, @sprintf("With %d members, F95 = %.2f. The relative uncertainty of a spread estimate is about √(2/(M−1)) = %.0f %% on the variance.\n",
                         M, F95, 100 * sqrt(2 / (M - 1))))
    println(io, "| indicator | mean | min – max | σ_count | σ_spread (95 % interval) | F | N_req (per month) |")
    println(io, "|---|---|---|---|---|---|---|")
    csv = IOBuffer()
    println(csv, "indicator,member_file,k,N,p")
    pp(x) = @sprintf("%.3g", 100x)
    for (name, c) in zip(names, counts)
        p = c ./ Ns
        for j in 1:M
            println(csv, "\"", name, "\",", paths[j], ",", c[j], ",", Ns[j], ",", p[j])
        end
        pbar = mean(p)
        s2 = var(p)
        v = mean(p .* (1 .- p) ./ Ns)
        F = v > 0 ? s2 / v : NaN
        σ2 = s2 - v
        lo = s2 * (M - 1) / chi2q(M - 1, Z95) - v
        hi = s2 * (M - 1) / chi2q(M - 1, -Z95) - v
        seen = F > F95
        sp = σ2 > 0 ? @sprintf("%s (%s – %s)", pp(sqrt(σ2)), lo > 0 ? pp(sqrt(lo)) : "0", pp(sqrt(max(hi, 0)))) : "—"
        req = seen && σ2 > 0 ? (n = 9 * pbar * (1 - pbar) / σ2; @sprintf("%.0f (%.0f)", n, n / 12)) : "—"
        println(io, "| $name | $(pp(pbar)) | $(pp(minimum(p))) – $(pp(maximum(p))) | $(pp(sqrt(v))) | $sp | ",
                @sprintf("%.2f%s", F, seen ? " *" : ""), " | $req |")
    end
    println(io, "\n\\* spread seen above the counting noise (F > F95). With many indicators, a few exceed F95 by chance (5 % each).")
    println(io, "\nN_req refers to a one-year cohort of releases. In the full study, the winter and year indicators ",
            "draw on the releases of the previous years too (continuous releases), so the same precision needs a ",
            "lower release rate than N_req / 12, by roughly the number of cohorts that contribute.")
    summary = String(take!(io))
    write(joinpath(outdir, "summary_ensemble.md"), summary)
    write(joinpath(outdir, "indicators.csv"), take!(csv))
    print(summary)
    println("wrote $(joinpath(outdir, "summary_ensemble.md")), indicators.csv")
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
