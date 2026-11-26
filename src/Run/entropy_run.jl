# `enoch entropy`: information-theory diagnostics of the connectivity files
# of an ensemble (definitions: src/Diagnostics/entropy.jl; documentation:
# docs/src/entropy.md).
#
# Input: the connectivity files of all members of a label (one per member,
# written by `enoch connectivity` with `occupancy = true`) and one count
# variable occupancy_b<n>(x, y, release, delay): the particles of release
# bin b in destination (x, y) at age delay_end[a]. At each delay, the
# distribution of a set of particles is the vector of these counts over the
# ocean destinations, plus the state "lost" (released particles not in the
# map), or without it (`lost = "exclude"`).
#
# Distributions at each delay, for release windows W (consecutive release
# bins, of width window_s, every window_step_s):
#   member      p_{m,W}: the particles of member m released in W
#   synoptic    p_W:     all members pooled
#   climatology p̄:       all members and all windows of the climatology
#                        period pooled (a release bin in several windows is
#                        counted in each)
# Since the pooled distributions are mixtures with weights equal to the
# particle numbers, with N-weighted means ⟨·⟩ over the windows of the
# climatology (and the members):
#   I_forced  = H(p̄) − ⟨H(p_W)⟩       = ⟨D(p_W ‖ p̄)⟩      (plug-in)
#   I_chaotic = ⟨H(p_W)⟩ − ⟨H(p_{m,W})⟩ = ⟨D(p_{m,W} ‖ p_W)⟩ (plug-in)
# A window is used at a delay only if all its particles were followed for
# that delay (end of the run).
#
# Work: one delay at a time; the counts of all members at that delay are
# read (one slice per member file), the windows are processed on threads.

const ENTROPY_SCHEMA = ParameterSchema(
    "entropy",
    "Entropy and relative entropy of the occupancy distributions of an ensemble (from connectivity files).",
    [
        "input" => [
            ParameterSpec("connectivity_files", String, REQUIRED;
                          description = "connectivity file pattern, {label} and {member} replaced " *
                                        "(e.g. \"connectivity/conn_{label}_m{member}.nc\")"),
            ParameterSpec("variable", String, "occupancy_b1";
                          description = "count variable occupancy_b<n>(x, y, release, delay) of the files " *
                                        "(block size n of the destinations)"),
        ],
        "ensemble" => [
            ParameterSpec("members", Vector{Int}, [1]; bounds = (0, 10^9), description = "ensemble member numbers"),
            ParameterSpec("member_digits", Int, 0; bounds = (0, 9),
                          description = "zero-padding of {member} in file names (0 = none)"),
        ],
        "particles" => [
            ParameterSpec("labels", Vector{String}, ["release"]; description = "labels of the particle sets"),
        ],
        "entropy" => [
            ParameterSpec("window_s", Float64, 2592000.0; units = "s", bounds = (1e-6, 1e12),
                          description = "width of the release windows of the synoptic and member distributions " *
                                        "(multiple of the release bin of the files)"),
            ParameterSpec("window_step_s", Float64, 2592000.0; units = "s", bounds = (1e-6, 1e12),
                          description = "step between the starts of consecutive windows (multiple of the " *
                                        "release bin; = window_s for adjacent windows)"),
            ParameterSpec("climatology", Vector{String}, String[];
                          description = "release period [\"YYYY-MM-DD\", \"YYYY-MM-DD\"] of the climatological " *
                                        "distribution and of the averages: the windows entirely inside it " *
                                        "(empty: all windows)"),
            ParameterSpec("delays_s", Vector{Float64}, Float64[]; units = "s", bounds = (0, 1e12),
                          description = "ages of the particles (ends of delay bins of the files); empty: all"),
            ParameterSpec("lost", String, "state"; allowed = ["state", "exclude"],
                          description = "state: the particles lost before the age form one more state of the " *
                                        "distribution; exclude: distribution of the particles still in the domain"),
            ParameterSpec("units", String, "nat"; allowed = ["nat", "bit"],
                          description = "units of entropy and relative entropy (natural or base-2 logarithm)"),
            ParameterSpec("bias_correction", String, "none"; allowed = ["none", "miller_madow"],
                          description = "entropy estimator: plug-in, or with the Miller–Madow correction " *
                                        "(K − 1)/(2N) (relative entropies are always plug-in)"),
            ParameterSpec("null_draws", Int, 20; bounds = (0, 10^6),
                          description = "multinomial samples for the null level of the chaotic information " *
                                        "(members drawn from the synoptic distribution); 0: none"),
            ParameterSpec("rng_seed", Int, 1; bounds = (0, typemax(Int)),
                          description = "random seed of the null samples (results independent of the threads)"),
            ParameterSpec("max_memory_gb", Float64, 16.0; units = "GB", bounds = (1e-6, 1e6),
                          description = "maximum memory for the counts of all members at one delay"),
        ],
        "output" => [
            ParameterSpec("file", String, "entropy/entropy_{label}.nc";
                          description = "output file ({label} replaced)"),
            ParameterSpec("overwrite", Bool, false; description = "overwrite an existing output file"),
        ],
    ];
    checks = [
        p -> isempty(p["ensemble"]["members"]) ? "[ensemble] members is empty" :
             allunique(p["ensemble"]["members"]) ? nothing : "[ensemble] members must be distinct",
        p -> isempty(p["particles"]["labels"]) ? "[particles] labels is empty" : nothing,
        p -> occursin(r"^occupancy_b\d+$", p["input"]["variable"]) ? nothing :
             "[input] variable must be occupancy_b<n> (the only probability distributions of the files)",
        p -> length(p["entropy"]["climatology"]) in (0, 2) ? nothing :
             "[entropy] climatology must be empty or [\"YYYY-MM-DD\", \"YYYY-MM-DD\"]",
        p -> length(p["particles"]["labels"]) > 1 && !occursin("{label}", p["output"]["file"]) ?
             "[output] file must contain {label} when there are several labels" : nothing,
    ],
)

register_schema!(ENTROPY_SCHEMA)

"""Release bins, delays and ocean destinations shared by the files of all members."""
struct EntropyLayout
    release_start :: Vector{Float64}
    release_end :: Vector{Float64}
    delay_end :: Vector{Float64}
    usable :: Matrix{Bool}           # (release bin, delay): all particles followed for the delay
    ocean :: Vector{Int}             # linear indices of the destinations with ocean cells
    time_units :: String
end

"""Bins and ocean destinations of a connectivity file (checks the variable)."""
function entropy_layout(path, variable)
    NCDataset(path) do ds
        haskey(ds, variable) || throw(ArgumentError("$path: no variable $variable (computed with occupancy = true " *
                                                    "and this block size?)"))
        dimnames(ds[variable])[3:4] == ("release", "delay") ||
            throw(ArgumentError("$path: $variable is not a count by (x, y, release, delay)"))
        n = variable[length("occupancy_b") + 1:end]
        a = ds.attrib
        for k in ("trajectories.advection.start_time_s", "trajectories.advection.duration_s",
                  "trajectories.advection.timestep_s")
            haskey(a, k) || throw(ArgumentError("$path: global attribute $k missing"))
        end
        sign = string(get(a, "trajectories.advection.direction", "forward")) == "forward" ? 1 : -1
        run_end = Float64(a["trajectories.advection.start_time_s"]) + sign * Float64(a["trajectories.advection.duration_s"])
        dt = Float64(a["trajectories.advection.timestep_s"])
        rs = Float64.(ds["release_start"].var[:])
        re = Float64.(ds["release_end"].var[:])
        de = Float64.(ds["delay_end"].var[:])
        # As enoch_viz: last release time (release_end − time step) + delay ≤ end of the run.
        usable = [sign * ((re[b] - sign * dt) + sign * de[a] - run_end) <= 1e-6 for b in eachindex(re), a in eachindex(de)]
        ocean = findall(vec(ds["ocean_cells_b$n"][:, :]) .> 0)
        units = ds["release_start"].attrib["units"]
        EntropyLayout(rs, re, de, usable, ocean, units)
    end
end

"""Release windows: (first bin, last bin) for every window entirely inside the release bins."""
function entropy_windows(layout, window_s, step_s)
    width = layout.release_end[1] - layout.release_start[1]
    nw = window_s / abs(width)
    ns = step_s / abs(width)
    for (name, v, x) in (("window_s", window_s, nw), ("window_step_s", step_s, ns))
        (x >= 1 - 1e-9 && abs(x - round(x)) <= 1e-6) ||
            throw(ArgumentError("[entropy] $name = $v must be a multiple of the release bin ($(abs(width)) s)"))
    end
    nw, ns = round(Int, nw), round(Int, ns)
    nb = length(layout.release_start)
    return [(b, b + nw - 1) for b in 1:ns:(nb - nw + 1)]
end

"""Time [file units] of 00:00 on the date "YYYY-MM-DD"."""
function entropy_date(text, units)
    m = match(r"^\s*(-?\d+)-(\d{1,2})-(\d{1,2})\s*$", text)
    m === nothing && throw(ArgumentError("[entropy] climatology: date '$text' is not YYYY-MM-DD"))
    y, mo, d = parse.(Int, (m[1], m[2], m[3]))
    valid_date(y, mo, d) || throw(ArgumentError("[entropy] climatology: invalid date '$text'"))
    return cal_time(condition_calendar(units), y, mo, d)
end

"""
    run_entropy(params; labels = nothing, verbose = true) -> Vector{String}

Entropy diagnostics of every label (one output file per label). Returns the
files written.
"""
function run_entropy(params; labels = nothing, verbose = true)
    labels = labels === nothing ? params["particles"]["labels"] : labels
    return [entropy_label(params, l; verbose) for l in labels]
end

function entropy_label(params, label; verbose = true)
    inp, ens, ent = params["input"], params["ensemble"], params["entropy"]
    path = replace(params["output"]["file"], "{label}" => label)
    isfile(path) && !params["output"]["overwrite"] &&
        throw(ArgumentError("output file exists (set overwrite = true): $path"))
    members = ens["members"]
    pattern = replace(inp["connectivity_files"], "{label}" => label)
    files = [only_file(member_files(pattern, m, ens["member_digits"]), pattern, m) for m in members]
    variable = inp["variable"]
    layout = entropy_layout(files[1], variable)
    # Same layout and particles in all members.
    for (f, m) in zip(files, members)
        NCDataset(f) do ds
            for (key, value) in (("member", m), ("label", label))
                haskey(ds.attrib, key) && string(ds.attrib[key]) != string(value) &&
                    throw(ArgumentError("$f: $key = $(ds.attrib[key]), expected $value"))
            end
        end
        f == files[1] && continue
        other = entropy_layout(f, variable)
        (other.release_start == layout.release_start && other.delay_end == layout.delay_end &&
         other.ocean == layout.ocean && other.usable == layout.usable) ||
            throw(ArgumentError("$f: release bins, delays or ocean destinations differ from $(files[1])"))
    end
    windows = entropy_windows(layout, ent["window_s"], ent["window_step_s"])
    isempty(windows) && throw(ArgumentError("[entropy] window_s is longer than the release period of the files"))
    # Climatology: windows entirely inside the period.
    clim = trues(length(windows))
    if !isempty(ent["climatology"])
        t0, t1 = (entropy_date(d, layout.time_units) for d in ent["climatology"])
        t0 < t1 || throw(ArgumentError("[entropy] climatology: the first date must be before the second"))
        lo = min.(layout.release_start, layout.release_end)
        hi = max.(layout.release_start, layout.release_end)
        clim = [lo[w[1]] >= t0 - 1e-6 && hi[w[2]] <= t1 + 1e-6 for w in windows]
        any(clim) || throw(ArgumentError("[entropy] no release window inside the climatology period"))
    end
    # Delays.
    delays = if isempty(ent["delays_s"])
        collect(eachindex(layout.delay_end))
    else
        map(ent["delays_s"]) do d
            k = findfirst(x -> abs(x - d) <= 1e-6 * max(d, 1.0), layout.delay_end)
            k === nothing && throw(ArgumentError("[entropy] delay $d s is not the end of a delay bin of the files " *
                                                 "(available: $(join(layout.delay_end, ", ")) s)"))
            k
        end
    end
    nb, nm, nk = length(layout.release_start), length(members), length(layout.ocean)
    need = 4.0 * nk * nb * nm
    need > ent["max_memory_gb"] * 1e9 &&
        throw(ArgumentError("the counts of all members at one delay need $(round(need / 1e9; digits = 2)) GB " *
                            "(> max_memory_gb = $(ent["max_memory_gb"])): use a larger block size"))
    released = NCDataset(f -> Int64.(f["released"][:]), files[1])
    for f in files[2:end]
        NCDataset(f -> Int64.(f["released"][:]), f) == released ||
            throw(ArgumentError("$f: released particles differ from $(files[1]) (not the same particles in all members)"))
    end
    lost_state = ent["lost"] == "state"
    corr = ent["bias_correction"]
    nwin, nd = length(windows), length(delays)
    res = EntropyResults(nm, nwin, nd)
    mismatch = 0
    counts = zeros(Int32, nk, nb, nm)
    elapsed = @elapsed for (id, a) in enumerate(delays)
        for (im, f) in enumerate(files)
            NCDataset(f) do ds
                for b in 1:nb
                    layout.usable[b, a] || continue
                    slice = ds[variable][:, :, b, a]
                    @views counts[:, b, im] .= vec(slice)[layout.ocean]
                end
            end
        end
        # Lost state: released particles not in the map; mismatch with the lost counts of the files (check).
        lostc = zeros(Int64, nb, nm)
        for im in 1:nm, b in 1:nb
            layout.usable[b, a] || continue
            lostc[b, im] = released[b] - sum(Int64, view(counts, :, b, im))
            lostc[b, im] < 0 && throw(ArgumentError("$(files[im]): more particles in the map than released " *
                                                    "(release bin $b, delay $(layout.delay_end[a]) s)"))
        end
        for (im, f) in enumerate(files)
            fl = NCDataset(ds -> Int64.(ds["lost"][:, :]), f)
            for b in 1:nb
                layout.usable[b, a] || continue
                mismatch = max(mismatch, abs(lostc[b, im] - sum(view(fl, b, 1:a))))
            end
        end
        usable_w = [all(view(layout.usable, w[1]:w[2], a)) for w in windows]
        # Counts by window: (state, member) per window (state K+1 = lost).
        nstate = nk + (lost_state ? 1 : 0)
        wcounts = Vector{Matrix{Int64}}(undef, nwin)
        Threads.@threads for iw in 1:nwin
            usable_w[iw] || continue
            b0, b1 = windows[iw]
            cm = zeros(Int64, nstate, nm)
            for im in 1:nm, b in b0:b1
                @views cm[1:nk, im] .+= counts[:, b, im]
                lost_state && (cm[nstate, im] += lostc[b, im])
            end
            wcounts[iw] = cm
        end
        climw = [iw for iw in 1:nwin if usable_w[iw] && clim[iw]]
        pclim = zeros(Int64, nstate)
        for iw in climw
            pclim .+= vec(sum(wcounts[iw]; dims = 2))
        end
        Nclim = sum(pclim)
        res.N_clim[id] = Nclim
        res.K_clim[id] = occupied(pclim)
        res.H_clim[id] = entropy_counts(pclim; correction = corr)
        res.n_windows_clim[id] = length(climw)
        res.lost_clim[id] = lost_state && Nclim > 0 ? pclim[end] / Nclim :
                            clim_lost_fraction(climw, windows, lostc, released)
        Threads.@threads for iw in 1:nwin
            usable_w[iw] || continue
            entropy_window!(res, wcounts[iw], pclim, iw, id, corr, ent, a,
                            lost_state, lostc, released, windows[iw])
        end
        # Averages over the climatology windows (N-weighted).
        sw = sum((res.N_syn[iw, id] for iw in climw); init = 0.0)
        if sw > 0
            hsyn = sum(res.N_syn[iw, id] * res.H_syn[iw, id] for iw in climw) / sw
            hmem = sum(res.N_mem[im, iw, id] * res.H_mem[im, iw, id]
                       for iw in climw for im in 1:nm if res.N_mem[im, iw, id] > 0) / sw
            res.I_forced[id] = res.H_clim[id] - hsyn
            res.I_chaotic[id] = hsyn - hmem
            res.I_chaotic_null[id] = sum(res.N_syn[iw, id] * res.I_chaotic_null_window[iw, id] for iw in climw) / sw
            res.I_chaotic_null_analytic[id] =
                sum(res.N_syn[iw, id] * res.I_chaotic_null_analytic_window[iw, id] for iw in climw) / sw
        end
        verbose && (println("label $label: delay $(layout.delay_end[a] / 86400) d: H_clim = ",
                            round(res.H_clim[id]; sigdigits = 4), ", I_forced = ", round(res.I_forced[id]; sigdigits = 3),
                            ", I_chaotic = ", round(res.I_chaotic[id]; sigdigits = 3), " (null ",
                            round(res.I_chaotic_null[id]; sigdigits = 3), ") nat"); flush(stdout))
    end
    scale = ent["units"] == "bit" ? 1 / log(2) : 1.0
    mkpath(dirname(abspath(path)))
    tmp = path * ".part"
    NCDataset(tmp, "c") do ds
        write_entropy_file!(ds, res, scale, params, label, files, layout, windows, clim, delays, mismatch)
    end
    mv(tmp, path; force = true)
    verbose && (println("label $label: $(nm) members, $(nwin) windows, $(nd) delays, $(round(elapsed; digits = 1)) s -> $path");
                flush(stdout))
    return path
end

only_file(files, pattern, m) =
    length(files) == 1 ? files[1] :
    throw(ArgumentError("$pattern: $(length(files)) files for member $m (one connectivity file per member expected)"))

function clim_lost_fraction(climw, windows, lostc, released)
    num, den = 0.0, 0.0
    for iw in climw, b in windows[iw][1]:windows[iw][2]
        num += sum(view(lostc, b, :))
        den += released[b] * size(lostc, 2)
    end
    return den > 0 ? num / den : NaN
end

"""Results of one label (nat), dimensions (member, window, delay)."""
struct EntropyResults
    H_mem :: Array{Float64, 3}
    D_mem_syn :: Array{Float64, 3}
    D_mem_clim :: Array{Float64, 3}
    N_mem :: Array{Float64, 3}
    K_mem :: Array{Int, 3}
    lost_mem :: Array{Float64, 3}
    H_syn :: Matrix{Float64}
    D_syn_clim :: Matrix{Float64}
    N_syn :: Matrix{Float64}
    K_syn :: Matrix{Int}
    lost_syn :: Matrix{Float64}
    I_chaotic_window :: Matrix{Float64}
    I_chaotic_null_window :: Matrix{Float64}
    I_chaotic_null_sd_window :: Matrix{Float64}
    I_chaotic_null_analytic_window :: Matrix{Float64}
    H_clim :: Vector{Float64}
    N_clim :: Vector{Float64}
    K_clim :: Vector{Int}
    lost_clim :: Vector{Float64}
    n_windows_clim :: Vector{Int}
    I_forced :: Vector{Float64}
    I_chaotic :: Vector{Float64}
    I_chaotic_null :: Vector{Float64}
    I_chaotic_null_analytic :: Vector{Float64}
end

function EntropyResults(nm, nw, nd)
    f3() = fill(NaN, nm, nw, nd)
    f2() = fill(NaN, nw, nd)
    f1() = fill(NaN, nd)
    return EntropyResults(f3(), f3(), f3(), zeros(nm, nw, nd), zeros(Int, nm, nw, nd), f3(),
                          f2(), f2(), zeros(nw, nd), zeros(Int, nw, nd), f2(), f2(), f2(), f2(), f2(),
                          f1(), zeros(nd), zeros(Int, nd), f1(), zeros(Int, nd), f1(), f1(), f1(), f1())
end

function entropy_window!(res, cm, pclim, iw, id, corr, ent, a, lost_state, lostc, released, (b0, b1))
    nm = size(cm, 2)
    pooled = vec(sum(cm; dims = 2))
    Nw = sum(pooled)
    res.N_syn[iw, id] = Nw
    res.K_syn[iw, id] = occupied(pooled)
    res.H_syn[iw, id] = entropy_counts(pooled; correction = corr)
    res.D_syn_clim[iw, id] = relative_entropy_counts(pooled, pclim)
    rel_w = sum(view(released, b0:b1))
    lw = sum(view(lostc, b0:b1, :))
    res.lost_syn[iw, id] = lw / (rel_w * nm)
    hm = 0.0
    for im in 1:nm
        c = view(cm, :, im)
        n = sum(c)
        res.N_mem[im, iw, id] = n
        res.K_mem[im, iw, id] = occupied(c)
        res.lost_mem[im, iw, id] = sum(view(lostc, b0:b1, im)) / rel_w
        n > 0 || continue
        res.H_mem[im, iw, id] = entropy_counts(c; correction = corr)
        res.D_mem_syn[im, iw, id] = relative_entropy_counts(c, pooled)
        res.D_mem_clim[im, iw, id] = relative_entropy_counts(c, pclim)
        hm += n * res.H_mem[im, iw, id]
    end
    Nw > 0 || return
    res.I_chaotic_window[iw, id] = res.H_syn[iw, id] - hm / Nw
    # Null level: members drawn from the synoptic distribution with their sizes.
    sizes = [Int(res.N_mem[im, iw, id]) for im in 1:nm]
    ks, km = res.K_syn[iw, id], view(res.K_mem, :, iw, id)
    analytic = (ks - 1) * (nm - 1) / (2Nw)
    if corr == "miller_madow"     # first-order null of the corrected estimator
        analytic += ((ks - 1) - sum(k - 1 for (k, n) in zip(km, sizes) if n > 0)) / (2Nw)
    end
    res.I_chaotic_null_analytic_window[iw, id] = analytic
    if ent["null_draws"] > 0
        seed = hash((ent["rng_seed"], iw, a), UInt(0x656e74726f7079))
        rng = Random.Xoshiro(seed)
        mu, sd = null_member_information(rng, pooled, sizes, ent["null_draws"]; correction = corr)
        res.I_chaotic_null_window[iw, id] = mu
        res.I_chaotic_null_sd_window[iw, id] = sd
    end
    return
end

function write_entropy_file!(ds, res, scale, params, label, files, layout, windows, clim, delays, mismatch)
    ent = params["entropy"]
    u = ent["units"]
    ds.attrib["title"] = "EnOCH entropy diagnostics"
    ds.attrib["source"] = "Enoch.jl v$(ENOCH_VERSION), enoch entropy"
    ds.attrib["label"] = label
    ds.attrib["members"] = join(params["ensemble"]["members"], " ")
    ds.attrib["variable"] = params["input"]["variable"]
    ds.attrib["input_files"] = join(files, ", ")
    ds.attrib["comment"] =
        "Distributions of the particles at each age (delay): over the ocean destinations of the variable" *
        (ent["lost"] == "state" ? " plus the state 'lost' (released particles not in the map)" :
                                  " (particles still in the domain)") *
        ". member: one member, one release window; syn (synoptic): all members pooled for the window; " *
        "clim (climatology): all members and all windows inside the climatology period pooled. " *
        "H: entropy ($(ent["bias_correction"]) estimator); D_a_b: relative entropy D(a || b) (plug-in). " *
        "I_forced = H_clim - <H_syn>, I_chaotic = <H_syn> - <H_mem> (N-weighted means over the climatology " *
        "windows); I_chaotic_null: the same when the members are drawn from the synoptic distribution. " *
        "See docs/src/entropy.md."
    for (k, v) in ent
        ds.attrib["entropy.$k"] = v isa Bool ? string(v) : v isa Vector{String} ? join(v, ", ") :
                                  v isa Vector && isempty(v) ? "" : v
    end
    ds.attrib["max_lost_mismatch"] = mismatch
    defDim(ds, "member", size(res.H_mem, 1))
    defDim(ds, "window", length(windows))
    defDim(ds, "delay", length(delays))
    defVar(ds, "member", Int32.(params["ensemble"]["members"]), ("member",); attrib = ["long_name" => "ensemble member"])
    defVar(ds, "window_start", [layout.release_start[w[1]] for w in windows], ("window",);
           attrib = ["units" => layout.time_units, "long_name" => "start of the release window"])
    defVar(ds, "window_end", [layout.release_end[w[2]] for w in windows], ("window",);
           attrib = ["units" => layout.time_units, "long_name" => "end of the release window (excluded)"])
    defVar(ds, "in_climatology", Int8.(clim), ("window",);
           attrib = ["long_name" => "1 if the window is inside the climatology period"])
    defVar(ds, "delay_end", layout.delay_end[delays], ("delay",);
           attrib = ["units" => "s", "long_name" => "age of the particles"])
    info(name) = ["units" => u, "long_name" => name]
    count_attr(name) = ["long_name" => name]
    vars3 = (("H_mem", res.H_mem, true, "entropy of the member distribution"),
             ("D_mem_syn", res.D_mem_syn, true, "relative entropy D(member || synoptic)"),
             ("D_mem_clim", res.D_mem_clim, true, "relative entropy D(member || climatology)"),
             ("N_mem", res.N_mem, false, "particles of the member distribution"),
             ("K_mem", res.K_mem, false, "occupied states of the member distribution"),
             ("lost_fraction_mem", res.lost_mem, false, "fraction of the released particles lost before the age"))
    for (name, x, scaled, long) in vars3
        defVar(ds, name, scaled ? x .* scale : x, ("member", "window", "delay");
               attrib = scaled ? info(long) : count_attr(long))
    end
    vars2 = (("H_syn", res.H_syn, true, "entropy of the synoptic distribution"),
             ("D_syn_clim", res.D_syn_clim, true, "relative entropy D(synoptic || climatology)"),
             ("N_syn", res.N_syn, false, "particles of the synoptic distribution"),
             ("K_syn", res.K_syn, false, "occupied states of the synoptic distribution"),
             ("lost_fraction_syn", res.lost_syn, false, "fraction of the released particles lost before the age"),
             ("I_chaotic_window", res.I_chaotic_window, true, "H_syn - N-weighted mean of H_mem for the window"),
             ("I_chaotic_null_window", res.I_chaotic_null_window, true,
              "null level of I_chaotic_window (mean over the multinomial samples)"),
             ("I_chaotic_null_sd_window", res.I_chaotic_null_sd_window, true,
              "standard deviation of the null level over the samples"),
             ("I_chaotic_null_analytic_window", res.I_chaotic_null_analytic_window, true,
              "first-order null level (K - 1)(M - 1)/(2N) (and correction terms)"))
    for (name, x, scaled, long) in vars2
        defVar(ds, name, scaled ? x .* scale : x, ("window", "delay"); attrib = scaled ? info(long) : count_attr(long))
    end
    vars1 = (("H_clim", res.H_clim, true, "entropy of the climatological distribution"),
             ("N_clim", res.N_clim, false, "particles of the climatological distribution"),
             ("K_clim", res.K_clim, false, "occupied states of the climatological distribution"),
             ("lost_fraction_clim", res.lost_clim, false, "fraction of the released particles lost before the age"),
             ("n_windows_clim", res.n_windows_clim, false, "windows of the climatology used at this age"),
             ("I_forced", res.I_forced, true, "information given by the release window: H_clim - <H_syn>"),
             ("I_chaotic", res.I_chaotic, true, "information given by the member: <H_syn> - <H_mem>"),
             ("I_chaotic_null", res.I_chaotic_null, true, "null level of I_chaotic (members drawn from the synoptic distribution)"),
             ("I_chaotic_null_analytic", res.I_chaotic_null_analytic, true, "first-order null level of I_chaotic"))
    for (name, x, scaled, long) in vars1
        defVar(ds, name, scaled ? x .* scale : x, ("delay",); attrib = scaled ? info(long) : count_attr(long))
    end
    return
end
