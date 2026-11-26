# Information-theory diagnostics (src/Diagnostics/entropy.jl) and
# `enoch entropy` (src/Run/entropy_run.jl) on synthetic connectivity files.

using NCDatasets
using Random
using Statistics

"""Synthetic connectivity file: occupancy_b1(x, y, release, delay) with the layout of `enoch connectivity`."""
function write_test_connectivity(path, occ, released; member = 1, label = "src", bin_s = 432000.0,
                                 start_s = 0.0, duration_s = nothing, timestep_s = 1800.0,
                                 ocean = trues(size(occ, 1), size(occ, 2)))
    nx, ny, nb, nd = size(occ)
    duration_s = duration_s === nothing ? (nb + nd) * bin_s : duration_s
    NCDataset(path, "c") do ds
        ds.attrib["member"] = member
        ds.attrib["label"] = label
        ds.attrib["trajectories.advection.start_time_s"] = start_s
        ds.attrib["trajectories.advection.duration_s"] = duration_s
        ds.attrib["trajectories.advection.timestep_s"] = timestep_s
        ds.attrib["trajectories.advection.direction"] = "forward"
        defDim(ds, "release", nb); defDim(ds, "delay", nd)
        defDim(ds, "x_b1", nx); defDim(ds, "y_b1", ny)
        units = "seconds since 2017-01-01 00:00:00"
        v = defVar(ds, "release_start", Float64, ("release",); attrib = ["units" => units])
        v.var[:] = start_s .+ (0:nb - 1) .* bin_s
        v = defVar(ds, "release_end", Float64, ("release",); attrib = ["units" => units])
        v.var[:] = start_s .+ (1:nb) .* bin_s
        defVar(ds, "delay_end", collect((1:nd) .* bin_s), ("delay",); attrib = ["units" => "s"])
        defVar(ds, "released", Int64.(released), ("release",))
        lost = zeros(Int64, nb, nd)
        for b in 1:nb, a in 1:nd
            prev = a == 1 ? 0 : released[b] - sum(occ[:, :, b, a - 1])
            lost[b, a] = (released[b] - sum(occ[:, :, b, a])) - prev
        end
        defVar(ds, "lost", lost, ("release", "delay"))
        defVar(ds, "ocean_cells_b1", Int32.(ocean), ("x_b1", "y_b1"))
        defVar(ds, "occupancy_b1", Int32.(occ), ("x_b1", "y_b1", "release", "delay"))
    end
    return path
end

function entropy_test_params(dir; members = [1, 2], window_s = 2 * 432000.0, step_s = window_s,
                             climatology = String[], lost = "state", units = "nat", correction = "none",
                             null_draws = 0, delays = Float64[])
    p = Dict{String, Any}(
        "input" => Dict{String, Any}("connectivity_files" => joinpath(dir, "conn_{label}_m{member}.nc"),
                                     "variable" => "occupancy_b1"),
        "ensemble" => Dict{String, Any}("members" => members, "member_digits" => 0),
        "particles" => Dict{String, Any}("labels" => ["src"]),
        "entropy" => Dict{String, Any}("window_s" => window_s, "window_step_s" => step_s,
                                       "climatology" => climatology, "delays_s" => delays, "lost" => lost,
                                       "units" => units, "bias_correction" => correction,
                                       "null_draws" => null_draws, "rng_seed" => 1, "max_memory_gb" => 1.0),
        "output" => Dict{String, Any}("file" => joinpath(dir, "entropy_{label}.nc"), "overwrite" => true),
    )
    return validate_parameters(p, "entropy")
end

readvar(path, name) = NCDataset(ds -> Array(ds[name].var), path)

@testset "entropy" begin
    @testset "entropy and relative entropy of counts" begin
        @test Enoch.entropy_counts([5, 5, 5, 5]) ≈ log(4)
        @test Enoch.entropy_counts([7, 0, 0]) == 0.0
        @test isnan(Enoch.entropy_counts([0, 0]))
        @test Enoch.entropy_counts([1, 3]) ≈ -(0.25 * log(0.25) + 0.75 * log(0.75))
        @test Enoch.entropy_counts([5, 5, 0, 5, 5]; correction = "miller_madow") ≈ log(4) + 3 / 40
        @test Enoch.relative_entropy_counts([1, 1], [1, 1]) == 0.0
        @test Enoch.relative_entropy_counts([1, 3], [2, 2]) ≈ 0.25 * log(0.5) + 0.75 * log(1.5)
        @test Enoch.relative_entropy_counts([1, 1], [2, 0]) == Inf
        @test Enoch.relative_entropy_counts([2, 0], [1, 1]) ≈ log(2)
        @test isnan(Enoch.relative_entropy_counts([0, 0], [1, 1]))
        @test_throws DimensionMismatch Enoch.relative_entropy_counts([1], [1, 1])
    end

    @testset "member information = mean relative entropy to the pooled distribution" begin
        rng = Xoshiro(3)
        cm = rand(rng, 0:50, 40, 6)
        cm[1:10, 2] .= 0
        I, hp, hm = Enoch.member_information(cm)
        pooled = vec(sum(cm; dims = 2))
        nm = vec(sum(cm; dims = 1))
        meanD = sum(nm[m] * Enoch.relative_entropy_counts(cm[:, m], pooled) for m in 1:6) / sum(nm)
        @test I ≈ meanD rtol = 1e-12
        @test I >= 0
        @test Enoch.member_information(repeat(cm[:, 1:1], 1, 4))[1] ≈ 0 atol = 1e-12
        # Disjoint supports, equal sizes: I = log M.
        d = zeros(Int, 9, 3); d[1:3, 1] .= 4; d[4:6, 2] .= 4; d[7:9, 3] .= 4
        @test Enoch.member_information(d)[1] ≈ log(3)
    end

    @testset "binomial and multinomial samplers" begin
        @test all(Enoch.logfactorial(k) ≈ sum(log, 1:k; init = 0.0) for k in (0, 1, 5, 1023, 1024, 3000))
        rng = Xoshiro(11)
        for (n, p) in ((10, 0.3), (1000, 0.01), (2000, 0.4), (10^6, 0.2), (10^5, 0.93), (50, 0.0), (50, 1.0))
            x = [Enoch.rand_binomial(rng, n, p) for _ in 1:20000]
            @test all(0 .<= x .<= n)
            sd = sqrt(n * p * (1 - p))
            @test abs(mean(x) - n * p) <= 5 * sd / sqrt(20000) + 1e-12
            p in (0.0, 1.0) || @test isapprox(var(x), sd^2; rtol = 0.06)
        end
        # Exact distribution: chi-square of B(12, 0.35) and B(200, 0.25) (mode branch).
        for (n, p) in ((12, 0.35), (200, 0.25))
            ndraw = 200000
            x = [Enoch.rand_binomial(rng, n, p) for _ in 1:ndraw]
            pmf = [exp(Enoch.logfactorial(n) - Enoch.logfactorial(k) - Enoch.logfactorial(n - k) +
                       k * log(p) + (n - k) * log1p(-p)) for k in 0:n]
            obs = [count(==(k), x) for k in 0:n]
            keep = pmf .* ndraw .>= 5
            chi2 = sum((obs[keep] .- ndraw .* pmf[keep]) .^ 2 ./ (ndraw .* pmf[keep]))
            @test chi2 < count(keep) + 5 * sqrt(2 * count(keep))
        end
        probs = [0.5, 0.3, 0.15, 0.05, 0.0]
        out = zeros(Int, 5)
        tot = zeros(5)
        for _ in 1:2000
            Enoch.rand_multinomial!(out, rng, 1000, probs, [1, 2, 3, 4])
            @test sum(out) == 1000
            @test out[5] == 0
            tot .+= out
        end
        @test isapprox(tot ./ 2000, 1000 .* probs; atol = 2.0)
        # Null level close to the first-order value (K − 1)(M − 1)/(2N) for large counts.
        pooled = fill(2000, 20)
        mu, sd = Enoch.null_member_information(Xoshiro(5), pooled, fill(4000, 10), 200)
        @test isapprox(mu, 19 * 9 / (2 * 40000); rtol = 0.1)
        @test sd > 0
    end

    @testset "enoch entropy on synthetic files" begin
        mktempdir() do dir
            nx, ny, nb, nd = 4, 3, 6, 2
            released = fill(100, nb)
            rng = Xoshiro(7)
            occs = Dict{Int, Array{Int, 4}}()
            for m in 1:3
                occ = zeros(Int, nx, ny, nb, nd)
                for b in 1:nb, a in 1:nd
                    n_in = a == 1 ? 100 : 80 + m          # some particles lost at the second delay
                    for _ in 1:n_in
                        occ[rand(rng, 1:nx), rand(rng, 1:2), b, a] += 1   # row y = 3 stays empty
                    end
                end
                occs[m] = occ
                write_test_connectivity(joinpath(dir, "conn_src_m$m.nc"), occ, released; member = m)
            end
            params = entropy_test_params(dir; members = [1, 2, 3])
            path = only(run_entropy(params; verbose = false))
            @test isfile(path)
            H_mem, D_ms, D_mc = readvar(path, "H_mem"), readvar(path, "D_mem_syn"), readvar(path, "D_mem_clim")
            N_mem, N_syn = readvar(path, "N_mem"), readvar(path, "N_syn")
            H_syn, D_sc, H_clim = readvar(path, "H_syn"), readvar(path, "D_syn_clim"), readvar(path, "H_clim")
            Ic, If, Icw = readvar(path, "I_chaotic"), readvar(path, "I_forced"), readvar(path, "I_chaotic_window")
            @test size(H_mem) == (3, 3, 2)               # (member, window, delay): 3 windows of 2 bins
            @test all(N_mem .== 200)                     # lost state: all released particles
            for id in 1:2
                # Exact identities of the decomposition (plug-in).
                w = N_syn[:, id]
                @test If[id] ≈ sum(w .* D_sc[:, id]) / sum(w) rtol = 1e-10
                @test If[id] ≈ H_clim[id] - sum(w .* H_syn[:, id]) / sum(w) rtol = 1e-10
                @test Ic[id] ≈ sum(N_mem[:, :, id] .* D_ms[:, :, id]) / sum(w) rtol = 1e-10
                @test all(Icw[:, id] .≈ vec(sum(N_mem[:, :, id] .* D_ms[:, :, id]; dims = 1)) ./ w)
                total = sum(N_mem[:, :, id] .* D_mc[:, :, id]) / sum(w)
                @test total ≈ If[id] + Ic[id] rtol = 1e-10
                @test all(H_clim[id] .>= H_syn[:, id] .- 1e-12)
            end
            # Hand computation of one member distribution (member 2, window 2, delay 2, lost state).
            c = vec(sum(occs[2][:, :, 3:4, 2]; dims = 3))
            @test H_mem[2, 2, 2] ≈ Enoch.entropy_counts(vcat(c, 200 - sum(c)))
            @test readvar(path, "lost_fraction_mem")[2, 2, 2] ≈ (200 - sum(c)) / 200
            # Units.
            pb = entropy_test_params(dir; members = [1, 2, 3], units = "bit")
            pathb = only(run_entropy(pb; verbose = false))
            @test readvar(pathb, "H_mem") ≈ H_mem ./ log(2)
            @test readvar(pathb, "N_mem") == N_mem
            # Lost particles excluded: distribution of the particles in the map.
            pe = entropy_test_params(dir; members = [1, 2, 3], lost = "exclude")
            pathe = only(run_entropy(pe; verbose = false))
            @test readvar(pathe, "N_mem")[2, 2, 2] == sum(c)
            @test readvar(pathe, "H_mem")[2, 2, 2] ≈ Enoch.entropy_counts(c)
            # Climatology: only the windows inside the period (bins of 5 days from 2017-01-01).
            pc = entropy_test_params(dir; members = [1, 2, 3], climatology = ["2017-01-11", "2017-01-31"])
            pathc = only(run_entropy(pc; verbose = false))
            @test readvar(pathc, "in_climatology") == Int8[0, 1, 1]
            @test all(readvar(pathc, "n_windows_clim") .== 2)
            # Delays: a subset, and an error for a delay that is not a bin end.
            pd = entropy_test_params(dir; members = [1, 2, 3], delays = [864000.0])
            @test readvar(only(run_entropy(pd; verbose = false)), "delay_end") == [864000.0]
            @test_throws ArgumentError run_entropy(entropy_test_params(dir; delays = [100.0]); verbose = false)
            # Windows must be multiples of the release bin.
            @test_throws ArgumentError run_entropy(entropy_test_params(dir; window_s = 500000.0); verbose = false)
            # Null level: computed, small for these counts, reproducible.
            pn = entropy_test_params(dir; members = [1, 2, 3], null_draws = 10)
            pathn = only(run_entropy(pn; verbose = false))
            n1 = readvar(pathn, "I_chaotic_null")
            @test all(isfinite, n1)
            @test n1 == readvar(only(run_entropy(pn; verbose = false)), "I_chaotic_null")
            @test all(readvar(pathn, "I_chaotic_null_analytic") .> 0)
        end
    end

    @testset "identical and disjoint members" begin
        mktempdir() do dir
            nx, ny, nb, nd = 3, 2, 4, 1
            occ = zeros(Int, nx, ny, nb, nd)
            occ[1, 1, :, 1] .= 30; occ[2, 2, :, 1] .= 20
            for m in 1:2
                write_test_connectivity(joinpath(dir, "conn_src_m$m.nc"), occ, fill(50, nb); member = m)
            end
            path = only(run_entropy(entropy_test_params(dir); verbose = false))
            @test all(readvar(path, "D_mem_syn") .== 0)
            @test all(abs.(readvar(path, "I_chaotic")) .< 1e-12)
            @test all(abs.(readvar(path, "I_forced")) .< 1e-12)   # the same in every window
            # Disjoint members with equal sizes: I_chaotic = log 2.
            occ2 = zeros(Int, nx, ny, nb, nd); occ2[3, 1, :, 1] .= 50
            occ1 = zeros(Int, nx, ny, nb, nd); occ1[1, 1, :, 1] .= 50
            write_test_connectivity(joinpath(dir, "conn_src_m1.nc"), occ1, fill(50, nb); member = 1)
            write_test_connectivity(joinpath(dir, "conn_src_m2.nc"), occ2, fill(50, nb); member = 2)
            path = only(run_entropy(entropy_test_params(dir); verbose = false))
            @test all(readvar(path, "I_chaotic") .≈ log(2))
            @test all(readvar(path, "D_mem_syn") .≈ log(2))
            # Members with different particles are refused.
            write_test_connectivity(joinpath(dir, "conn_src_m2.nc"), occ2, fill(51, nb); member = 2)
            @test_throws ArgumentError run_entropy(entropy_test_params(dir); verbose = false)
            # A wrong member attribute is refused.
            write_test_connectivity(joinpath(dir, "conn_src_m2.nc"), occ2, fill(50, nb); member = 5)
            @test_throws ArgumentError run_entropy(entropy_test_params(dir); verbose = false)
        end
    end

    @testset "windows not followed until the delay" begin
        mktempdir() do dir
            nx, ny, nb, nd = 2, 2, 6, 2
            occ = zeros(Int, nx, ny, nb, nd); occ[1, 1, :, :] .= 10
            # The run ends 7 bins after the start: the last bins are not followed for 2 bins.
            for m in 1:2
                write_test_connectivity(joinpath(dir, "conn_src_m$m.nc"), occ, fill(10, nb); member = m,
                                        duration_s = 7 * 432000.0)
            end
            path = only(run_entropy(entropy_test_params(dir); verbose = false))
            H = readvar(path, "H_syn")
            @test all(isfinite, H[1:3, 1]) && all(isfinite, H[1:2, 2])
            @test isnan(H[3, 2])
        end
    end

    @testset "parameters" begin
        p = entropy_test_params("."; climatology = String[])
        @test p["entropy"]["lost"] == "state"
        bad = Dict("input" => Dict("connectivity_files" => "x", "variable" => "first_arrival_b1"))
        @test_throws ParameterError validate_parameters(bad, "entropy")
        bad = Dict("input" => Dict("connectivity_files" => "x"), "entropy" => Dict("climatology" => ["2017-01-01"]))
        @test_throws ParameterError validate_parameters(bad, "entropy")
    end
end
