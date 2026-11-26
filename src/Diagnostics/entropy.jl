# Information-theory diagnostics of distributions given as counts
# (`enoch entropy`, src/Run/entropy_run.jl; docs/src/entropy.md).
#
# A distribution is a vector of counts c over K states (e.g. the ocean
# cells of a block size, plus the state "lost"); p = c / N with N = Σ c.
# All quantities are in nats (natural logarithms); the conversion to bits
# is made when the results are written.
#
#   entropy        H(p)     = −Σ p log p = log N − (1/N) Σ c log c
#   Miller–Madow   H_MM(p)  = H(p) + (K₊ − 1) / (2N),  K₊ = states with c > 0
#   relative       D(q ‖ p) = Σ q log(q / p)  (Inf if q > 0 where p = 0)
#
# Null level of the information between member and position: the members
# are drawn from the pooled distribution (multinomial samples of the same
# sizes), with an exact binomial sampler (no dependency).

"""Σ c log c over the counts (0 log 0 = 0)."""
function clogc(counts)
    s = 0.0
    @inbounds for c in counts
        c > 0 && (s += c * log(Float64(c)))
    end
    return s
end

"""Number of states with a positive count."""
occupied(counts) = count(>(0), counts)

"""
    entropy_counts(counts; correction = "none") -> H [nat]

Entropy of the distribution `counts / sum(counts)` (plug-in), or with the
Miller–Madow correction `+ (K₊ − 1)/(2N)` (`correction = "miller_madow"`).
NaN for an empty distribution.
"""
function entropy_counts(counts; correction = "none")
    n = sum(Float64, counts; init = 0.0)
    n > 0 || return NaN
    h = log(n) - clogc(counts) / n
    correction == "miller_madow" && (h += (occupied(counts) - 1) / (2n))
    return max(h, 0.0)
end

"""
    relative_entropy_counts(q, p) -> D(q ‖ p) [nat]

Relative entropy (Kullback–Leibler divergence) of the distribution of the
counts `q` from that of the counts `p` (same states). Inf if a state has
q > 0 and p = 0; NaN if either distribution is empty. Plug-in estimate.
"""
function relative_entropy_counts(q, p)
    length(q) == length(p) || throw(DimensionMismatch("relative entropy: $(length(q)) and $(length(p)) states"))
    nq = sum(Float64, q; init = 0.0)
    np = sum(Float64, p; init = 0.0)
    (nq > 0 && np > 0) || return NaN
    d = 0.0
    @inbounds for i in eachindex(q, p)
        qi = q[i]
        qi > 0 || continue
        p[i] > 0 || return Inf
        d += qi * log((qi * np) / (p[i] * nq))
    end
    return max(d / nq, 0.0)
end

# ---------------------------------------------------------------------------
# Exact binomial and multinomial samplers.

const LOGFACT_TABLE = let t = zeros(Float64, 1024)
    for k in 2:1023
        t[k + 1] = t[k] + log(Float64(k))
    end
    t
end

"""log(k!) (table below 1024, Stirling series above: relative error < 1e-15)."""
function logfactorial(k::Integer)
    k < 0 && throw(DomainError(k, "logfactorial of a negative number"))
    k < 1024 && return LOGFACT_TABLE[k + 1]
    x = Float64(k)
    return x * log(x) - x + 0.5 * log(2π * x) + 1 / (12x) - 1 / (360x^3) + 1 / (1260x^5)
end

"""
    rand_binomial(rng, n, p) -> k

Exact sample of the binomial distribution B(n, p): inversion from 0 when
the mean is below 30, otherwise inversion from the mode outward (cost of
the order of the standard deviation).
"""
function rand_binomial(rng, n::Integer, p::Real)
    n <= 0 && return 0
    p <= 0 && return 0
    p >= 1 && return Int(n)
    p > 0.5 && return Int(n) - rand_binomial(rng, n, 1 - p)
    p = Float64(p)
    q = 1 - p
    if n * p < 30
        s = p / q
        a = (n + 1) * s
        r0 = exp(n * log1p(-p))
        while true
            u = rand(rng)
            r = r0
            k = 0
            while u > r
                u -= r
                k += 1
                k > n && break
                r *= a / k - s
            end
            k <= n && return k          # otherwise rounding left u > 0: draw again
        end
    end
    m = min(floor(Int, (n + 1) * p), Int(n))
    pm = exp(logfactorial(n) - logfactorial(m) - logfactorial(n - m) + m * log(p) + (n - m) * log1p(-p))
    pq, qp = p / q, q / p
    while true
        u = rand(rng) - pm
        u <= 0 && return m
        lo, hi, plo, phi = m, m, pm, pm
        while lo > 0 || hi < n
            if lo > 0
                plo *= lo / (n - lo + 1) * qp
                lo -= 1
                u -= plo
                u <= 0 && return lo
            end
            if hi < n
                phi *= (n - hi) / (hi + 1) * pq
                hi += 1
                u -= phi
                u <= 0 && return hi
            end
        end                              # rounding left u > 0: draw again
    end
end

"""
    rand_multinomial!(out, rng, n, probs, order)

Exact multinomial sample of size `n` over the states with probabilities
`probs` (summing to 1), by conditional binomial draws in the order `order`
(states with p > 0, preferably by decreasing p). `out` is overwritten.
"""
function rand_multinomial!(out, rng, n::Integer, probs, order)
    fill!(out, 0)
    rem = 1.0
    last = 0
    for x in order
        n == 0 && break
        px = probs[x]
        px > 0 || continue
        last = x
        if px >= rem
            out[x] += n
            n = 0
            break
        end
        k = rand_binomial(rng, n, px / rem)
        out[x] += k
        n -= k
        rem -= px
    end
    n > 0 && last > 0 && (out[last] += n)   # rounding of the remaining mass
    return out
end

"""
    member_information(counts_by_member; correction = "none") -> (I, H_pooled, H_members)

Information between member and state, from the counts of the members
(matrix: states × members): `I = H(pooled) − Σ_m (N_m / N) H(member m)`,
with the chosen entropy estimator. Without correction, I is also the
weighted mean of D(member ‖ pooled).
"""
function member_information(cm::AbstractMatrix; correction = "none")
    pooled = vec(sum(cm; dims = 2))
    n = sum(Float64, pooled)
    n > 0 || return NaN, NaN, fill(NaN, size(cm, 2))
    hp = entropy_counts(pooled; correction)
    hm = [entropy_counts(view(cm, :, m); correction) for m in axes(cm, 2)]
    nm = vec(sum(Float64, cm; dims = 1))
    mean_hm = sum((nm[m] / n) * (nm[m] > 0 ? hm[m] : 0.0) for m in axes(cm, 2))
    return hp - mean_hm, hp, hm
end

"""
    null_member_information(rng, pooled, sizes, draws; correction = "none") -> (mean, sd)

Null level of `member_information`: the members are multinomial samples of
the given sizes from the pooled distribution (all members identical in
distribution); mean and standard deviation over `draws` samples.
"""
function null_member_information(rng, pooled, sizes, draws; correction = "none")
    draws > 0 || return NaN, NaN
    n = sum(Float64, pooled)
    n > 0 || return NaN, NaN
    probs = pooled ./ n
    order = sort!(findall(>(0), pooled); by = x -> -probs[x])
    cm = zeros(Int64, length(pooled), length(sizes))
    vals = zeros(draws)
    for d in 1:draws
        for m in eachindex(sizes)
            rand_multinomial!(view(cm, :, m), rng, sizes[m], probs, order)
        end
        vals[d] = member_information(cm; correction)[1]
    end
    mu = sum(vals) / draws
    sd = draws > 1 ? sqrt(sum(abs2, vals .- mu) / (draws - 1)) : NaN
    return mu, sd
end
