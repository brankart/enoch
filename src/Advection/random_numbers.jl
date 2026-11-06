# Counter-based random numbers for reproducible stochastic advection.
#
# Every random number is a pure function of a key (run seed, member, label),
# the particle id, the time-step index and a component index. Results are
# therefore identical whatever the number of threads or processes, the
# particle order, or the split of particles into parts.
#
# Uniform numbers: SplitMix64 output function (finaliser of Steele, Lea and
# Flood, "Fast splittable pseudorandom number generators", OOPSLA 2014)
# applied to a combination of the counters. Normal numbers: Box-Muller.
# Labels are hashed with 64-bit FNV-1a (stable across Julia versions, unlike
# `hash`).

@inline function splitmix64(x::UInt64)
    z = x + 0x9e3779b97f4a7c15
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return z ⊻ (z >> 31)
end

"""64-bit FNV-1a hash of a string."""
function fnv1a64(s::AbstractString)
    h = 0xcbf29ce484222325
    for b in codeunits(s)
        h = (h ⊻ UInt64(b)) * 0x00000100000001b3
    end
    return h
end

"""
    noise_key(seed, member, label) -> UInt64

Key of a random stream: different seeds, members or labels give
independent streams.
"""
noise_key(seed::Integer, member::Integer, label::AbstractString) =
    splitmix64(splitmix64(splitmix64(UInt64(seed)) ⊻ UInt64(member)) ⊻ fnv1a64(label))

@inline counter_hash(key, id, step, k) =
    splitmix64(splitmix64(splitmix64(key ⊻ UInt64(id)) ⊻ UInt64(step)) ⊻ UInt64(k))

# Uniform in (0, 1] from the 53 high bits.
@inline uniform_open0(x::UInt64) = 1.0 - (x >> 11) * 0x1.0p-53

"""
    normal_pair(key, id, step, pair) -> (z1, z2)

Two independent standard normal numbers (Box-Muller) for counters
(id, step, pair).
"""
@inline function normal_pair(key, id, step, pair)
    u1 = uniform_open0(counter_hash(key, id, step, 2pair))
    u2 = uniform_open0(counter_hash(key, id, step, 2pair + 1))
    r = sqrt(-2 * log(u1))
    s, c = sincospi(2 * u2)
    return r * c, r * s
end
