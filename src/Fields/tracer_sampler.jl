# Tagging particles with tracer values (e.g. temperature, salinity) sampled
# at their positions at every output time.
#
# Each tracer is a T-point field read like the velocity (record source +
# time window). Values are interpolated with the "masked_linear" scheme
# (src/Interpolation/masked.jl). A particle gets a value when it is written
# in the output at that time (active, or lost exactly then); otherwise NaN.

struct TracerSampler{G, W}
    grid :: G
    names :: Vector{String}
    windows :: Vector{W}
    attributes :: Vector{Dict{String, Any}}    # units, long_name, ... of each tracer
    values :: Vector{Vector{Float64}}          # values[k][i] for tracer k, particle i
end

"""
    TracerSampler(grid, names, sources; nslots = 2, attributes, eltype = Float64,
                  prefetch = false)

With `prefetch`, the windows get one more slot, for the record loaded in
the background (see `prefetch!`).
"""
function TracerSampler(grid::CGrid, names, sources; nslots = 2,
                       attributes = [Dict{String, Any}() for _ in names], eltype = Float64,
                       prefetch = false)
    length(names) == length(sources) == length(attributes) ||
        throw(DimensionMismatch("one source and one attribute set per tracer"))
    for (name, s) in zip(names, sources)
        record_size(s) == (grid.nx, grid.ny, grid.nz) ||
            throw(DimensionMismatch("tracer $name has size $(record_size(s)), grid is $((grid.nx, grid.ny, grid.nz))"))
    end
    windows = [FieldWindow(s; nslots = nslots + prefetch, eltype, prefetch) for s in sources]
    return TracerSampler(grid, collect(String, names), windows, collect(attributes),
                         [Float64[] for _ in names])
end

ntracers(s::TracerSampler) = length(s.names)
windows(s::TracerSampler) = s.windows

"""
    sample!(sampler, particles, t) -> sampler.values

Sample every tracer at the positions of the particles written at time `t`.
"""
function sample!(s::TracerSampler, p::Particles, t)
    for (k, window) in enumerate(s.windows)
        ensure_window!(window, t, t)
        values = s.values[k]
        length(values) == length(p) || resize!(values, length(p))
        Threads.@threads for i in eachindex(p.id)
            @inbounds values[i] = is_written(p, i, t) ?
                interpolate_tracer(window, s.grid, p.x[i], p.y[i], p.zs[i], t) : NaN
        end
    end
    return s.values
end

"""Whether particle i appears in the output at time t (active, or lost at t)."""
@inline is_written(p::Particles, i, t) =
    p.status[i] == ACTIVE || (is_lost(p.status[i]) && p.time_lost[i] == t)
