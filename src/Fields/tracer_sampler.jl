# Tagging particles with tracer values (e.g. temperature, salinity) sampled
# at their positions at their observation times.
#
# Each tracer is a T-point field, or a field at W points (T columns, W
# levels: e.g. the vertical diffusivity), read like the velocity (record
# source + time window). Values are interpolated with the "masked_linear"
# scheme (src/Interpolation/masked.jl). A particle gets a value when it is written
# in the output at that time (active, or lost or completed exactly then);
# otherwise NaN.

struct TracerSampler{G, W}
    grid :: G
    names :: Vector{String}
    windows :: Vector{W}
    attributes :: Vector{Dict{String, Any}}    # units, long_name, ... of each tracer
    locations :: Vector{Symbol}                # :t (T levels) or :w (W levels) of each tracer
    values :: Vector{Vector{Float64}}          # values[k][j] for tracer k, j-th sampled particle
end

"""
    TracerSampler(grid, names, sources; nslots = 2, attributes, locations, eltype = Float64,
                  prefetch = false)

`locations[k]`: `:t` (default) for a field at T points, `:w` for a field at
W points (z-level grids only). With `prefetch`, the windows get one more
slot, for the record loaded in the background (see `prefetch!`).
"""
function TracerSampler(grid::CGrid, names, sources; nslots = 2,
                       attributes = [Dict{String, Any}() for _ in names],
                       locations = fill(:t, length(names)), eltype = Float64, prefetch = false)
    length(names) == length(sources) == length(attributes) == length(locations) ||
        throw(DimensionMismatch("one source, one attribute set and one location per tracer"))
    all(in((:t, :w)), locations) || throw(ArgumentError("tracer locations must be :t or :w"))
    grid isa CrocoGrid && any(==(:w), locations) &&
        throw(ArgumentError("tracers at W points are not implemented on CROCO grids"))
    for (name, s) in zip(names, sources)
        record_size(s) == (grid.nx, grid.ny, grid.nz) ||
            throw(DimensionMismatch("tracer $name has size $(record_size(s)), grid is $((grid.nx, grid.ny, grid.nz))"))
    end
    windows = [FieldWindow(s; nslots = nslots + prefetch, eltype, prefetch) for s in sources]
    return TracerSampler(grid, collect(String, names), windows, collect(attributes),
                         collect(Symbol, locations), [Float64[] for _ in names])
end

ntracers(s::TracerSampler) = length(s.names)
windows(s::TracerSampler) = s.windows

"""
    sample!(sampler, particles, t, indices = eachindex(particles.id)) -> sampler.values

Sample every tracer at time `t` at the positions of the particles `indices`
that are written at that time: `values[k][j]` for particle `indices[j]`.
"""
function sample!(s::TracerSampler, p::Particles, t, indices = eachindex(p.id))
    for (k, window) in enumerate(s.windows)
        ensure_window!(window, t, t)
        levels = s.locations[k] == :w ? s.grid.depth_w_m : s.grid.depth_t_m
        values = s.values[k]
        length(values) == length(indices) || resize!(values, length(indices))
        Threads.@threads for j in eachindex(indices)
            @inbounds i = indices[j]
            @inbounds values[j] = is_written(p, i, t) ?
                interpolate_tracer(window, s.grid, p.x[i], p.y[i], tracer_depth(s.grid, p, i), t, levels) : NaN
        end
    end
    return s.values
end

"""
Vertical coordinate of particle i in the units of the grid levels
(`depth_t_m`, `depth_w_m`): the depth [m] on z-level grids (the vertical
state `zs` is not a depth with `cgrid_flux` on NEMO grids), the fractional
level index κ = `zs` on CROCO grids.
"""
@inline tracer_depth(g::CGrid, p::Particles, i) = p.depth[i]
@inline tracer_depth(g::CrocoGrid, p::Particles, i) = p.zs[i]

"""
Whether particle i appears in the output at time t: active, lost at t, or
completed (a completed particle is only asked for at its completion time,
its last observation).
"""
@inline is_written(p::Particles, i, t) =
    p.status[i] == ACTIVE || p.status[i] == COMPLETED || (is_lost(p.status[i]) && p.time_lost[i] == t)
