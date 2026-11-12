# Uniformity diagnostic and coastal losses of a uniform seeding (MED12).
#
#   julia -t auto --project=../.. analyse.jl <trajectory file> <centre lon> <centre lat> \
#         <seeded radius km> <core radius km> [<report.md>]
#
# As validation/uniformity_swio/analyse.jl, for a NEMO z-level grid: cells
# are the T cells (i, j, k) in the index space of the flux-preserving scheme
# (src/Fields/nemo_flux_velocity.jl), with the volumes e1t e2t e3t_0 (fixed:
# linear free surface) and the particle κ from its depth (face depths =
# cumulated e3t_0). Classes of the core (T columns within the core radius):
# distance to the coast (cells, Chebyshev: 1, 2, 3, 4, ≥ 5) × layer (first
# cell, interior, deepest wet cell of the column). Losses by distance to the
# coast of the release cell.

using Enoch, NCDatasets, Printf, Statistics
using Enoch: read_grid, read_vertical_scale_factors, NemoFluxVelocity, ConstantRecords, ensure_window!,
             particle_cell, coast_distance, uniformity_stats, density_ratio, dispersion,
             great_circle_distance, LOST_COAST, LOST_BOTTOM, LOST_OPEN_BOUNDARY

traj, lon0, lat0, radius_km, core_km = ARGS[1], parse.(Float64, ARGS[2:5])...
report = length(ARGS) >= 6 ? ARGS[6] : nothing
const GRID = "data/mesh_mask_MED12_v75_full.nc"

g = read_grid(GRID; grid_type = "curvilinear")
e3t, e3u, e3v = read_vertical_scale_factors(GRID)
zero3 = ConstantRecords(zeros(g.nx, g.ny, g.nz), [0.0])
vel = NemoFluxVelocity(g, zero3, zero3, zero3; e3t, e3u, e3v)
ensure_window!(vel, 0.0, 0.0)
V = vel.volume.data[:, :, :, 1]
nwet = round.(Int, vel.nwet.data[:, :, 1, 1])
R = g.earth_radius_m
mask = g.tmask[:, :, 1]
dcoast = coast_distance(mask)
hclass = [mask[i, j] == 0 ? 0 : min(dcoast[i, j], 5) for i in 1:g.nx, j in 1:g.ny]
core = [great_circle_distance(R, lon0, lat0, g.lon.t[i, j], g.lat.t[i, j]) <= 1e3 * core_km
        for i in 1:g.nx, j in 1:g.ny]
vclass(i, j, k) = k == nwet[i, j] ? 3 : k == 1 ? 1 : 2           # top, interior, bottom
classes = [core[i, j] && hclass[i, j] > 0 && k <= nwet[i, j] ? (hclass[i, j] - 1) * 3 + vclass(i, j, k) : 0
           for i in 1:g.nx, j in 1:g.ny, k in 1:g.nz]

out = IOBuffer()
say(args...) = (print(out, args..., "\n"); println(args...))
ds = NCDataset(traj)
lon, lat, depth, time = (ds[v].var[:, :] for v in ("lon", "lat", "depth", "time"))
status = ds["status"].var[:]
close(ds)
nobs, np = size(lon)
say("# Uniformity: ", basename(traj))
say()
say("Centre ($(lon0)°, $(lat0)°), seeded radius $radius_km km, core $core_km km; $np particles; ",
    count(core .& (mask .== 1)), " core columns (", count(core .& (hclass .== 1)), " at the coast).")
say()

cells = Matrix{NTuple{3, Int}}(undef, nobs, np)
kappa = Matrix{Float64}(undef, nobs, np)
for k in 1:nobs
    Threads.@threads for p in 1:np
        i, j, l, κ = particle_cell(g, vel, lon[k, p], lat[k, p], depth[k, p])
        cells[k, p] = (i, j, l)
        kappa[k, p] = κ
    end
end

rho0 = 0.0
names = ["coast 1", "coast 2", "coast 3", "coast 4", "coast ≥5"]
say("| day | ", join(names, " | "), " | top cell | interior | bottom cell | all core | dispersion | at surface | max displacement in core (km) |")
say("|---|", repeat("---|", 12))
t0 = first(filter(isfinite, time[1, :]))
for k in 1:nobs
    t = first(filter(isfinite, time[k, :]))
    n = zeros(Int, g.nx, g.ny, g.nz)
    dmax = 0.0
    for p in 1:np
        i, j, l = cells[k, p]
        i == 0 && continue
        n[i, j, l] += 1
        if core[i, j]
            dmax = max(dmax, great_circle_distance(R, lon[1, p], lat[1, p], lon[k, p], lat[k, p]))
        end
    end
    if k == 1
        global rho0 = sum(n[classes .> 0]) / sum(V[classes .> 0])
    end
    st = uniformity_stats(n, V, rho0, classes, 15)
    combine(ids) = (s = Enoch.UniformityStats();
                  for c in ids; for f in (:n, :expected, :sq, :lambda_disp)
                      setfield!(s, f, getfield(s, f) + getfield(st[c], f)); end; s.cells += st[c].cells; end; s)
    fmt(s) = (r = density_ratio(s); @sprintf("%.3f ± %.3f", r...))
    hcols = [fmt(combine((h - 1) * 3 .+ (1:3))) for h in 1:5]
    vcols = [fmt(combine([(5 - 1) * 3 + v])) for v in 1:3]                 # away from the coast
    tot = combine(1:15)
    surf = count(x -> isfinite(x) && x <= 1e-9, kappa[k, :]) / np
    say("| ", round((t - t0) / 86400; digits = 2), " | ", join(hcols, " | "), " | ", join(vcols, " | "), " | ",
        fmt(tot), " | ", @sprintf("%.3f", dispersion(tot)), " | ", @sprintf("%.2e", surf), " | ",
        round(dmax / 1e3; digits = 1), " |")
end
say()
say("Margin: ", radius_km - core_km, " km (the largest displacement in the core must stay below it).")
say()

days = (first(filter(isfinite, time[end, :])) - t0) / 86400
say("## Losses after ", round(days; digits = 2), " days, by distance to the coast of the release cell")
say()
say("| release cell | particles | lost coast | lost bottom | lost open boundary | lost coast per day |")
say("|---|---|---|---|---|---|")
for h in 1:5
    sel = [cells[1, p][1] > 0 && hclass[cells[1, p][1], cells[1, p][2]] == h for p in 1:np]
    m = count(sel)
    m == 0 && continue
    lc, lb, lo = (count(sel .& (status .== s)) for s in (LOST_COAST, LOST_BOTTOM, LOST_OPEN_BOUNDARY))
    say("| ", names[h], " | ", m, " | ", @sprintf("%.2e", lc / m), " | ", @sprintf("%.2e", lb / m), " | ",
        @sprintf("%.2e", lo / m), " | ", @sprintf("%.2e", lc / m / days), " |")
end
report === nothing || write(report, take!(out))
