# Uniformity diagnostic and coastal losses of a uniform seeding (SWIO).
#
#   julia -t auto --project=../.. analyse.jl <trajectory file> <centre lon> <centre lat> \
#         <seeded radius km> <core radius km> [<report.md>]
#
# Definitions: src/Diagnostics/uniformity.jl. Cells of the core region
# (T points within the core radius of the centre) are grouped by distance
# to the coast (cells, Chebyshev: 1, 2, 3, 4, ≥ 5) and by layer (bottom
# ρ layer, interior, top ρ layer). For each output time: Σn / Σλ per group
# (1 if uniform; ± its Poisson standard error), index of dispersion
# (1 for Poisson), particles exactly at the surface or at the bottom
# (κ = N or 0, e.g. clamped), and the largest displacement of the
# particles found in the core (must stay below the margin = seeded radius −
# core radius). Losses by distance to the coast of the release cell.

using Enoch, NCDatasets, Printf, Statistics
using Enoch: read_grid, NetCDFRecords, FieldWindow, ensure_window!, time_weights, cell_volumes,
             particle_cell, coast_distance, uniformity_stats, density_ratio, dispersion,
             great_circle_distance, ACTIVE, LOST_COAST, LOST_BOTTOM, LOST_OPEN_BOUNDARY

traj, lon0, lat0, radius_km, core_km = ARGS[1], parse.(Float64, ARGS[2:5])...
report = length(ARGS) >= 6 ? ARGS[6] : nothing
const GRID = "data/croco_grid_swio2.nc"
const ZETA = "data/001swio_test_avg.nc"            # member 1 (the run of the trajectories)

g = read_grid(GRID; grid_type = "croco", vertical_file = ZETA)
R = g.earth_radius_m
lon_t, lat_t = Enoch.tpoint_lonlat(g)
mask = g.tmask[:, :, 1]
dcoast = coast_distance(mask)
hclass = [mask[i, j] == 0 ? 0 : min(dcoast[i, j], 5) for i in 1:g.nx, j in 1:g.ny]
core = [great_circle_distance(R, lon0, lat0, lon_t[i, j], lat_t[i, j]) <= 1e3 * core_km
        for i in 1:g.nx, j in 1:g.ny]
vclass(k) = k == 1 ? 1 : k == g.nz ? 3 : 2                     # bottom, interior, top
classes = [core[i, j] && hclass[i, j] > 0 ? (hclass[i, j] - 1) * 3 + vclass(k) : 0
           for i in 1:g.nx, j in 1:g.ny, k in 1:g.nz]
zeta = FieldWindow(NetCDFRecords([ZETA], "zeta"; time_var = "time"); nslots = 2)

out = IOBuffer()
say(args...) = (print(out, args..., "\n"); println(args...))
ds = NCDataset(traj)
lon, lat, depth, time = (ds[v].var[:, :] for v in ("lon", "lat", "depth", "time"))
status, tlost, release = ds["status"].var[:], ds["time_lost"].var[:], ds["release_time"].var[:]
close(ds)
nobs, np = size(lon)
say("# Uniformity: ", basename(traj))
say()
say("Centre ($(lon0)°, $(lat0)°), seeded radius $radius_km km, core $core_km km; $np particles; ",
    count(core), " core columns (", count(core .& (hclass .== 1)), " at the coast).")
say()

cells = Matrix{NTuple{3, Int}}(undef, nobs, np)
kappa = Matrix{Float64}(undef, nobs, np)
for k in 1:nobs
    t = first(filter(isfinite, time[k, :]))
    ensure_window!(zeta, t, t)
    Threads.@threads for p in 1:np
        i, j, l, κ = particle_cell(g, zeta, lon[k, p], lat[k, p], depth[k, p], t)
        cells[k, p] = (i, j, l)
        kappa[k, p] = κ
    end
end

rho0 = 0.0
names = ["coast 1", "coast 2", "coast 3", "coast 4", "coast ≥5"]
say("| day | ", join(names, " | "), " | bottom layer | interior | top layer | all core | dispersion | at surface | at bottom | max displacement in core (km) |")
say("|---|", repeat("---|", 13))
for k in 1:nobs
    t = first(filter(isfinite, time[k, :]))
    ensure_window!(zeta, t, t)
    s0, s1, a = time_weights(zeta, t)
    ζ = (1 - a) .* zeta.data[:, :, 1, s0] .+ a .* zeta.data[:, :, 1, s1]
    V = cell_volumes(g, ζ)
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
        global rho0 = sum(n[core, :]) / sum(V[core, :])
    end
    st = uniformity_stats(n, V, rho0, classes, 15)
    combine(ids) = (s = Enoch.UniformityStats();
                  for c in ids; for f in (:n, :expected, :sq, :lambda_disp)
                      setfield!(s, f, getfield(s, f) + getfield(st[c], f)); end; s.cells += st[c].cells; end; s)
    fmt(s) = (r = density_ratio(s); @sprintf("%.3f ± %.3f", r...))
    hcols = [fmt(combine((h - 1) * 3 .+ (1:3))) for h in 1:5]
    vcols = [fmt(combine([(5 - 1) * 3 + v])) for v in 1:3]                 # away from the coast
    tot = combine(1:15)
    surf = count(x -> isfinite(x) && x >= g.nz - 1e-9, kappa[k, :]) / np
    bot = count(x -> isfinite(x) && x <= 1e-9, kappa[k, :]) / np
    say("| ", round((t - first(filter(isfinite, time[1, :]))) / 86400; digits = 2), " | ", join(hcols, " | "), " | ",
        join(vcols, " | "), " | ", fmt(tot), " | ", @sprintf("%.3f", dispersion(tot)), " | ",
        @sprintf("%.2e", surf), " | ", @sprintf("%.2e", bot), " | ", round(dmax / 1e3; digits = 1), " |")
end
say()
say("Margin: ", radius_km - core_km, " km (the largest displacement in the core must stay below it).")
say()

# Losses by distance to the coast of the release cell (all particles of the region).
say("## Losses after ", round((first(filter(isfinite, time[end, :])) - first(filter(isfinite, time[1, :]))) / 86400; digits = 2),
    " days, by distance to the coast of the release cell")
say()
say("| release cell | particles | lost coast | lost bottom | lost open boundary | lost coast per day |")
say("|---|---|---|---|---|---|")
days = (first(filter(isfinite, time[end, :])) - first(filter(isfinite, time[1, :]))) / 86400
for h in 1:5
    sel = [cells[1, p][1] > 0 && hclass[cells[1, p][1], cells[1, p][2]] == h for p in 1:np]
    m = count(sel)
    m == 0 && continue
    lc, lb, lo = (count(sel .& (status .== s)) for s in (LOST_COAST, LOST_BOTTOM, LOST_OPEN_BOUNDARY))
    say("| ", names[h], " | ", m, " | ", @sprintf("%.2e", lc / m), " | ", @sprintf("%.2e", lb / m), " | ",
        @sprintf("%.2e", lo / m), " | ", @sprintf("%.2e", lc / m / days), " |")
end
report === nothing || write(report, take!(out))
