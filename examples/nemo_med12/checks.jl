# Consistency checks of the curvilinear advection on the MED12 example
# (no analytic solution exists for real model output). Run from this
# directory after run.sh:   julia -t auto --project=../.. checks.jl
#
# 1. Metric and orientation: over one short Euler step at a record time, the
#    displacement (great-circle distance and direction relative to the grid
#    i-axis) must equal |(u, v)| dt and atan2(v, u), with u, v the raw NEMO
#    grid-oriented velocities interpolated at the particle (independent of
#    the index-space scaling by e1u, e2v).
# 2. Reversibility: 5 days forward then 5 days backward (RK4, no diffusion)
#    should bring particles back to their start, up to time-stepping and
#    interpolation-in-time errors; particles lost on the way are excluded.
# 3. Spread between members 001 and 002 after 5 days, and vertical motion.

using Enoch, NCDatasets, Statistics, Printf
using Enoch: read_grid, NetCDFRecords, FieldWindow, ensure_window!, interpolate_component,
             grid_lonlat, great_circle_distance, read_particle_file, Particles, advect!,
             GriddedVelocity, record_times, sphere_to_tangent, ACTIVE

const DATA = "data"
const FILES = Dict(v => joinpath(DATA, "001ENS04_5d_19790627_19790706_grid$(v)_.nc") for v in ("U", "V", "W"))

g = read_grid(joinpath(DATA, "mesh_mask_MED12_v75_full.nc"); grid_type = "curvilinear")
R = g.earth_radius_m
src = Dict(v => NetCDFRecords([FILES[uppercase(v)]], name)
           for (v, name) in (("u", "vozocrtx"), ("v", "vomecrty"), ("w", "vovecrtz")))
t0, t1 = record_times(src["u"])
velocity = GriddedVelocity(g, src["u"], src["v"], src["w"])
seed = read_particle_file("work/particles_sites.nc")

# --- 1. metric and orientation
raw = Dict(v => FieldWindow(src[v]) for v in ("u", "v"))
foreach(w -> ensure_window!(w, t0, t0), values(raw))
dt = 60.0
p = Particles(seed.lon, seed.lat, seed.depth; release_time = t0)
advect!(p, velocity, g; timestep_s = dt, duration_s = dt, start_time_s = t0, timestepper = "euler")
speed_err, angle_err = Float64[], Float64[]
for i in eachindex(p.id)
    p.status[i] == ACTIVE || continue
    ξ0, η0 = Enoch.locate(g, seed.lon[i], seed.lat[i])
    u = interpolate_component(raw["u"], g, (0.5, 0.0), g.depth_t_m, false, ξ0, η0, seed.depth[i], t0)
    v = interpolate_component(raw["v"], g, (0.0, 0.5), g.depth_t_m, false, ξ0, η0, seed.depth[i], t0)
    s = hypot(u, v)
    s > 0.02 || continue                                   # skip near-zero speeds
    d = great_circle_distance(R, seed.lon[i], seed.lat[i], p.lon[i], p.lat[i])
    push!(speed_err, d / dt / s - 1)
    # Direction of the displacement and of the grid i-axis, in the tangent plane.
    de, dn = sphere_to_tangent(seed.lon[i], seed.lat[i], p.lon[i], p.lat[i])
    ie, in_ = sphere_to_tangent(seed.lon[i], seed.lat[i], grid_lonlat(g, ξ0 + 1e-3, η0)...)
    angle = atan(dn, de) - atan(in_, ie)                   # displacement angle from the i-axis
    push!(angle_err, rad2deg(mod(angle - atan(v, u) + π, 2π) - π))
end
@printf("1. one Euler step of %g s, %d particles with |u| > 2 cm/s:\n", dt, length(speed_err))
@printf("   speed: relative error median %.2e, max %.2e\n", median(abs.(speed_err)), maximum(abs.(speed_err)))
@printf("   direction: error median %.3f deg, max %.3f deg\n", median(abs.(angle_err)), maximum(abs.(angle_err)))

# --- 2. reversibility
p = Particles(seed.lon, seed.lat, seed.depth; release_time = t0)
advect!(p, velocity, g; timestep_s = 900.0, duration_s = t1 - t0, start_time_s = t0)
fwd = (lon = copy(p.lon), lat = copy(p.lat), depth = copy(p.depth))
q = Particles(p.lon, p.lat, p.depth; release_time = t1)
q.status .= ifelse.(p.status .== ACTIVE, Enoch.NOT_RELEASED, p.status)
advect!(q, velocity, g; timestep_s = 900.0, duration_s = t1 - t0, start_time_s = t1, direction = "backward")
ok = (p.status .== ACTIVE) .& (q.status .== ACTIVE)
back = [great_circle_distance(R, q.lon[i], q.lat[i], seed.lon[i], seed.lat[i]) for i in findall(ok)]
path = [great_circle_distance(R, fwd.lon[i], fwd.lat[i], seed.lon[i], seed.lat[i]) for i in findall(ok)]
@printf("2. forward + backward 5 days (RK4, dt = 900 s), %d particles:\n", count(ok))
@printf("   net forward displacement: median %.1f km; return error: median %.2e m, 95%% %.2e m, max %.2e m\n",
        median(path) / 1e3, median(back), quantile(back, 0.95), maximum(back))
@printf("   depth return error: median %.2e m, max %.2e m\n",
        median(abs.(q.depth[ok] .- seed.depth[ok])), maximum(abs.(q.depth[ok] .- seed.depth[ok])))

# --- 3. members and vertical motion (from the trajectory files of run.sh)
m1, m2 = (NCDataset(f -> (lon = f["lon"].var[end, :], lat = f["lat"].var[end, :],
                         depth = f["depth"].var[:, :], source = f["source"].var[:]),
                    "work/output/traj_sites_m00$(m).nc") for m in 1:2)
for site in 1:3
    sel = findall((m1.source .== site) .& isfinite.(m1.lon) .& isfinite.(m2.lon))
    sep = [great_circle_distance(R, m1.lon[i], m1.lat[i], m2.lon[i], m2.lat[i]) for i in sel]
    dz = [maximum(abs, filter(isfinite, m1.depth[:, i]) .- 10.0) for i in sel]
    @printf("3. site %d: member 001 vs 002 separation after 5 days: median %.1f km, max %.1f km; |Δdepth| max along path: median %.2f m, max %.2f m\n",
            site, median(sep) / 1e3, maximum(sep) / 1e3, median(dz), maximum(dz))
end
