# Consistency checks of the CROCO advection on the SWIO example (no
# analytic solution for real model output). Run from this directory after
# run.sh:   julia -t auto --project=../.. checks.jl
#
# 1. Horizontal metric and orientation: one short Euler step reproduces the
#    speed and direction (relative to the grid ξ axis) of the raw CROCO
#    (u, v) interpolated at the particle.
# 2. Vertical: the particle vertical velocity over that step, −Δdepth/Δt
#    (from ω / (∂z/∂κ), the motion of the s-surfaces with h and ζ, and the
#    horizontal displacement across sloping s-surfaces), is compared with
#    the true vertical velocity `w` diagnosed by CROCO (independent output).
# 3. Reversibility: 4 days forward then backward (RK4, no diffusion).
# 4. Member separation, losses per site, temperature along trajectories.

using Enoch, NCDatasets, Statistics, Printf
using Enoch: read_grid, NetCDFRecords, CrocoVelocity, FieldWindow, ensure_window!,
             interpolate_component, grid_lonlat, great_circle_distance, read_particle_file,
             Particles, advect!, record_times, sphere_to_tangent, ACTIVE, NOT_RELEASED, locate,
             vertical_state, physical_depth

const FILE = "data/001swio_test_avg.nc"
g = read_grid("data/croco_grid_swio2.nc"; grid_type = "croco", vertical_file = FILE)
R = g.earth_radius_m
src(v) = NetCDFRecords([FILE], v; time_var = "time")
velocity = CrocoVelocity(g, src("u"), src("v"), src("omega"), src("zeta"))
times = record_times(src("u"))
t0 = times[4]                                         # an interior record (exact field, no time interpolation)
seed = read_particle_file("work/particles_sites.nc")

# Raw fields at t0 for independent interpolation.
raw(v, size3) = (w = FieldWindow(Enoch.PaddedRecords(src(v), size3)); ensure_window!(w, t0, t0); w)
ru, rv = raw("u", (g.nx, g.ny, g.nz)), raw("v", (g.nx, g.ny, g.nz))
rw = FieldWindow(src("w")); ensure_window!(rw, t0, t0)
ensure_window!(velocity, t0, t0 + 60.0)

# --- 1 and 2: one Euler step of 60 s
dt = 60.0
p = Particles(seed.lon, seed.lat, seed.depth; release_time = t0)
advect!(p, velocity, g; timestep_s = dt, duration_s = dt, start_time_s = t0, timestepper = "euler")
speed_err, angle_err, w_part, w_file = Float64[], Float64[], Float64[], Float64[]
for i in eachindex(p.id)
    p.status[i] == ACTIVE || continue
    ξ0, η0 = locate(g.horizontal, seed.lon[i], seed.lat[i])
    κ0 = vertical_state(g, velocity, ξ0, η0, seed.depth[i], t0)
    u = interpolate_component(ru, g, (0.5, 0.0), g.depth_t_m, false, ξ0, η0, κ0, t0)
    v = interpolate_component(rv, g, (0.0, 0.5), g.depth_t_m, false, ξ0, η0, κ0, t0)
    push!(w_part, -(p.depth[i] - seed.depth[i]) / dt)
    push!(w_file, interpolate_component(rw, g, (0.0, 0.0), g.depth_t_m, false, ξ0, η0, κ0, t0))
    s = hypot(u, v)
    s > 0.02 || continue
    push!(speed_err, great_circle_distance(R, seed.lon[i], seed.lat[i], p.lon[i], p.lat[i]) / dt / s - 1)
    de, dn = sphere_to_tangent(seed.lon[i], seed.lat[i], p.lon[i], p.lat[i])
    ie, in_ = sphere_to_tangent(seed.lon[i], seed.lat[i], grid_lonlat(g, ξ0 + 1e-3, η0)...)
    push!(angle_err, rad2deg(mod(atan(dn, de) - atan(in_, ie) - atan(v, u) + π, 2π) - π))
end
@printf("1. one Euler step of %g s, %d particles with |u| > 2 cm/s:\n", dt, length(speed_err))
@printf("   speed: relative error median %.2e, max %.2e; direction: error median %.3f deg, max %.3f deg\n",
        median(abs.(speed_err)), maximum(abs.(speed_err)), median(abs.(angle_err)), maximum(abs.(angle_err)))
@printf("2. vertical velocity of %d particles vs CROCO w: corr %.3f, rms(w) %.2e m/s, rms(diff) %.2e m/s\n",
        length(w_part), cor(w_part, w_file), sqrt(mean(w_file .^ 2)), sqrt(mean((w_part .- w_file) .^ 2)))
@printf("   regression slope %.3f\n", sum(w_part .* w_file) / sum(w_file .^ 2))

# --- 3: reversibility over 4 days
ta, tb = times[2], times[6]
p = Particles(seed.lon, seed.lat, seed.depth; release_time = ta)
advect!(p, velocity, g; timestep_s = 900.0, duration_s = tb - ta, start_time_s = ta)
q = Particles(p.lon, p.lat, max.(p.depth, 0.0); release_time = tb)
q.depth .= p.depth
q.status .= ifelse.(p.status .== ACTIVE, NOT_RELEASED, p.status)
advect!(q, velocity, g; timestep_s = 900.0, duration_s = tb - ta, start_time_s = tb, direction = "backward")
ok = (p.status .== ACTIVE) .& (q.status .== ACTIVE)
back = [great_circle_distance(R, q.lon[i], q.lat[i], seed.lon[i], seed.lat[i]) for i in findall(ok)]
path = [great_circle_distance(R, p.lon[i], p.lat[i], seed.lon[i], seed.lat[i]) for i in findall(ok)]
@printf("3. forward + backward 4 days (RK4, dt = 900 s), %d particles: net displacement median %.1f km;\n",
        count(ok), median(path) / 1e3)
@printf("   return error median %.2e m, 95%% %.2e m, max %.2e m; depth return error median %.2e m, max %.2e m\n",
        median(back), quantile(back, 0.95), maximum(back),
        median(abs.(q.depth[ok] .- seed.depth[ok])), maximum(abs.(q.depth[ok] .- seed.depth[ok])))

# --- 4: members, losses, temperature
m1, m2 = (NCDataset(f -> (lon = f["lon"].var[end, :], lat = f["lat"].var[end, :], depth = f["depth"].var[:, :],
                         temp = f["temp"].var[:, :], status = f["status"].var[:], source = f["source"].var[:]),
                    "work/output/traj_sites_m00$(m).nc") for m in 1:2)
for site in 1:3
    sel = findall((m1.source .== site) .& isfinite.(m1.lon) .& isfinite.(m2.lon))
    sep = [great_circle_distance(R, m1.lon[i], m1.lat[i], m2.lon[i], m2.lat[i]) for i in sel]
    lost = [count((m.source .== site) .& (m.status .!= ACTIVE)) for m in (m1, m2)]
    d = [extrema(filter(isfinite, m1.depth[:, i])) for i in sel]
    T = filter(isfinite, m1.temp[:, sel])
    @printf("4. site %d: separation 001 vs 002 after 9 days median %.1f km, max %.1f km; lost (001, 002) = %s;\n",
            site, median(sep) / 1e3, maximum(sep) / 1e3, lost)
    @printf("   depth range along paths (001): %.1f to %.1f m; temperature %.2f to %.2f °C\n",
            minimum(first.(d)), maximum(last.(d)), minimum(T), maximum(T))
end
