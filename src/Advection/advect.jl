# Advection driver: synchronous fixed time steps for all particles.
#
# Clock: t_n = start_time + n dt_signed, n = 0..N, with dt_signed = +dt
# (forward) or -dt (backward), N = duration / dt (must be an integer).
# Particles whose release time equals t_n become active at t_n, before the
# output callback at t_n, and move from step n + 1 on. Their initial position
# is classified first: a particle released on land or outside the domain is
# lost immediately.
# Release times must lie on the clock t_n; releases before the start of the
# run (in the run direction) are rejected.

"""
    advect!(particles, velocity, grid; timestep_s, duration_s, start_time_s = 0,
            timestepper = "rk4", direction = "forward", mode = "3d",
            boundaries = BoundaryConditions(), diffusion = nothing, callback = nothing,
            device = nothing, sync_every = 1)

Advect `particles` in place. `diffusion` is `nothing` or a `RandomWalk`
(sub-grid diffusion applied after each deterministic step, src/Advection/diffusion.jl). `velocity` is a `GriddedVelocity` or an
`AnalyticVelocity`; `grid` is used for boundary conditions and the sphere
radius. `callback(particles, t, n)` is called at the start (n = 0, after the
releases at the start time) and after each step n (time t).
`device`: `nothing` (CPU, threads) or a device (src/Architectures/devices.jl);
on a device, `particles` is updated from the device only at steps n
multiple of `sync_every` and at the end, so the callback sees current
particles only at those steps.
Returns `particles`.
"""
function advect!(particles::Particles, velocity, grid::CGrid;
                 timestep_s, duration_s, start_time_s = 0.0, timestepper = "rk4",
                 direction = "forward", mode = "3d", boundaries = BoundaryConditions(),
                 diffusion = nothing, callback = nothing, device = nothing, sync_every = 1)
    timestep_s > 0 || throw(ArgumentError("timestep_s must be positive"))
    grid isa CurvilinearCGrid && !(velocity isa GriddedVelocity) &&
        throw(ArgumentError("curvilinear grids need a GriddedVelocity (analytic velocities are lon-lat)"))
    grid isa CrocoGrid && !(velocity isa CrocoVelocity) &&
        throw(ArgumentError("CROCO grids need a CrocoVelocity"))
    duration_s >= 0 || throw(ArgumentError("duration_s must be ≥ 0"))
    timestepper in TIMESTEPPERS ||
        throw(ArgumentError("unknown time stepper '$timestepper' (available: $TIMESTEPPERS)"))
    direction in ("forward", "backward") ||
        throw(ArgumentError("direction must be \"forward\" or \"backward\""))
    mode in ("3d", "2d") || throw(ArgumentError("mode must be \"3d\" or \"2d\""))
    mode == "2d" && uses_vertical_diffusion(diffusion) &&
        throw(ArgumentError("vertical diffusion (Kv > 0) is not allowed in 2d mode"))
    sync_every >= 1 || throw(ArgumentError("sync_every must be ≥ 1"))

    nsteps = round(Int, duration_s / timestep_s)
    abs(nsteps * timestep_s - duration_s) <= 1e-9 * max(duration_s, timestep_s) ||
        throw(ArgumentError("duration_s = $duration_s is not a multiple of timestep_s = $timestep_s"))
    dt = direction == "forward" ? Float64(timestep_s) : -Float64(timestep_s)
    t_start = Float64(start_time_s)
    t_end = t_start + nsteps * dt
    covers_time(velocity, t_start) && covers_time(velocity, t_end) ||
        throw(ArgumentError("run interval [$(min(t_start, t_end)), $(max(t_start, t_end))] s " *
                            "not covered by the velocity records"))
    check_release_times(particles, t_start, dt, nsteps)

    boundaries = resolve_surface(boundaries, uses_vertical_diffusion(diffusion))
    stepper = Val(Symbol(timestepper))
    three_d = mode == "3d"
    run = (; stepper, boundaries, diffusion, three_d, t_start, dt, nsteps, callback, sync_every)
    time_loop() = device === nothing ? run_cpu!(particles, velocity, grid, run) :
                                       run_device!(device, particles, velocity, grid, run)
    # With background reading, the time loop runs in a task of the default
    # thread pool, so that the interactive thread (where the calling task
    # usually runs) is free for the reading tasks.
    any(w -> w.prefetch, windows(velocity)) ? run_on_default_pool(time_loop) : time_loop()
    return particles
end

release_tolerance(dt) = 1e-6 * abs(dt)

function check_release_times(p::Particles, t_start, dt, nsteps)
    for i in eachindex(p.id)
        p.status[i] == NOT_RELEASED || continue
        steps = (p.release_time[i] - t_start) / dt        # ≥ 0 in the run direction
        steps < -release_tolerance(dt) / abs(dt) &&
            throw(ArgumentError("particle $(p.id[i]): release time $(p.release_time[i]) s " *
                                "precedes the start of the run ($t_start s)"))
        steps > nsteps && continue                         # released after the end: stays NOT_RELEASED
        abs(steps - round(steps)) * abs(dt) <= release_tolerance(dt) ||
            throw(ArgumentError("particle $(p.id[i]): release time $(p.release_time[i]) s " *
                                "is not on the time-step clock"))
    end
end

# ---------------------------------------------------------------------------
# Per-particle operations, shared by the CPU loops and the device kernels.
# `p` is a Particles (CPU) or a named tuple of device arrays with the same
# field names.

"""Release particle i if the clock (time t, signed step dt) has reached its release time."""
@inline function release_particle!(p, i, grid, velocity, t, dt)
    @inbounds begin
        p.status[i] == NOT_RELEASED || return nothing
        tol = release_tolerance(dt)
        reached = dt > 0 ? p.release_time[i] <= t + tol : p.release_time[i] >= t - tol
        reached || return nothing
        x, y = grid_state(grid, p.lon[i], p.lat[i])
        p.x[i], p.y[i] = x, y
        status = classify_state(grid, x, y, p.depth[i])
        p.zs[i] = status == ACTIVE ? vertical_state(grid, velocity, x, y, p.depth[i], t) : NaN
        p.status[i] = status
        status == ACTIVE || (p.time_lost[i] = t)
    end
    return nothing
end

"""
    StateTendency(grid, velocity, three_d)

Right-hand side f(x, t) of dx/dt = f(x, t) for the time steppers.
"""
struct StateTendency{G, V}
    grid :: G
    velocity :: V
    three_d :: Bool
end

@inline (f::StateTendency)(x, τ) = state_tendency(f.grid, f.velocity, f.three_d, x[1], x[2], x[3], τ)

# One time step of particle i. `step` is the index of the step (1-based, used
# as random-number counter); `t_next` (= t + dt computed from the clock) is
# the recorded loss time.
@inline function step_particle!(p, i, stepper, velocity, grid, bc, diffusion, three_d,
                                step, t, dt, t_next)
    f = StateTendency(grid, velocity, three_d)
    @inbounds if p.status[i] == ACTIVE
        x = advance(stepper, f, (p.x[i], p.y[i], p.zs[i]), t, dt)
        # Vertical boundaries and diffusion act on the physical depth.
        depth = three_d ? physical_depth(grid, velocity, x[1], x[2], x[3], t_next) : p.depth[i]
        x = diffuse(diffusion, grid, (x[1], x[2], depth), p.id[i], step, t_next, dt)
        surface = surface_depth(grid, velocity, x[1], x[2], t_next)
        depth = apply_bottom(bc, grid, x[1], x[2], apply_surface(bc, x[3], surface))
        status = classify_state(grid, x[1], x[2], depth)
        p.x[i], p.y[i], p.depth[i] = x[1], x[2], depth
        p.zs[i] = status == ACTIVE ? vertical_state(grid, velocity, x[1], x[2], depth, t_next) : p.zs[i]
        p.lon[i], p.lat[i] = grid_lonlat(grid, x[1], x[2])
        if status != ACTIVE
            p.status[i] = status
            p.time_lost[i] = t_next
        end
    end
    return nothing
end

# Kernel bodies: index first (calling convention of `launch!`).
step_kernel!(i, p, stepper, velocity, grid, bc, diffusion, three_d, step, t, dt, t_next) =
    step_particle!(p, i, stepper, velocity, grid, bc, diffusion, three_d, step, t, dt, t_next)
release_kernel!(i, p, grid, velocity, t, dt) = release_particle!(p, i, grid, velocity, t, dt)

# ---------------------------------------------------------------------------
# CPU time loop (threads)
#
# Clock: see the top of the file. Particles released at t_next appear at
# their initial position in the output at t_next, and move from the next
# step on.

function release!(p::Particles, grid, velocity, t, dt)
    for i in eachindex(p.id)
        release_particle!(p, i, grid, velocity, t, dt)
    end
    return p
end

function step_particles!(stepper, p::Particles, velocity, grid, bc, diffusion, three_d,
                         step, t, dt, t_next)
    Threads.@threads for i in eachindex(p.id)
        step_particle!(p, i, stepper, velocity, grid, bc, diffusion, three_d, step, t, dt, t_next)
    end
    return p
end

function run_cpu!(particles, velocity, grid, r)
    t_start, dt, nsteps, callback = r.t_start, r.dt, r.nsteps, r.callback
    ensure_window!(velocity, t_start, t_start + (nsteps > 0 ? dt : 0.0))
    release!(particles, grid, velocity, t_start, dt)
    callback === nothing || callback(particles, t_start, 0)
    for n in 0:nsteps-1
        t = t_start + n * dt
        ensure_window!(velocity, t, t + dt)
        # Background reading (windows with prefetch): next record of the run.
        n + 1 < nsteps && prefetch!(velocity, t + dt, t_start + nsteps * dt)
        t_next = t_start + (n + 1) * dt
        step_particles!(r.stepper, particles, velocity, grid, r.boundaries, r.diffusion, r.three_d,
                        n + 1, t, dt, t_next)
        release!(particles, grid, velocity, t_next, dt)
        callback === nothing || callback(particles, t_next, n + 1)
    end
    return particles
end

# ---------------------------------------------------------------------------
# Device time loop (same sequence of operations as run_cpu!)

function run_device!(device, particles, velocity, grid, r)
    t_start, dt, nsteps, callback = r.t_start, r.dt, r.nsteps, r.callback
    dgrid = device_grid(device, grid)
    attach_device!(velocity, device)
    dp = device_particles(device, particles)
    n = length(particles)
    ensure_window!(velocity, t_start, t_start + (nsteps > 0 ? dt : 0.0))
    launch!(device, release_kernel!, n, dp, dgrid, kernel_velocity(velocity, dgrid), t_start, dt)
    synchronize(device)
    copy_to_host!(particles, dp)
    callback === nothing || callback(particles, t_start, 0)
    for k in 0:nsteps-1
        t = t_start + k * dt
        ensure_window!(velocity, t, t + dt)
        k + 1 < nsteps && prefetch!(velocity, t + dt, t_start + nsteps * dt)
        t_next = t_start + (k + 1) * dt
        kv = kernel_velocity(velocity, dgrid)
        launch!(device, step_kernel!, n, dp, r.stepper, kv, dgrid, r.boundaries, r.diffusion,
                r.three_d, k + 1, t, dt, t_next)
        launch!(device, release_kernel!, n, dp, dgrid, kv, t_next, dt)
        synchronize(device)
        ((k + 1) % r.sync_every == 0 || k + 1 == nsteps) && copy_to_host!(particles, dp)
        callback === nothing || callback(particles, t_next, k + 1)
    end
    return particles
end

"""Run `f()` in a task of the default thread pool and return its result (errors rethrown as such)."""
function run_on_default_pool(f)
    task = Threads.@spawn :default f()
    try
        return fetch(task)
    catch e
        e isa TaskFailedException ? throw(e.task.exception) : rethrow()
    end
end
