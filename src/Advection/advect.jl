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
            boundaries = BoundaryConditions(), diffusion = nothing, callback = nothing)

Advect `particles` in place. `diffusion` is `nothing` or a `RandomWalk`
(sub-grid diffusion applied after each deterministic step, src/Advection/diffusion.jl). `velocity` is a `GriddedVelocity` or an
`AnalyticVelocity`; `grid` is used for boundary conditions and the sphere
radius. `callback(particles, t, n)` is called at the start (n = 0, after the
releases at the start time) and after each step n (time t).
Returns `particles`.
"""
function advect!(particles::Particles, velocity, grid::CGrid;
                 timestep_s, duration_s, start_time_s = 0.0, timestepper = "rk4",
                 direction = "forward", mode = "3d", boundaries = BoundaryConditions(),
                 diffusion = nothing, callback = nothing)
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
    ensure_window!(velocity, t_start, t_start + (nsteps > 0 ? dt : 0.0))
    release!(particles, grid, velocity, t_start, dt)
    callback === nothing || callback(particles, t_start, 0)
    time_loop() = run_steps!(stepper, particles, velocity, grid, boundaries, diffusion, three_d,
                             t_start, dt, nsteps, callback)
    # With background reading, the time loop runs in a task of the default
    # thread pool, so that the interactive thread (where the calling task
    # usually runs) is free for the reading tasks.
    any(w -> w.prefetch, windows(velocity)) ? run_on_default_pool(time_loop) : time_loop()
    return particles
end

function run_steps!(stepper, particles, velocity, grid, boundaries, diffusion, three_d,
                    t_start, dt, nsteps, callback)
    for n in 0:nsteps-1
        t = t_start + n * dt
        ensure_window!(velocity, t, t + dt)
        # Background reading (windows with prefetch): next record of the run.
        n + 1 < nsteps && prefetch!(velocity, t + dt, t_start + nsteps * dt)
        t_next = t_start + (n + 1) * dt
        step_particles!(stepper, particles, velocity, grid, boundaries, diffusion, three_d,
                        n + 1, t, dt, t_next)
        # Particles released at t_next appear at their initial position in
        # the output at t_next, and move from the next step on.
        release!(particles, grid, velocity, t_next, dt)
        callback === nothing || callback(particles, t_next, n + 1)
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

function release!(p::Particles, grid, velocity, t, dt)
    tol = release_tolerance(dt)
    for i in eachindex(p.id)
        p.status[i] == NOT_RELEASED || continue
        reached = dt > 0 ? p.release_time[i] <= t + tol : p.release_time[i] >= t - tol
        reached || continue
        p.x[i], p.y[i] = grid_state(grid, p.lon[i], p.lat[i])
        status = classify_state(grid, p.x[i], p.y[i], p.depth[i])
        p.zs[i] = status == ACTIVE ? vertical_state(grid, velocity, p.x[i], p.y[i], p.depth[i], t) : NaN
        p.status[i] = status
        status == ACTIVE || (p.time_lost[i] = t)
    end
end

# `step` is the index of the step (1-based, used as random-number counter);
# `t_next` (= t + dt computed from the clock) is the recorded loss time.
function step_particles!(stepper, p::Particles, velocity, grid, bc, diffusion, three_d,
                         step, t, dt, t_next)
    f(x, τ) = state_tendency(grid, velocity, three_d, x[1], x[2], x[3], τ)
    Threads.@threads for i in eachindex(p.id)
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
    end
    return p
end
