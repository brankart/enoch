# Device code path (src/Architectures/devices.jl): the reference SerialDevice
# runs the per-particle kernels on CPU arrays; its results must be
# bit-identical to the threaded CPU code.
using Enoch: SerialDevice, device_grid, device_from_name, map_arrays, WindowView, time_weights,
             FieldWindow, ArrayRecords, ConstantRecords, GriddedVelocity, CrocoVelocity, CrocoGrid,
             RegularLonLatCGrid, RotatedFrame, rotated_lonlat_cgrid, Particles, advect!,
             BoundaryConditions, RandomWalk, AxisymmetricVortex, GaussianVortex, vortex_field,
             ensure_window!, attach_device!, kernel_view, prefetch!, ACTIVE

const PARTICLE_STATE_FIELDS = (:lon, :lat, :depth, :x, :y, :zs, :status, :time_lost)

function same_particles(a, b)
    return all(k -> isequal(getfield(a, k), getfield(b, k)), PARTICLE_STATE_FIELDS)
end

# Cloud of n particles around (lon0, lat0), deterministic, with staggered releases.
function cloud(n, lon0, lat0, spread, depth; dt = 1800.0, nrelease = 3)
    lon = [lon0 + spread * sin(1.3k) for k in 1:n]
    lat = [lat0 + spread * cos(0.7k) for k in 1:n]
    dep = [depth * (0.5 + 0.5 * abs(sin(0.9k))) for k in 1:n]
    rel = [dt * mod(k, nrelease) for k in 1:n]
    return () -> Particles(lon, lat, dep; release_time = rel)
end

# Advect copies on the CPU and on the SerialDevice; compare the final
# particles and the states seen by the callback at synchronised steps.
function compare_devices(newp, make_velocity, g; sync_every = 4, kw...)
    seen = Dict{Symbol, Vector{Any}}()
    results = map((:cpu, :serial)) do name
        p = newp()
        log = Any[]
        cb = (q, t, n) -> n % sync_every == 0 && push!(log, (n, t, copy(q.lon), copy(q.status)))
        advect!(p, make_velocity(), g; kw..., callback = cb, sync_every,
                device = name == :cpu ? nothing : SerialDevice())
        seen[name] = log
        p
    end
    return same_particles(results...), isequal(seen[:cpu], seen[:serial]), results[1]
end

@testset "devices" begin
    @testset "device copies and window views" begin
        g = RegularLonLatCGrid(; lon_min_deg = 0.0, lon_max_deg = 2.0, lat_min_deg = 40.0,
                                 lat_max_deg = 42.0, dlon_deg = 0.5, dlat_deg = 0.5, nz = 3,
                                 depth_max_m = 30.0)
        d = device_grid(SerialDevice(), g)
        @test typeof(d) == typeof(g) && d.tmask == g.tmask && d.tmask !== g.tmask
        @test map_arrays(identity, (a = [1.0], b = 2, c = nothing)) == (a = [1.0], b = 2, c = nothing)
        @test isbits(BoundaryConditions(; surface = "reflect", bottom = "reflect"))

        times = [0.0, 10.0, 20.0, 30.0]
        data = reshape(collect(1.0:5 * 5 * 3 * 4), 5, 5, 3, 4)
        w = FieldWindow(ArrayRecords(data[:, :, :, 1:4], times); nslots = 3)
        attach_device!(w, SerialDevice())
        for (ta, tb) in ((0.0, 5.0), (12.0, 18.0), (25.0, 30.0), (15.0, 8.0))
            ensure_window!(w, ta, tb)
            v = kernel_view(w)
            @test v.data == w.data                  # mirror follows the loads
            for t in range(min(ta, tb), max(ta, tb); length = 5)
                @test time_weights(v, t) == time_weights(w, t)
            end
        end
        ensure_window!(w, 25.0, 30.0)               # records 3, 4 (record 1 evicted)
        @test !(1 in w.slot_record)
        @test isnan(time_weights(kernel_view(w), 1.0)[3])   # record 1 not loaded: NaN weight
        steady = FieldWindow(ConstantRecords(ones(5, 5, 3), [0.0]))
        attach_device!(steady, SerialDevice()); ensure_window!(steady, 0.0, 1e9)
        @test time_weights(kernel_view(steady), 123.0) == (1, 1, 0.0)

        @test device_from_name("cpu") === nothing && device_from_name("serial") == SerialDevice()
        @test_throws ArgumentError device_from_name("tpu")
        # GPU packages are not installed in the test environment.
        @test_throws ArgumentError device_from_name("cuda")
    end

    vortex = AxisymmetricVortex(; center_lon_deg = 0.0, center_lat_deg = 45.0,
                                  profile = GaussianVortex(1.0, 1.0))

    @testset "regular grid: diffusion, releases, losses, both directions" begin
        g = RegularLonLatCGrid(; lon_min_deg = -3.0, lon_max_deg = 3.0, lat_min_deg = 42.0,
                                 lat_max_deg = 48.0, dlon_deg = 0.1, dlat_deg = 0.1, nz = 4,
                                 depth_max_m = 100.0)
        times = [0.0, 43200.0, 86400.0]
        uvw(v) = cat((s * vortex_field(vortex, g, v) for s in (1.0, 1.3, 0.8))...; dims = 4)
        u, v = uvw(:u), uvw(:v)
        w = 1e-4 .* ones(size(u))                    # upwelling: some particles reach the surface
        for eltype in (Float64, Float32), prefetch in (false, true)
            mk() = GriddedVelocity(g, ArrayRecords(u, times), ArrayRecords(v, times), ArrayRecords(w, times);
                                   nslots = 3 + prefetch, eltype, prefetch)
            rw = RandomWalk(; kh_m2_s = 50.0, kv_m2_s = 1e-3, seed = 3, member = 1, label = "A")
            same, seen, p = compare_devices(cloud(300, 2.0, 45.0, 0.9, 60.0), mk, g;
                                            timestep_s = 1800.0, duration_s = 86400.0, diffusion = rw,
                                            boundaries = BoundaryConditions(; bottom = "reflect"))
            @test same && seen
            @test count(==(ACTIVE), p.status) < 300            # losses at the land border
        end
        mkb() = GriddedVelocity(g, ArrayRecords(u, times), ArrayRecords(v, times), ArrayRecords(w, times))
        same, seen, _ = compare_devices(cloud(200, 0.5, 45.5, 0.5, 20.0; nrelease = 1), mkb, g;
                                        timestep_s = 1800.0, duration_s = 43200.0, start_time_s = 86400.0,
                                        direction = "backward", timestepper = "rk2", mode = "2d",
                                        sync_every = 1)
        @test same && seen
    end

    @testset "curvilinear (rotated) grid" begin
        F = RotatedFrame(0.0, 45.0, 30.0)
        r = RegularLonLatCGrid(; lon_min_deg = -4.0, lon_max_deg = 4.0, lat_min_deg = -4.0,
                                 lat_max_deg = 4.0, dlon_deg = 0.2, dlat_deg = 0.2, nz = 2,
                                 depth_max_m = 100.0)
        g = rotated_lonlat_cgrid(F; lon_min_deg = -4.0, lon_max_deg = 4.0, lat_min_deg = -4.0,
                                 lat_max_deg = 4.0, dlon_deg = 0.2, dlat_deg = 0.2, nz = 2,
                                 depth_max_m = 100.0)
        src(v) = ConstantRecords(vortex_field(vortex, g, v, (F, r)), [0.0])
        mk() = GriddedVelocity(g, src(:u), src(:v), src(:w))
        same, seen, _ = compare_devices(cloud(200, 0.0, 46.0, 1.0, 30.0), mk, g;
                                        timestep_s = 1800.0, duration_s = 86400.0,
                                        diffusion = RandomWalk(; kh_m2_s = 20.0, seed = 1))
        @test same && seen
    end

    @testset "CROCO grid: s-coordinates, free surface" begin
        N = 10
        s_w = collect(range(-1.0, 0.0; length = N + 1))
        s_r = 0.5 .* (s_w[1:end-1] .+ s_w[2:end])
        C(s) = -(-s)^1.5
        c = rotated_lonlat_cgrid(RotatedFrame(0.0, 45.0, 20.0); lon_min_deg = -3.0, lon_max_deg = 3.0,
                                 lat_min_deg = -3.0, lat_max_deg = 3.0, dlon_deg = 0.25,
                                 dlat_deg = 0.25, nz = 1, depth_max_m = 1.0)
        nx, ny = c.nx, c.ny
        h = [200.0 + 800.0 * (i - 1) / (nx - 1) for i in 1:nx, j in 1:ny]
        mask = ones(nx, ny); mask[1:3, 1:4] .= 0                    # a small island in a corner
        g = CrocoGrid(; lon_rho = c.lon.t, lat_rho = c.lat.t, pm = 1 ./ c.e1.t, pn = 1 ./ c.e2.t,
                        mask_rho = mask, h, hc = 50.0, vtransform = 2, s_w, cs_w = C.(s_w),
                        s_r, cs_r = C.(s_r))
        times = [0.0, 43200.0, 86400.0]
        field(nx_, ny_, nz_, f) = ArrayRecords(cat((f(k) .* ones(nx_, ny_, nz_) .*
                                                    [sin(0.3i + 0.2j) for i in 1:nx_, j in 1:ny_]
                                                    for k in 1:3)...; dims = 4), times)
        mk() = CrocoVelocity(g, field(nx - 1, ny, N, k -> -0.2k), field(nx, ny - 1, N, k -> 0.15),
                             field(nx, ny, N + 1, k -> 1e-4 * (2 - k)), field(nx, ny, 1, k -> 0.3k))
        same, seen, p = compare_devices(cloud(300, 0.0, 45.0, 2.0, 50.0), mk, g;
                                        timestep_s = 1800.0, duration_s = 86400.0,
                                        diffusion = RandomWalk(; kh_m2_s = 10.0, kv_m2_s = 1e-4, seed = 2),
                                        boundaries = BoundaryConditions(; surface = "reflect", bottom = "reflect"))
        @test same && seen
        @test count(==(ACTIVE), p.status) > 0
    end
end
