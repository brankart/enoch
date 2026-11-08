# Velocity providers used by the advection.
#
# Components: u, v along the grid directions i, j [m s-1] (eastward and
# northward on regular lon-lat grids) and w vertical [m s-1], positive
# UPWARD (NEMO convention), while depth is positive downward.
# Every provider implements
#   ensure_window!(velocity, ta, tb)     prepare the time interval [ta, tb]
#   velocity_at(velocity, lon, lat, depth, t) -> (u, v, w)
# (velocity_at for gridded fields is in src/Interpolation/).

"""
    GriddedVelocity(grid, u_source, v_source, w_source; nslots = 3,
                    interpolation = "linear", eltype = Float64, prefetch = false)

Velocity given on the C-grid `grid`: u at U points, v at V points, both on T
levels; w at W levels (top faces of cells), with w = 0 assumed at the bottom
face of the last level (`grid.depth_bottom_m`). `interpolation` names the
spatial interpolation scheme (see `interpolation_scheme`); `eltype` and
`prefetch`: storage type and background reading of the time windows (see
`FieldWindow`).
"""
struct GriddedVelocity{G, U, V, W, I}
    grid :: G
    u :: U
    v :: V
    w :: W
    scheme :: I
end

function GriddedVelocity(grid::CGrid, u_source::AbstractRecordSource,
                         v_source::AbstractRecordSource, w_source::AbstractRecordSource;
                         nslots = 3, interpolation = "linear", eltype = Float64, prefetch = false)
    expected = (grid.nx, grid.ny, grid.nz)
    for (name, s) in (("u", u_source), ("v", v_source), ("w", w_source))
        record_size(s) == expected ||
            throw(DimensionMismatch("$name records have size $(record_size(s)), grid is $expected"))
    end
    u_source, v_source, w_source = grid_velocity_sources(grid, u_source, v_source, w_source)
    window(s) = FieldWindow(s; nslots, eltype, prefetch)
    return GriddedVelocity(grid, window(u_source), window(v_source), window(w_source),
                           interpolation_scheme(interpolation))
end

# Regular lon-lat grids: velocities in m/s, used as read.
grid_velocity_sources(grid::RegularLonLatCGrid, u, v, w) = (u, v, w)

# Curvilinear grids: index-space velocities u·umask/e1u, v·vmask/e2v [s⁻¹];
# w·tmask [m s⁻¹] (W(k) is the top face of T cell k). Masking guarantees
# zero velocity at land points whatever the land values of the files.
function grid_velocity_sources(g::CurvilinearCGrid, u, v, w)
    nz = g.nz
    umask, vmask = point_mask(g, :u), point_mask(g, :v)
    fu = [umask[i, j, k] / g.e1.u[i, j] for i in 1:g.nx, j in 1:g.ny, k in 1:nz]
    fv = [vmask[i, j, k] / g.e2.v[i, j] for i in 1:g.nx, j in 1:g.ny, k in 1:nz]
    return ScaledRecords(u, fu), ScaledRecords(v, fv), ScaledRecords(w, Float64.(g.tmask))
end

function ensure_window!(vel::GriddedVelocity, ta, tb)
    ensure_window!(vel.u, ta, tb)
    ensure_window!(vel.v, ta, tb)
    ensure_window!(vel.w, ta, tb)
    return vel
end

windows(vel::GriddedVelocity) = (vel.u, vel.v, vel.w)

covers_time(vel::GriddedVelocity, t) =
    covers_time(vel.u, t) && covers_time(vel.v, t) && covers_time(vel.w, t)

"""
    AnalyticVelocity(f)

Velocity given by a function `f(lon, lat, depth, t) -> (u, v, w)`, defined at
all times. Used to separate time-stepping errors from interpolation errors.
"""
struct AnalyticVelocity{F}
    f :: F
end

ensure_window!(vel::AnalyticVelocity, ta, tb) = vel
windows(vel::AnalyticVelocity) = ()
covers_time(vel::AnalyticVelocity, t) = true
@inline velocity_at(vel::AnalyticVelocity, lon, lat, depth, t) = vel.f(lon, lat, depth, t)
