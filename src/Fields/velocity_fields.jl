# Velocity providers used by the advection.
#
# Components: u eastward, v northward [m s-1] and w vertical [m s-1],
# positive UPWARD (NEMO convention), while depth is positive downward.
# Every provider implements
#   ensure_window!(velocity, ta, tb)     prepare the time interval [ta, tb]
#   velocity_at(velocity, lon, lat, depth, t) -> (u, v, w)
# (velocity_at for gridded fields is in src/Interpolation/).

"""
    GriddedVelocity(grid, u_source, v_source, w_source; nslots = 3,
                    interpolation = "linear")

Velocity given on the C-grid `grid`: u at U points, v at V points, both on T
levels; w at W levels (top faces of cells), with w = 0 assumed at the bottom
face of the last level (`grid.depth_bottom_m`). `interpolation` names the
spatial interpolation scheme (see `interpolation_scheme`).
"""
struct GriddedVelocity{G, U, V, W, I}
    grid :: G
    u :: U
    v :: V
    w :: W
    scheme :: I
end

function GriddedVelocity(grid::RegularLonLatCGrid, u_source::AbstractRecordSource,
                         v_source::AbstractRecordSource, w_source::AbstractRecordSource;
                         nslots = 3, interpolation = "linear")
    expected = (grid.nx, grid.ny, grid.nz)
    for (name, s) in (("u", u_source), ("v", v_source), ("w", w_source))
        record_size(s) == expected ||
            throw(DimensionMismatch("$name records have size $(record_size(s)), grid is $expected"))
    end
    return GriddedVelocity(grid, FieldWindow(u_source; nslots), FieldWindow(v_source; nslots),
                           FieldWindow(w_source; nslots), interpolation_scheme(interpolation))
end

function ensure_window!(vel::GriddedVelocity, ta, tb)
    ensure_window!(vel.u, ta, tb)
    ensure_window!(vel.v, ta, tb)
    ensure_window!(vel.w, ta, tb)
    return vel
end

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
covers_time(vel::AnalyticVelocity, t) = true
@inline velocity_at(vel::AnalyticVelocity, lon, lat, depth, t) = vel.f(lon, lat, depth, t)
