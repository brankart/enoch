# Reading the model grid from a NEMO-like mesh_mask file.
#
# grid_type "regular_lonlat": the T-point longitudes must depend on i only and
# latitudes on j only, with uniform spacings (checked, tolerance 1e-6 deg),
# and the U/V points must be offset by half a cell (NEMO staggering).
# Vertical: gdept_1d, gdepw_1d, e3t_1d (full-cell z-levels); the bottom face
# is gdepw_1d[nz] + e3t_1d[nz]. Mask: tmask. The sphere radius is not stored
# in NEMO files and is a user parameter.
# Curvilinear NEMO grids (ORCA, rotated) need another grid type (later step).

const GRID_TOLERANCE_DEG = 1e-6

"""
    read_grid(path; grid_type = "regular_lonlat", earth_radius_m = DEFAULT_EARTH_RADIUS_M)
"""
function read_grid(path; grid_type = "regular_lonlat", earth_radius_m = DEFAULT_EARTH_RADIUS_M)
    grid_type == "regular_lonlat" ||
        throw(ArgumentError("unsupported grid type '$grid_type' (available: regular_lonlat)"))
    isfile(path) || throw(ArgumentError("grid file not found: $path"))
    NCDataset(path) do ds
        for name in ("glamt", "gphit", "glamu", "gphiv", "gdept_1d", "gdepw_1d", "e3t_1d", "tmask")
            haskey(ds, name) || throw(ArgumentError("$path: variable '$name' not found"))
        end
        glamt = Float64.(ds["glamt"].var[:, :, 1])
        gphit = Float64.(ds["gphit"].var[:, :, 1])
        nx, ny = size(glamt)
        lons, lats = glamt[:, 1], gphit[1, :]
        tol = GRID_TOLERANCE_DEG
        maximum(abs, glamt .- lons) <= tol && maximum(abs, gphit .- permutedims(lats)) <= tol ||
            throw(ArgumentError("$path: grid is not a regular lon-lat grid (glamt/gphit vary along j/i)"))
        dlon, dlat = (lons[end] - lons[1]) / (nx - 1), (lats[end] - lats[1]) / (ny - 1)
        maximum(abs, diff(lons) .- dlon) <= tol && maximum(abs, diff(lats) .- dlat) <= tol ||
            throw(ArgumentError("$path: grid spacing is not uniform"))
        maximum(abs, ds["glamu"].var[:, 1, 1] .- (lons .+ dlon / 2)) <= tol &&
            maximum(abs, ds["gphiv"].var[1, :, 1] .- (lats .+ dlat / 2)) <= tol ||
            throw(ArgumentError("$path: U/V points are not offset by half a cell (NEMO C-grid)"))
        -90 < lats[1] && lats[end] + dlat / 2 < 90 ||
            throw(ArgumentError("$path: grid points must stay strictly between the poles"))

        depth_t = Float64.(ds["gdept_1d"].var[:, 1])
        depth_w = Float64.(ds["gdepw_1d"].var[:, 1])
        e3t = Float64.(ds["e3t_1d"].var[:, 1])
        nz = length(depth_t)
        depth_w[1] == 0 && issorted(depth_w; lt = <=) && all(e3t .> 0) ||
            throw(ArgumentError("$path: invalid vertical levels"))
        tmask = Int8.(ds["tmask"].var[:, :, :, 1])
        size(tmask) == (nx, ny, nz) || throw(ArgumentError("$path: tmask size mismatch"))
        return RegularLonLatCGrid(nx, ny, nz, lons[1], lats[1], dlon, dlat, depth_t, depth_w,
                                  depth_w[end] + e3t[end], Float64(earth_radius_m), false, tmask)
    end
end
