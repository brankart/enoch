# Reading the model grid from a NEMO-like mesh_mask file.
#
# grid_type "regular_lonlat": the T-point longitudes must depend on i only and
# latitudes on j only, with uniform spacings (checked, tolerance 1e-6 deg),
# and the U/V points must be offset by half a cell (NEMO staggering).
# Vertical: gdept_1d, gdepw_1d, e3t_1d (full-cell z-levels); the bottom face
# is gdepw_1d[nz] + e3t_1d[nz]. Mask: tmask. The sphere radius is not stored
# in NEMO files and is a user parameter.
# grid_type "curvilinear": any orthogonal NEMO grid (ORCA extractions such as
# MED12, rotated grids). Reads glam*/gphi*/e1*/e2* at T, U, V, F points,
# gdept_1d, gdepw_1d, e3t_1d, tmask, and e3t_0 when present: the bottom of
# each water column is Σ_k tmask e3t_0 (partial bottom cells); without
# e3t_0, full cells are assumed. Only the reference (1-D) levels are used for
# vertical interpolation (fixed z-levels; see docs/src/numerics.md).

const GRID_TOLERANCE_DEG = 1e-6
const GRID_TYPES = ("regular_lonlat", "curvilinear", "croco")

"""
    read_grid(path; grid_type = "regular_lonlat", earth_radius_m = DEFAULT_EARTH_RADIUS_M,
              vertical_file = "")

`vertical_file`: CROCO output file holding the s-coordinate parameters
(grid_type "croco" only).
"""
function read_grid(path; grid_type = "regular_lonlat", earth_radius_m = DEFAULT_EARTH_RADIUS_M,
                   vertical_file = "")
    grid_type in GRID_TYPES ||
        throw(ArgumentError("unsupported grid type '$grid_type' (available: $(join(GRID_TYPES, ", ")))"))
    isfile(path) || throw(ArgumentError("grid file not found: $path"))
    grid_type == "curvilinear" && return read_curvilinear_grid(path; earth_radius_m)
    grid_type == "croco" && return read_croco_grid(path, vertical_file; earth_radius_m)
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

function read_curvilinear_grid(path; earth_radius_m = DEFAULT_EARTH_RADIUS_M)
    NCDataset(path) do ds
        names = [p * x for p in ("glam", "gphi", "e1", "e2") for x in ("t", "u", "v", "f")]
        for name in [names; "gdept_1d"; "gdepw_1d"; "e3t_1d"; "tmask"]
            haskey(ds, name) || throw(ArgumentError("$path: variable '$name' not found"))
        end
        horizontal(prefix) = GridPoints(Tuple(Float64.(ds[prefix * x].var[:, :, 1])
                                              for x in ("t", "u", "v", "f")))
        tmask = Int8.(ds["tmask"].var[:, :, :, 1])
        depth_w = Float64.(ds["gdepw_1d"].var[:, 1])
        e3t_1d = Float64.(ds["e3t_1d"].var[:, 1])
        column_bottom = haskey(ds, "e3t_0") ?
            dropdims(sum(Float64.(ds["e3t_0"].var[:, :, :, 1]) .* tmask; dims = 3); dims = 3) : nothing
        return CurvilinearCGrid(; lon = horizontal("glam"), lat = horizontal("gphi"),
                                  e1 = horizontal("e1"), e2 = horizontal("e2"),
                                  depth_t_m = Float64.(ds["gdept_1d"].var[:, 1]), depth_w_m = depth_w,
                                  depth_bottom_m = depth_w[end] + e3t_1d[end], tmask,
                                  column_bottom_m = column_bottom, earth_radius_m)
    end
end

"""
    read_vertical_scale_factors(path) -> (e3t, e3u, e3v)

Vertical scale factors `e3t_0`, `e3u_0`, `e3v_0` (nx, ny, nz) [m] of a NEMO
mesh_mask (partial bottom cells), needed by the flux-preserving scheme.
"""
function read_vertical_scale_factors(path)
    NCDataset(path) do ds
        for name in ("e3t_0", "e3u_0", "e3v_0")
            haskey(ds, name) ||
                throw(ArgumentError("$path: variable '$name' not found (needed by interpolation = \"cgrid_flux\")"))
        end
        return Tuple(Float64.(ds[name].var[:, :, :, 1]) for name in ("e3t_0", "e3u_0", "e3v_0"))
    end
end

"""
    read_croco_grid(grid_file, vertical_file; earth_radius_m)

CROCO grid: lon_rho, lat_rho, pm, pn, mask_rho, h from `grid_file`;
s-coordinate (Vtransform, hc, s_rho, Cs_rho, s_w, Cs_w) from `vertical_file`
(a CROCO history/average file; Vtransform and hc as variables or global
attributes).
"""
function read_croco_grid(grid_file, vertical_file; earth_radius_m = DEFAULT_EARTH_RADIUS_M)
    isempty(vertical_file) &&
        throw(ArgumentError("grid type croco needs a file with the s-coordinate parameters (vertical_file)"))
    isfile(vertical_file) || throw(ArgumentError("vertical coordinate file not found: $vertical_file"))
    horizontal = NCDataset(grid_file) do ds
        for name in ("lon_rho", "lat_rho", "pm", "pn", "mask_rho", "h")
            haskey(ds, name) || throw(ArgumentError("$grid_file: variable '$name' not found"))
        end
        Dict(name => Float64.(ds[name].var[:, :]) for name in ("lon_rho", "lat_rho", "pm", "pn", "mask_rho", "h"))
    end
    vertical = NCDataset(vertical_file) do ds
        scalar(name) = haskey(ds, name) ? Float64(ds[name].var[]) :
                       haskey(ds.attrib, name) ? Float64(only(ds.attrib[name])) :
                       throw(ArgumentError("$vertical_file: '$name' not found"))
        for name in ("s_rho", "Cs_rho", "s_w", "Cs_w")
            haskey(ds, name) || throw(ArgumentError("$vertical_file: variable '$name' not found"))
        end
        (vtransform = round(Int, scalar("Vtransform")), hc = scalar("hc"),
         s_r = Float64.(ds["s_rho"].var[:]), cs_r = Float64.(ds["Cs_rho"].var[:]),
         s_w = Float64.(ds["s_w"].var[:]), cs_w = Float64.(ds["Cs_w"].var[:]))
    end
    return CrocoGrid(; lon_rho = horizontal["lon_rho"], lat_rho = horizontal["lat_rho"],
                       pm = horizontal["pm"], pn = horizontal["pn"], mask_rho = horizontal["mask_rho"],
                       h = horizontal["h"], vertical..., earth_radius_m)
end
