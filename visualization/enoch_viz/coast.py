"""Land mask and coastline of the model grid (NEMO mesh_mask or CROCO grid file).

The coastline is the boundary between land and ocean cells of the model's
surface mask, i.e. the coast seen by the particles (they are lost when they
enter a land cell). It is drawn as the edges of the model cells:

- cell corners: NEMO f points (``glamf``, ``gphif``: north-east corner of
  each T cell) or CROCO psi points (``lon_psi``, ``lat_psi``: corners between
  four rho points); the corners missing on the outer edges of the grid are
  extrapolated linearly;
- land: NEMO ``tmask`` (surface level) = 0, or CROCO ``mask_rho`` = 0.

Longitudes are used as stored (no wrapping across the date line).
"""
from dataclasses import dataclass

import numpy as np
import xarray as xr


@dataclass
class LandMask:
    lon: np.ndarray            # (ny, nx) cell centres (T / rho points)
    lat: np.ndarray
    lon_corner: np.ndarray     # (ny + 1, nx + 1) cell corners
    lat_corner: np.ndarray
    land: np.ndarray           # (ny, nx) bool, True on land


def _extrapolate_edges(c, filled_rows, filled_cols):
    """Fill rows/columns of `c` outside the slices `filled_rows`, `filled_cols`
    by linear extrapolation of the two nearest filled ones."""
    r0, r1 = filled_rows.start, filled_rows.stop          # filled: r0 .. r1-1
    for r in range(r0 - 1, -1, -1):
        c[r] = 2 * c[r + 1] - c[r + 2]
    for r in range(r1, c.shape[0]):
        c[r] = 2 * c[r - 1] - c[r - 2]
    k0, k1 = filled_cols.start, filled_cols.stop
    for k in range(k0 - 1, -1, -1):
        c[:, k] = 2 * c[:, k + 1] - c[:, k + 2]
    for k in range(k1, c.shape[1]):
        c[:, k] = 2 * c[:, k - 1] - c[:, k - 2]
    return c


def _first_level(var, dims_to_drop):
    for d in dims_to_drop:
        if d in var.dims:
            var = var.isel({d: 0})
    return var.values


def read_land_mask(path):
    """Read the surface land mask and cell geometry of a NEMO or CROCO grid file."""
    with xr.open_dataset(path, decode_times=False) as ds:
        if "glamt" in ds and "tmask" in ds:                           # NEMO mesh_mask
            lon = _first_level(ds["glamt"], ("t",)).astype(float)
            lat = _first_level(ds["gphit"], ("t",)).astype(float)
            land = _first_level(ds["tmask"], ("t", "z", "nav_lev")) == 0
            ny, nx = lon.shape
            lonc, latc = np.zeros((ny + 1, nx + 1)), np.zeros((ny + 1, nx + 1))
            if "glamf" in ds and "gphif" in ds:
                lonc[1:, 1:] = _first_level(ds["glamf"], ("t",))
                latc[1:, 1:] = _first_level(ds["gphif"], ("t",))
                filled = (slice(1, ny + 1), slice(1, nx + 1))
            else:
                lonc[1:-1, 1:-1] = 0.25 * (lon[:-1, :-1] + lon[1:, :-1] + lon[:-1, 1:] + lon[1:, 1:])
                latc[1:-1, 1:-1] = 0.25 * (lat[:-1, :-1] + lat[1:, :-1] + lat[:-1, 1:] + lat[1:, 1:])
                filled = (slice(1, ny), slice(1, nx))
        elif "lon_rho" in ds and "mask_rho" in ds:                    # CROCO grid
            lon = ds["lon_rho"].values.astype(float)
            lat = ds["lat_rho"].values.astype(float)
            land = ds["mask_rho"].values == 0
            ny, nx = lon.shape
            lonc, latc = np.zeros((ny + 1, nx + 1)), np.zeros((ny + 1, nx + 1))
            if "lon_psi" in ds and "lat_psi" in ds:
                lonc[1:-1, 1:-1] = ds["lon_psi"].values
                latc[1:-1, 1:-1] = ds["lat_psi"].values
            else:
                lonc[1:-1, 1:-1] = 0.25 * (lon[:-1, :-1] + lon[1:, :-1] + lon[:-1, 1:] + lon[1:, 1:])
                latc[1:-1, 1:-1] = 0.25 * (lat[:-1, :-1] + lat[1:, :-1] + lat[:-1, 1:] + lat[1:, 1:])
            filled = (slice(1, ny), slice(1, nx))
        else:
            raise ValueError(f"{path}: no land mask found (expected NEMO glamt/gphit/tmask "
                             "or CROCO lon_rho/lat_rho/mask_rho)")
    _extrapolate_edges(lonc, *filled)
    _extrapolate_edges(latc, *filled)
    return LandMask(lon, lat, lonc, latc, land)


def crop(mask, region, margin=2):
    """Sub-grid covering `region` (lon0, lon1, lat0, lat1) plus `margin` cells."""
    lon0, lon1, lat0, lat1 = region
    inside = (mask.lon >= lon0) & (mask.lon <= lon1) & (mask.lat >= lat0) & (mask.lat <= lat1)
    if not inside.any():
        return None
    rows, cols = np.flatnonzero(inside.any(axis=1)), np.flatnonzero(inside.any(axis=0))
    j0, j1 = max(rows[0] - margin, 0), min(rows[-1] + margin + 1, mask.lon.shape[0])
    i0, i1 = max(cols[0] - margin, 0), min(cols[-1] + margin + 1, mask.lon.shape[1])
    return LandMask(mask.lon[j0:j1, i0:i1], mask.lat[j0:j1, i0:i1],
                    mask.lon_corner[j0:j1 + 1, i0:i1 + 1], mask.lat_corner[j0:j1 + 1, i0:i1 + 1],
                    mask.land[j0:j1, i0:i1])


def coast_segments(mask):
    """Cell edges separating land from ocean: array (nseg, 2, 2) of
    ((lon, lat), (lon, lat)) end points."""
    land, lonc, latc = mask.land, mask.lon_corner, mask.lat_corner
    segs = []
    # Edges between cells (j, i) and (j, i+1): corners (j, i+1)-(j+1, i+1).
    j, i = np.nonzero(land[:, :-1] != land[:, 1:])
    segs.append(np.stack([np.column_stack([lonc[j, i + 1], latc[j, i + 1]]),
                          np.column_stack([lonc[j + 1, i + 1], latc[j + 1, i + 1]])], axis=1))
    # Edges between cells (j, i) and (j+1, i): corners (j+1, i)-(j+1, i+1).
    j, i = np.nonzero(land[:-1, :] != land[1:, :])
    segs.append(np.stack([np.column_stack([lonc[j + 1, i], latc[j + 1, i]]),
                          np.column_stack([lonc[j + 1, i + 1], latc[j + 1, i + 1]])], axis=1))
    return np.concatenate(segs) if segs else np.zeros((0, 2, 2))
