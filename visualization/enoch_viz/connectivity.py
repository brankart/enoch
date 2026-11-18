"""Animation of connectivity maps from the count files of ``enoch connectivity``.

    python -m enoch_viz.connectivity [paths ...] [--animate release | delay]
        [--delay DAYS] [--release-time DATE] [--window DAYS] [--period DATE DATE]
        [--delays D0 D1] [--block N] [--quantity first_arrival | occupancy]
        [--members M ...] [--stat mean | median | min | max | std | pooled]
        [--label L] [--region LON0 LON1 LAT0 LAT1] [-o connectivity.gif]
        [--variable map_first_<name>_b<n> | map_arrival_<name>_b<n>] [--average]

`paths`: connectivity files (one per member and label), or directories
holding them (default: the current directory); member and label are read
from the attributes of each file.

Connectivity of a source window W (release bins b with weights w_b) towards
destination d, for one member:

    C(d) = Σ_b w_b N(d, b) / Σ_b w_b R(b)

- R(b): particles released in bin b (`released`);
- N(d, b), quantity "first_arrival" (default): particles of bin b whose
  first arrival in d has a delay ≤ D, i.e. Σ over the delay bins a with
  delay_end(a) ≤ D of first_arrival(a, b, d) ("fraction of the seeded
  particles that reach d within D"; a particle is counted once per
  destination);
- quantity "occupancy": particles of bin b present in d at age D
  (occupancy(a, b, d) with delay_end(a) = D).

- variable ``map_arrival_<name>_b<n>`` (``--variable``, destinations defined
  by a condition with ``map = "arrival"``): particles of bin b whose first
  entry into d while the condition holds has a delay ≤ D (cumulated over the
  delay bins, as first_arrival);
- variable ``map_first_<name>_b<n>`` (``--variable``, ``map = "first"``):
  particles of bin b whose first fulfilment of the condition (first event)
  is in d. It has no delay dimension: the events are those within the
  largest delay of the file (``connectivity.max_delay_s``), so D is that
  delay by default (``--animate delay`` is refused).
  Σ_d C(d) is the fraction of the released particles that fulfilled the
  condition within D: C(d) says where this happens, it is not the
  probability of reaching d.
  A shorter ``--delay`` D (the end of a delay bin) needs the per-particle
  table of the destination (``table = true``, no reset): N(d, b) is then
  rebuilt from the time and position of each first event, keeping the
  events with a delay bin ≤ that of D (same bin rule as ``event_<name>``),
  in the model cell of the event position (inverse bilinear map of the T
  points, as in the Julia code). See ``map_first_from_table``.
With ``--variable``, the block size is that of the variable name and
``--quantity`` / ``--block`` are not used.

One map (snapshot): give both ``--delay`` and ``--release-time`` and a
``.png`` output (source window ``--window`` centred on the release bin
closest to that time).

One map averaged over many release bins (``--average``, ``.png``): the source
window is every release bin with complete data at D (``--delay``, default the
largest) and released particles, within ``--period`` if given, with equal
weights w_b = 1, i.e. C = Σ_b N / Σ_b R per member (the average over the
releases weighted by the particles released), then ``--stat`` over the
members.

Two animations:
- ``--animate release`` (default): one frame per release bin, the source
  window centred on it, at a fixed delay D (default: the largest delay of the
  file);
- ``--animate delay``: one frame per delay bin, for a fixed source window
  (``--release-time`` and ``--window``; default: all usable release bins).

Source window (time aggregation): ``--window`` days, a multiple of the
release bin width Δ, centred on the source time: n = window/Δ bins; for odd
n, the n bins centred on the frame's bin; for even n, n + 1 bins with weight
1/2 for the two outer ones (exactly `window` days, centred). Default: one
bin.

Only complete data are used: a release bin is used for delay D only if all
its particles were followed for D, i.e. its last release time
(release_end − advection time step) + D ≤ end of the advection run. In the
release animation, frames whose whole window is not usable are skipped.

Ensemble (``--stat``, over the members drawn): mean (default), median, min,
max or std of the member fractions C_m, or "pooled" (Σ_m numerators /
Σ_m denominators). With one member, its fraction.

Colours: logarithmic scale of C; C = 0 is not coloured. Default range: the
smallest positive and the largest value over all frames. Land (destinations
without ocean cell) is shaded light grey and the model coastline drawn in
black: from ``--grid`` (NEMO mesh_mask or CROCO grid file) if given, else
from the model cells of the file (``ocean_cells_b1``, cell corners midway
between the cell centres ``lon_b1``, ``lat_b1``).

Output: ``.gif`` (Pillow) or ``.mp4`` (needs ffmpeg) for the animation, or
``.png`` for the single frame `--frame` (default: the last one).

All optional parameters have defaults (see `DEFAULTS` and ``--help``).
"""
import argparse
import glob
import os
import warnings
from dataclasses import dataclass

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.animation import FFMpegWriter, FuncAnimation, PillowWriter
from matplotlib.colors import LogNorm

from . import style
from .coast import LandMask, _extrapolate_edges, crop, read_land_mask
from .particles import _date_string, draw_land_and_coast

DEFAULTS = {
    "paths": ["."],             # current directory
    "animate": "release",       # frames: release bins (fixed delay) or delay bins (fixed source window)
    "delay": None,              # release animation: delay D [days] (default: largest delay of the file)
    "release_time": None,       # delay animation: centre of the source window (date; default: all usable bins)
    "window": None,             # source window [days] (default: one release bin)
    "period": None,             # release animation: (first, last) source time drawn (default: all usable)
    "delays": None,             # delay animation: (first, last) delay drawn [days] (default: all)
    "block": None,              # destination block size (default: the smallest of the file)
    "quantity": "first_arrival",
    "members": None,            # all members found
    "stat": "mean",             # ensemble statistic (several members)
    "label": None,              # the label of the files (first in alphabetical order if several)
    "region": None,             # extent of the destinations reached + 5 %
    "grid": None,               # land and coastline from the model cells of the file
    "vmin": None,               # smallest positive value over the frames
    "vmax": None,               # largest value over the frames
    "frame": -1,                # frame written for a .png output (-1 = last)
    "fps": 6,
    "dpi": 110,
    "title": None,
    "output": "connectivity.gif",
    "variable": None,           # map variable of a condition destination instead of --quantity
    "average": False,           # one map over all release bins with complete data (within --period)
}

STATS = ("mean", "median", "min", "max", "std", "pooled")
QUANTITIES = ("first_arrival", "occupancy")
DAY = 86400.0


@dataclass
class CountFile:
    path: str
    member: int
    label: str


def _file_info(path):
    """CountFile of an EnOCH connectivity file, or None if `path` is not one."""
    try:
        with xr.open_dataset(path, decode_times=False) as ds:
            if "released" not in ds or "release_start" not in ds or "delay_end" not in ds:
                return None
            if "member" not in ds.attrs or "label" not in ds.attrs:
                return None
            return CountFile(path, int(ds.attrs["member"]), str(ds.attrs["label"]))
    except (OSError, ValueError):
        return None


def find_count_files(paths):
    """Map (member, label) -> CountFile for the connectivity files given
    directly or found (``*.nc``, not recursive) in the directories of `paths`."""
    files = []
    for p in paths:
        if os.path.isdir(p):
            files += sorted(glob.glob(os.path.join(p, "*.nc")))
        elif os.path.isfile(p):
            files.append(p)
        else:
            raise FileNotFoundError(p)
    found = {}
    for f in files:
        info = _file_info(f)
        if info is None:
            continue
        key = (info.member, info.label)
        if key in found:
            raise ValueError(f"member {key[0]}, label {key[1]}: two files ({found[key].path}, {f})")
        found[key] = info
    return found


@dataclass
class Bins:
    """Release and delay bins of the files (identical for all members)."""
    release_start: np.ndarray   # (nb,) [s since `time_units` origin]
    release_end: np.ndarray
    delay_end: np.ndarray       # (nd,) [s]
    release_bin_s: float
    time_units: str
    run_end: float              # end of the advection run [s] (run direction)
    timestep_s: float
    sign: int                   # +1 forward, −1 backward
    blocks: list


def read_bins(path):
    with xr.open_dataset(path, decode_times=False) as ds:
        a = ds.attrs
        sign = 1 if str(a.get("trajectories.advection.direction", "forward")) == "forward" else -1
        start = float(a["trajectories.advection.start_time_s"])
        duration = float(a["trajectories.advection.duration_s"])
        blocks = sorted(int(v[len("first_arrival_b"):]) for v in ds.data_vars if v.startswith("first_arrival_b"))
        return Bins(ds["release_start"].values.astype(float), ds["release_end"].values.astype(float),
                    ds["delay_end"].values.astype(float), float(a["connectivity.release_bin_s"]),
                    str(ds["release_start"].attrs.get("units", "")), start + sign * duration,
                    float(a["trajectories.advection.timestep_s"]), sign, blocks)


def usable(bins, delay_s):
    """Release bins whose particles were all followed for `delay_s`: last release
    time (release_end − time step) + delay ≤ end of the run (run direction)."""
    last = bins.release_end - bins.sign * bins.timestep_s
    return bins.sign * (last + bins.sign * delay_s - bins.run_end) <= 1e-6


def window_weights(window_days, release_bin_s):
    """Weights of the release bins of a window centred on a bin: offsets −k..k."""
    if window_days is None:
        return np.ones(1)
    n = window_days * DAY / release_bin_s
    if n < 1 - 1e-9 or abs(n - round(n)) > 1e-6:
        raise ValueError(f"window = {window_days} days must be a multiple of the release bin width "
                         f"({release_bin_s / DAY:g} days)")
    n = int(round(n))
    if n % 2 == 1:
        return np.ones(n)
    w = np.ones(n + 1)
    w[0] = w[-1] = 0.5
    return w


def delay_index(bins, days):
    """Index of the delay bin ending at `days`."""
    k = np.flatnonzero(np.abs(bins.delay_end - days * DAY) <= 1e-6 * max(days * DAY, 1.0))
    if k.size != 1:
        raise ValueError(f"delay {days} days is not the end of a delay bin "
                         f"(available: {', '.join(f'{d / DAY:g}' for d in bins.delay_end)} days)")
    return int(k[0])


def _parse_time(text, units):
    """Seconds since the origin of `units` of a date "YYYY-MM-DD[ hh:mm[:ss]]"."""
    head, sep, origin = units.partition(" since ")
    if not sep or head.strip() != "seconds":
        raise ValueError(f"cannot interpret dates with time units '{units}'")
    t0 = np.datetime64(origin.strip().replace(" ", "T"), "s")
    t = np.datetime64(text.strip().replace(" ", "T"), "s")
    return float((t - t0) / np.timedelta64(1, "s"))


@dataclass
class MapVariable:
    name: str                  # map_first_<name>_b<n> or map_arrival_<name>_b<n>
    kind: str                  # "first" or "arrival"
    destination: str           # <name>
    block: int
    condition: str


def map_variable_info(path, name):
    """MapVariable of a map of a condition destination; ValueError if absent."""
    import re
    m = re.match(r"^map_(first|arrival)_([A-Za-z][A-Za-z0-9_]*)_b(\d+)$", name)
    with xr.open_dataset(path, decode_times=False) as ds:
        avail = sorted(v for v in ds.data_vars if re.match(r"^map_(first|arrival)_.+_b\d+$", v))
        if m is None or name not in ds:
            raise ValueError(f"{path}: no map variable {name} (available: {', '.join(avail) or 'none'})")
        want = {"first": {"release", f"y_b{m[3]}", f"x_b{m[3]}"},
                "arrival": {"delay", "release", f"y_b{m[3]}", f"x_b{m[3]}"}}[m[1]]
        if set(ds[name].dims) != want:
            raise ValueError(f"{path}: {name} has dimensions {ds[name].dims}, expected {sorted(want)}")
        cond = str(ds[name].attrs.get("condition", ""))
    return MapVariable(name, m[1], m[2], int(m[3]), cond)


def _wrap180(x):
    return (x + 180.0) % 360.0 - 180.0


def _inverse_bilinear(L, P, i0, j0, lon, lat):
    """(a, b) in [0, 1]² of (lon, lat) in the quadrilateral of T points
    (i0, j0) … (i0 + 1, j0 + 1) (0-based, arrays (y, x)); Newton iterations on
    the bilinear map in local coordinates (x = cos φ00 · Δλ, y = φ), as
    `inverse_bilinear` of the Julia CurvilinearCGrid."""
    c = np.cos(np.deg2rad(P[j0, i0]))
    l00 = L[j0, i0]
    x10, x01, x11 = (c * _wrap180(L[j0, i0 + 1] - l00), c * _wrap180(L[j0 + 1, i0] - l00),
                     c * _wrap180(L[j0 + 1, i0 + 1] - l00))
    y00, y10, y01, y11 = P[j0, i0], P[j0, i0 + 1], P[j0 + 1, i0], P[j0 + 1, i0 + 1]
    xt, yt = c * _wrap180(lon - l00), lat
    a, b = np.full(lon.shape, 0.5), np.full(lon.shape, 0.5)
    for _ in range(20):
        fx = a * x10 + b * x01 + a * b * (x11 - x10 - x01) - xt
        fy = y00 + a * (y10 - y00) + b * (y01 - y00) + a * b * (y11 - y10 - y01 + y00) - yt
        jxa, jxb = x10 + b * (x11 - x10 - x01), x01 + a * (x11 - x10 - x01)
        jya, jyb = (y10 - y00) + b * (y11 - y10 - y01 + y00), (y01 - y00) + a * (y11 - y10 - y01 + y00)
        det = jxa * jyb - jxb * jya
        det = np.where(det == 0, np.nan, det)
        da, db = (fx * jyb - fy * jxb) / det, (jxa * fy - jya * fx) / det
        a, b = a - np.nan_to_num(da), b - np.nan_to_num(db)
        if np.all(np.abs(np.nan_to_num(da)) + np.abs(np.nan_to_num(db)) < 1e-13):
            break
    return a, b


def locate(lon_t, lat_t, lon, lat):
    """Fractional 0-based T-point indices (u along x, v along y) of the positions
    (lon, lat) on the grid of T points lon_t, lat_t (y, x): inverse of the
    bilinear map of the T points, found by walking from quadrilateral to
    quadrilateral (same algorithm as `locate` of the Julia CurvilinearCGrid;
    the start is an affine fit of the indices instead of its bin locator).
    Positions outside the grid get extrapolated indices."""
    L, P = np.asarray(lon_t, float), np.asarray(lat_t, float)
    ny, nx = L.shape
    if nx < 2 or ny < 2:
        raise ValueError("locate needs at least 2 × 2 T points")
    lon, lat = np.asarray(lon, float), np.asarray(lat, float)
    jj, ii = np.mgrid[0:ny, 0:nx]
    lref = L[ny // 2, nx // 2]
    A = np.column_stack([_wrap180(L.ravel() - lref), P.ravel(), np.ones(L.size)])
    ci = np.linalg.lstsq(A, ii.ravel().astype(float), rcond=None)[0]
    cj = np.linalg.lstsq(A, jj.ravel().astype(float), rcond=None)[0]
    B = np.column_stack([_wrap180(lon - lref), lat, np.ones(lon.size)])
    i0 = np.clip(np.floor(B @ ci), 0, nx - 2).astype(np.int64)
    j0 = np.clip(np.floor(B @ cj), 0, ny - 2).astype(np.int64)
    a, b = np.zeros(lon.size), np.zeros(lon.size)
    todo = np.arange(lon.size)
    tol = 1e-9
    for _ in range(nx + ny + 10):
        if todo.size == 0:
            break
        aa, bb = _inverse_bilinear(L, P, i0[todo], j0[todo], lon[todo], lat[todo])
        a[todo], b[todo] = aa, bb
        di = np.where(aa < -tol, -1, np.where(aa > 1 + tol, 1, 0))
        dj = np.where(bb < -tol, -1, np.where(bb > 1 + tol, 1, 0))
        ni, nj = np.clip(i0[todo] + di, 0, nx - 2), np.clip(j0[todo] + dj, 0, ny - 2)
        moved = (ni != i0[todo]) | (nj != j0[todo])        # unchanged: inside, or outside the grid (extrapolate)
        i0[todo], j0[todo] = ni, nj
        todo = todo[moved]
    return i0 + a, j0 + b


def table_variables(path, mvar):
    """Names of the per-particle table variables of the destination of `mvar`
    (time, lon, lat of the first event; release time), or None if the file has
    no such table (one slot per particle, i.e. without reset)."""
    names = [f"{mvar.destination}_time", f"{mvar.destination}_lon", f"{mvar.destination}_lat",
             "particle_release_time"]
    with xr.open_dataset(path, decode_times=False) as ds:
        if all(n in ds and ds[n].dims == ("particle",) for n in names):
            return names
    return None


def map_first_from_table(path, mvar, delay_index_, release_bins):
    """Counts N(1, release bin, y, x) of map_first_<name>_b<n> restricted to the
    first events with a delay in the delay bins 1 … delay_index_ + 1, rebuilt
    from the per-particle table: time, lon, lat of the first event and release
    time of each particle. The delay bin follows `delay_bin` of the Julia code
    (bin ⌈τ/Δ − 1e-9⌉, at least 1, τ ≤ max_delay_s), the release bin is
    [release_start, release_end), and the cell is the model T cell of the event
    position (inverse bilinear map of the T points lon_b1, lat_b1; ocean cells
    only), then its block of n × n cells. Also returns released R(b)."""
    tname, xname, yname, rname = table_variables(path, mvar)
    with xr.open_dataset(path, decode_times=False) as ds:
        if str(ds.attrs.get("trajectories.advection.direction", "forward")) != "forward":
            raise ValueError(f"{path}: delays from the per-particle table are implemented for forward runs only")
        t = ds[tname].values.astype(float)
        has = np.isfinite(t)
        t = t[has]
        rt = ds[rname].values.astype(float)[has]
        lon, lat = ds[xname].values.astype(float)[has], ds[yname].values.astype(float)[has]
        lon_t, lat_t = ds["lon_b1"].values.astype(float), ds["lat_b1"].values.astype(float)
        ocean = ds["ocean_cells_b1"].values > 0
        rs, re = ds["release_start"].values.astype(float), ds["release_end"].values.astype(float)
        dbin = float(ds.attrs["connectivity.delay_bin_s"])
        dmax = float(ds.attrs["connectivity.max_delay_s"])
        nd = ds["delay_end"].size
        released = ds["released"].values.astype(float)
        nby, nbx = ds[f"y_b{mvar.block}"].size, ds[f"x_b{mvar.block}"].size
    tau = np.abs(t - rt)
    abin = np.clip(np.ceil(tau / dbin - 1e-9), 1, nd)
    keep = (tau <= dmax * (1 + 1e-12)) & (abin <= delay_index_ + 1)
    b = np.searchsorted(rs, rt, side="right") - 1
    keep &= (b >= 0) & (rt < re[np.clip(b, 0, rs.size - 1)])
    pos = np.full(rs.size, -1)
    pos[np.asarray(release_bins)] = np.arange(len(release_bins))
    keep &= pos[np.clip(b, 0, rs.size - 1)] >= 0
    lon, lat, b = lon[keep], lat[keep], b[keep]
    u, v = locate(lon_t, lat_t, lon, lat)
    ny, nx = ocean.shape
    i, j = np.floor(u + 0.5).astype(np.int64), np.floor(v + 0.5).astype(np.int64)
    inside = (i >= 0) & (i < nx) & (j >= 0) & (j < ny)
    inside[inside] = ocean[j[inside], i[inside]]
    n = mvar.block
    lin = (pos[b[inside]] * nby + j[inside] // n) * nbx + i[inside] // n
    out = np.bincount(lin, minlength=len(release_bins) * nby * nbx).astype(np.float32)
    return out.reshape(1, len(release_bins), nby, nbx), released


def read_counts(path, quantity, block, delays, release_bins, from_table=False):
    """Counts N(delay index, release bin, y, x) as float64, cumulated over the
    delay bins for first_arrival (and map_arrival variables), at the delay
    indices `delays` and release bins `release_bins` (sorted arrays); and
    released R(release bin). `quantity` may also be a MapVariable; for
    map_first (no delay dimension) `delays` must have one element and the
    map of the events within the largest delay is returned, or, with
    `from_table`, the map of the events within that delay rebuilt from the
    per-particle table (`map_first_from_table`)."""
    if from_table:
        if len(delays) != 1:
            raise ValueError("map_first from the per-particle table: one delay only")
        return map_first_from_table(path, quantity, int(delays[0]), release_bins)
    if isinstance(quantity, MapVariable):
        name = quantity.name
        cumulate = quantity.kind == "arrival"
    else:
        name = f"{quantity}_b{block}"
        cumulate = quantity == "first_arrival"
    with xr.open_dataset(path, decode_times=False) as ds:
        if name not in ds:
            raise ValueError(f"{path}: no variable {name}")
        b0, b1 = int(release_bins[0]), int(release_bins[-1]) + 1
        if "delay" not in ds[name].dims:                                   # map_first
            var = ds[name].transpose("release", ...)
            out = var.isel(release=slice(b0, b1)).values[np.asarray(release_bins) - b0][None].astype(np.float32)
            return np.repeat(out, len(delays), axis=0), ds["released"].values.astype(float)
        var = ds[name].transpose("delay", "release", ...)
        # float32 holds the counts exactly (sums of at most the particles of a bin, < 2^24)
        out = np.zeros((len(delays), len(release_bins)) + var.shape[2:], np.float32)
        if cumulate:
            acc = np.zeros((b1 - b0,) + var.shape[2:], np.float32)
            k = 0
            for a in range(int(max(delays)) + 1):
                acc += var.isel(delay=a, release=slice(b0, b1)).values
                if a in delays:
                    out[k] = acc[np.asarray(release_bins) - b0]
                    k += 1
        else:
            for k, a in enumerate(delays):
                out[k] = var.isel(delay=int(a), release=slice(b0, b1)).values[np.asarray(release_bins) - b0]
        released = ds["released"].values.astype(float)
    return out, released


def ensemble(num, den, stat):
    """Statistic over members of the fractions num/den. num: (member, ...),
    den: (member, ...) broadcastable."""
    if num.shape[0] == 1:
        return num[0] / den[0]
    if stat == "pooled":
        return num.sum(axis=0) / den.sum(axis=0)
    frac = num / den
    return {"mean": np.mean, "median": np.median, "min": np.min, "max": np.max,
            "std": np.std}[stat](frac, axis=0)


def mask_from_file(path, block):
    """Land mask of the destinations (blocks of `block` cells) from the model
    cells of the file: ocean_cells_b1 and the cell centres lon_b1, lat_b1;
    cell corners midway between the centres (extrapolated on the edges)."""
    with xr.open_dataset(path, decode_times=False) as ds:
        if "ocean_cells_b1" not in ds:
            raise ValueError(f"{path}: no model cells (block 1): give --grid for land and coastline")
        lon, lat = ds["lon_b1"].values.astype(float), ds["lat_b1"].values.astype(float)
        land = ds["ocean_cells_b1"].values == 0
    ny, nx = lon.shape
    lonc, latc = np.zeros((ny + 1, nx + 1)), np.zeros((ny + 1, nx + 1))
    lonc[1:-1, 1:-1] = 0.25 * (lon[:-1, :-1] + lon[1:, :-1] + lon[:-1, 1:] + lon[1:, 1:])
    latc[1:-1, 1:-1] = 0.25 * (lat[:-1, :-1] + lat[1:, :-1] + lat[:-1, 1:] + lat[1:, 1:])
    _extrapolate_edges(lonc, slice(1, ny), slice(1, nx))
    _extrapolate_edges(latc, slice(1, ny), slice(1, nx))
    return LandMask(lon, lat, lonc, latc, land)


def block_corners(cell_corners, block):
    """Corners of the blocks of `block` × `block` cells (block (J, I) holds cells
    J·block .. (J+1)·block − 1, the last one possibly smaller)."""
    ny, nx = cell_corners.shape[0] - 1, cell_corners.shape[1] - 1
    jj = np.r_[np.arange(0, ny, block), ny]
    ii = np.r_[np.arange(0, nx, block), nx]
    return cell_corners[np.ix_(jj, ii)]


@dataclass
class Frames:
    values: np.ndarray        # (frame, y, x) fraction (NaN: land)
    labels: list              # frame description
    lon_corner: np.ndarray    # (y + 1, x + 1) destination corners
    lat_corner: np.ndarray
    lon: np.ndarray           # (y, x) destination centres
    lat: np.ndarray
    title: str
    quantity_text: str


def compute_frames(paths=None, animate="release", delay=None, release_time=None, window=None, period=None,
                   delays=None, block=None, quantity="first_arrival", members=None, stat="mean", label=None,
                   variable=None, average=False):
    """Fractions of every frame (see the module documentation). With both
    `delay` and `release_time`: a single frame (snapshot). With `average`:
    a single frame over all release bins with complete data (within `period`)."""
    if animate not in ("release", "delay"):
        raise ValueError(f"animate must be 'release' or 'delay', got {animate}")
    if quantity not in QUANTITIES:
        raise ValueError(f"quantity must be one of {QUANTITIES}, got {quantity}")
    if stat not in STATS:
        raise ValueError(f"stat must be one of {STATS}, got {stat}")
    found = find_count_files(paths or DEFAULTS["paths"])
    if not found:
        raise ValueError(f"no EnOCH connectivity file found in {paths}")
    labels = sorted({l for _, l in found})
    if label is None:
        label = labels[0]
        if len(labels) > 1:
            warnings.warn(f"labels {labels} found: drawing '{label}' (choose with --label)")
    elif label not in labels:
        raise ValueError(f"label '{label}' not found (available: {labels})")
    all_members = sorted(m for m, l in found if l == label)
    members = sorted(set(members)) if members else all_members
    for m in members:
        if m not in all_members:
            raise ValueError(f"member {m} not found for label '{label}' (available: {all_members})")
    files = [found[(m, label)].path for m in members]
    bins = read_bins(files[0])
    for f in files[1:]:
        b = read_bins(f)
        if not (np.array_equal(b.release_start, bins.release_start) and np.array_equal(b.delay_end, bins.delay_end)
                and b.blocks == bins.blocks and b.time_units == bins.time_units):
            raise ValueError(f"{f}: release bins, delay bins or blocks differ from {files[0]}")
    mvar = None
    from_table = False
    if variable is not None:
        mvar = map_variable_info(files[0], variable)
        for f in files[1:]:
            map_variable_info(f, variable)
        if block is not None and int(block) != mvar.block:
            raise ValueError(f"--block {block}: the variable {variable} is on blocks of {mvar.block}")
        block = mvar.block
        if mvar.kind == "first":
            if animate == "delay" and not average and not (delay is not None and release_time is not None):
                raise ValueError(f"{variable} has no delay dimension: no delay animation")
            with xr.open_dataset(files[0], decode_times=False) as ds:
                dmax = float(ds.attrs["connectivity.max_delay_s"])
            if abs(bins.delay_end[-1] - dmax) > 1e-6 * dmax:
                raise ValueError(f"{files[0]}: last delay bin {bins.delay_end[-1]} s != max_delay_s {dmax} s")
            if delay is not None and abs(delay * DAY - dmax) > 1e-6 * dmax:
                if any(table_variables(f, mvar) is None for f in files):
                    raise ValueError(f"{variable}: the map holds the events within the largest delay "
                                     f"({dmax / DAY:g} d); a shorter --delay needs the per-particle table "
                                     f"({mvar.destination}_time, _lon, _lat: table = true, no reset)")
                delay_index(bins, delay)                                   # the end of a delay bin
                from_table = True
    else:
        block = (bins.blocks[0] if bins.blocks else None) if block is None else int(block)
        if block not in bins.blocks:
            raise ValueError(f"block {block} not in the file (available: {bins.blocks or 'none'}; "
                             "maps of condition destinations: --variable)")
    if mvar is None and quantity == "occupancy":
        with xr.open_dataset(files[0], decode_times=False) as ds:
            if f"occupancy_b{block}" not in ds:
                raise ValueError(f"{files[0]}: no occupancy (run enoch connectivity with occupancy = true)")
    w = window_weights(window, bins.release_bin_s)
    k = (len(w) - 1) // 2
    nb = bins.release_start.size
    centre = 0.5 * (bins.release_start + bins.release_end)
    with xr.open_dataset(files[0], decode_times=False) as ds:
        released0 = ds["released"].values

    snapshot = delay is not None and release_time is not None
    if average and release_time is not None:
        raise ValueError("--average uses every release bin with complete data (choose them with --period), "
                         "not --release-time")
    if snapshot or average:
        animate = "delay"
    if average:
        a = len(bins.delay_end) - 1 if delay is None else delay_index(bins, delay)
        dsel = [a]
        ok = usable(bins, bins.delay_end[a]) & (released0 > 0)
        if period is not None:
            t0, t1 = (_parse_time(p, bins.time_units) for p in period)
            ok &= (centre >= min(t0, t1)) & (centre <= max(t0, t1))
        rbins, weights = np.flatnonzero(ok), None
        if rbins.size == 0:
            raise ValueError("no release bin with complete data for this delay and period")
        frames = dsel
    elif animate == "release":
        a = len(bins.delay_end) - 1 if delay is None else delay_index(bins, delay)
        ok = usable(bins, bins.delay_end[a]) & (released0 > 0)
        frames = [b for b in range(k, nb - k) if ok[b - k:b + k + 1].all()]
        if period is not None:
            t0, t1 = (_parse_time(p, bins.time_units) for p in period)
            frames = [b for b in frames if min(t0, t1) <= centre[b] <= max(t0, t1)]
        if not frames:
            raise ValueError("no source window with complete data for this delay and period")
        rbins = np.arange(frames[0] - k, frames[-1] + k + 1)
        dsel = [a]
    else:
        dsel = list(range(len(bins.delay_end)))
        if mvar is not None and mvar.kind == "first":
            dsel = [len(bins.delay_end) - 1]
        if snapshot:
            dsel = [delay_index(bins, delay)]
        elif delays is not None:
            d0, d1 = sorted(delays)
            dsel = [i for i, d in enumerate(bins.delay_end) if d0 * DAY - 1e-6 <= d <= d1 * DAY + 1e-6]
            if not dsel:
                raise ValueError(f"no delay bin ends within {d0}–{d1} days")
        ok = usable(bins, bins.delay_end[dsel[-1]]) & (released0 > 0)
        if release_time is None:
            rbins, weights = np.flatnonzero(ok), None
            if rbins.size == 0:
                raise ValueError("no release bin with complete data for these delays")
        else:
            t = _parse_time(release_time, bins.time_units)
            b = int(np.argmin(np.abs(centre - t)))
            if not (bins.release_start.min() <= t <= bins.release_end.max()) or b - k < 0 or b + k >= nb \
                    or not ok[b - k:b + k + 1].all():
                raise ValueError(f"source window around {release_time} is outside the complete data "
                                 "for these delays")
            rbins, weights = np.arange(b - k, b + k + 1), w
        frames = dsel

    num, den = [], []
    for f in files:
        counts, released = read_counts(f, mvar if mvar is not None else quantity, block, dsel, rbins,
                                       from_table=from_table)
        if animate == "release":
            idx = np.array(frames) - rbins[0]
            n = np.stack([np.tensordot(w, counts[0, i - k:i + k + 1], axes=1) for i in idx])
            r = np.array([w @ released[b - k:b + k + 1] for b in frames])
        else:
            ww = np.ones(rbins.size) if weights is None else weights
            n = np.tensordot(ww, counts, axes=([0], [1]))           # (delay, y, x)
            r = np.full(len(frames), ww @ released[rbins])
        num.append(n)
        den.append(r[:, None, None])
    values = ensemble(np.stack(num), np.stack(den), stat)

    with xr.open_dataset(files[0], decode_times=False) as ds:
        ocean = ds[f"ocean_cells_b{block}"].values > 0
        lon, lat = ds[f"lon_b{block}"].values.astype(float), ds[f"lat_b{block}"].values.astype(float)
    values = np.where(ocean[None], values, np.nan)
    with xr.open_dataset(files[0], decode_times=False) as ds:
        if "ocean_cells_b1" not in ds:
            raise ValueError("the file has no block size 1: cell corners unknown")
    cells = mask_from_file(files[0], 1)
    lonc, latc = block_corners(cells.lon_corner, block), block_corners(cells.lat_corner, block)

    def date(t):
        return (_date_string(t, bins.time_units) or f"{t / DAY:.1f} d")[:10]

    half = 0.5 * w.sum() * bins.release_bin_s             # half width of the source window [s]
    cumulative = quantity == "first_arrival" if mvar is None else True
    if average:
        n_used = rbins.size
        labels = [f"mean over releases {date(bins.release_start[rbins[0]])} – {date(bins.release_end[rbins[-1]])} "
                  f"({n_used} bins with complete data) · within {bins.delay_end[dsel[0]] / DAY:g} d"]
    elif animate == "release":
        what = f"within {bins.delay_end[dsel[0]] / DAY:g} d" if cumulative \
            else f"at age {bins.delay_end[dsel[0]] / DAY:g} d"
        labels = [f"release {date(centre[b])} ± {half / DAY:g} d · {what}" for b in frames]
    else:
        if release_time is None:
            src = f"release {date(bins.release_start[rbins[0]])} – {date(bins.release_end[rbins[-1]])}"
        else:
            c = centre[rbins[k]]
            src = f"release {date(c)} ± {half / DAY:g} d"
        word = "within" if cumulative else "at age"
        labels = [f"{src} · {word} {bins.delay_end[a] / DAY:g} d" for a in frames]
    who = f"member {members[0]}" if len(members) == 1 else f"{stat} of {len(members)} members"
    title = f"{label} · {who} · blocks of {block}×{block} cells"
    if mvar is not None:
        title = f"{mvar.name} · {label} · {who}" + (f"\ncondition: {mvar.condition}" if mvar.condition else "")
        qtext = ("fraction of released particles whose first event is in the cell" if mvar.kind == "first"
                 else "fraction of released particles that entered the cell\nwhile the condition holds")
        if from_table:
            title = title.replace(f" · {who}", f" · {who} · per-particle table", 1)
    else:
        qtext = ("fraction of released particles that reached the destination" if quantity == "first_arrival"
                 else "fraction of released particles in the destination")
    return Frames(values, labels, lonc, latc, lon, lat, title, qtext)


def default_region(fr, pad=0.05):
    """Extent of the destinations with a positive value in some frame, + `pad`."""
    reached = np.nan_to_num(fr.values).max(axis=0) > 0
    if not reached.any():
        raise ValueError("no destination reached")
    x, y = fr.lon[reached], fr.lat[reached]
    x0, x1, y0, y1 = x.min(), x.max(), y.min(), y.max()
    dx, dy = max(x1 - x0, 0.5), max(y1 - y0, 0.5)
    return (float(x0 - pad * dx), float(x1 + pad * dx), float(y0 - pad * dy), float(y1 + pad * dy))


def connectivity_figure(paths=None, animate=None, delay=None, release_time=None, window=None, period=None,
                        delays=None, block=None, quantity=None, members=None, stat=None, label=None,
                        region=None, grid=None, vmin=None, vmax=None, frame=None, fps=None, dpi=None,
                        title=None, output=None, variable=None, average=None):
    """Write the animation (.gif, .mp4) or one frame (.png). Unset arguments
    take the values of `DEFAULTS`. Returns the Frames drawn."""
    args = dict(DEFAULTS)
    args.update({k: v for k, v in dict(paths=paths, animate=animate, delay=delay, release_time=release_time,
                                       window=window, period=period, delays=delays, block=block,
                                       quantity=quantity, members=members, stat=stat, label=label,
                                       region=region, grid=grid, vmin=vmin, vmax=vmax, frame=frame, fps=fps,
                                       dpi=dpi, title=title, output=output, variable=variable,
                                       average=average).items() if v is not None})
    if args["variable"] is not None and quantity is not None:
        raise ValueError("--quantity applies to the cell destinations, not to --variable")
    if args["average"] and not args["output"].endswith(".png"):
        raise ValueError("--average draws one map: give a .png output")
    if args["fps"] < 1:
        raise ValueError("fps must be ≥ 1")
    fr = compute_frames(args["paths"], args["animate"], args["delay"], args["release_time"], args["window"],
                        args["period"], args["delays"], args["block"], args["quantity"], args["members"],
                        args["stat"], args["label"], args["variable"], args["average"])
    region = tuple(args["region"]) if args["region"] else default_region(fr)
    if not (region[0] < region[1] and region[2] < region[3]):
        raise ValueError(f"region must be LON0 < LON1, LAT0 < LAT1, got {region}")
    positive = fr.values[np.isfinite(fr.values) & (fr.values > 0)]
    vmin = args["vmin"] if args["vmin"] is not None else (positive.min() if positive.size else 1e-6)
    vmax = args["vmax"] if args["vmax"] is not None else (positive.max() if positive.size else 1.0)
    if not 0 < vmin < vmax:
        raise ValueError(f"colour range must be 0 < vmin < vmax, got {vmin}, {vmax}")
    if args["grid"]:
        mask = read_land_mask(args["grid"])
    else:
        found = find_count_files(args["paths"])
        mask = mask_from_file(next(iter(found.values())).path, 1)
    mask = crop(mask, region)

    output = args["output"]
    frames = list(range(fr.values.shape[0]))
    if args["delay"] is not None and args["release_time"] is not None and not output.endswith(".png"):
        raise ValueError("--delay with --release-time draws one map: give a .png output")
    if output.endswith(".png"):
        if not -len(frames) <= args["frame"] < len(frames):
            raise ValueError(f"frame {args['frame']} out of range (0..{len(frames) - 1})")
        frames = [frames[args["frame"]]]
    elif not (output.endswith(".gif") or output.endswith(".mp4")):
        raise ValueError(f"output must end with .gif, .mp4 or .png: {output}")

    aspect = 1 / np.cos(np.deg2rad(0.5 * (region[2] + region[3])))
    with plt.rc_context(style.rc()):
        map_w = 5.2
        map_h = map_w * (region[3] - region[2]) * aspect / (region[1] - region[0])
        if map_h > 7.5:
            map_w, map_h = map_w * 7.5 / map_h, 7.5
        fig, ax = plt.subplots(figsize=(map_w + 1.9, max(map_h, 1.5) + 0.9), constrained_layout=True)
        style.apply(ax)
        ax.set_facecolor(style.SURFACE)
        cmap = style.SEQUENTIAL_WIDE_CMAP.copy()
        cmap.set_bad((0, 0, 0, 0))
        cmap.set_under((0, 0, 0, 0))                # 0 (and values below vmin when given): not coloured
        mesh = ax.pcolormesh(fr.lon_corner, fr.lat_corner, np.ma.masked_invalid(fr.values[frames[0]]),
                             shading="flat", cmap=cmap, norm=LogNorm(vmin=vmin, vmax=vmax), zorder=0.5)
        draw_land_and_coast(ax, mask)
        ax.set_xlim(region[0], region[1])
        ax.set_ylim(region[2], region[3])
        ax.set_aspect(aspect)
        ax.set_xlabel("longitude [°E]")
        ax.set_ylabel("latitude [°N]")
        bar = fig.colorbar(mesh, ax=ax, shrink=0.9, pad=0.02)
        bar.set_label(fr.quantity_text, color=style.INK_SECONDARY)
        bar.outline.set_edgecolor(style.BASELINE)
        name = args["title"] or fr.title
        title = ax.set_title("", loc="left", fontsize="medium")

        def draw(n):
            v = np.ma.masked_invalid(fr.values[n])
            mesh.set_array(np.ma.masked_less_equal(v, 0))
            title.set_text(f"{name}\n{fr.labels[n]}")
            return mesh, title

        if output.endswith(".png"):
            draw(frames[0])
            fig.savefig(output, dpi=args["dpi"])
        else:
            anim = FuncAnimation(fig, draw, frames=frames, blit=False)
            if output.endswith(".mp4"):
                if not FFMpegWriter.isAvailable():
                    raise RuntimeError("ffmpeg not available: write a .gif instead")
                writer = FFMpegWriter(fps=args["fps"])
            else:
                writer = PillowWriter(fps=args["fps"])
            anim.save(output, writer=writer, dpi=args["dpi"])
        plt.close(fig)
    fr.drawn = frames
    return fr


def main(argv=None):
    d = DEFAULTS
    p = argparse.ArgumentParser(
        description="Connectivity maps of EnOCH connectivity files (fraction of the released particles, "
                    "log scale), animated over release time or over delay.")
    p.add_argument("paths", nargs="*", default=d["paths"],
                   help="connectivity files or directories holding them (default: .)")
    p.add_argument("--animate", choices=("release", "delay"), default=d["animate"],
                   help="frames: release bins at a fixed delay (default), or delay bins for a fixed source")
    p.add_argument("--delay", type=float,
                   help="release animation, or snapshot with --release-time: delay D [days], the end of a "
                        "delay bin (default: the largest)")
    p.add_argument("--release-time",
                   help="delay animation, or snapshot with --delay: centre of the source window, 'YYYY-MM-DD' "
                        "(default: all release bins with complete data)")
    p.add_argument("--window", type=float,
                   help="source window [days], centred, multiple of the release bin width "
                        "(default: one release bin)")
    p.add_argument("--period", nargs=2, metavar=("FIRST", "LAST"),
                   help="release animation: first and last source times drawn; --average: release bins "
                        "averaged, 'YYYY-MM-DD' (default: all with complete data)")
    p.add_argument("--delays", type=float, nargs=2, metavar=("D0", "D1"),
                   help="delay animation: first and last delays drawn [days] (default: all)")
    p.add_argument("--block", type=int, help="destination block size of the file (default: the smallest)")
    p.add_argument("--quantity", choices=QUANTITIES,
                   help="first_arrival: reached within the delay (default); occupancy: present at that age")
    p.add_argument("--variable",
                   help="map of a destination defined by a condition: map_first_<name>_b<n> (cell of the "
                        "first event, within the largest delay) or map_arrival_<name>_b<n>")
    p.add_argument("--average", action="store_true",
                   help="one map (.png) over every release bin with complete data at the delay "
                        "(within --period if given)")
    p.add_argument("--members", type=int, nargs="+", help="members (default: all found)")
    p.add_argument("--stat", choices=STATS, default=d["stat"],
                   help="ensemble statistic over the members (default: mean)")
    p.add_argument("--label", help="label of the particles (default: the label of the files)")
    p.add_argument("--region", type=float, nargs=4, metavar=("LON0", "LON1", "LAT0", "LAT1"),
                   help="map region [°] (default: extent of the destinations reached + 5 %%)")
    p.add_argument("--grid", help="NEMO mesh_mask or CROCO grid file for land and coastline "
                                  "(default: model cells of the connectivity file)")
    p.add_argument("--vmin", type=float, help="lower end of the colour scale (default: smallest positive value)")
    p.add_argument("--vmax", type=float, help="upper end of the colour scale (default: largest value)")
    p.add_argument("--frame", type=int, default=d["frame"],
                   help="frame written for a .png output (default -1: last)")
    p.add_argument("--fps", type=int, default=d["fps"], help=f"frames per second (default {d['fps']})")
    p.add_argument("--dpi", type=int, default=d["dpi"])
    p.add_argument("--title", help="title (default: label, members, block size)")
    p.add_argument("-o", "--output", default=d["output"],
                   help=f"output .gif, .mp4 or .png (default {d['output']})")
    a = p.parse_args(argv)
    fr = connectivity_figure(paths=a.paths, animate=a.animate, delay=a.delay, release_time=a.release_time,
                             window=a.window, period=a.period, delays=a.delays, block=a.block,
                             quantity=a.quantity, members=a.members, stat=a.stat, label=a.label,
                             region=a.region, grid=a.grid, vmin=a.vmin, vmax=a.vmax, frame=a.frame,
                             fps=a.fps, dpi=a.dpi, title=a.title, output=a.output, variable=a.variable,
                             average=a.average)
    n = len(fr.drawn)
    print(f"wrote {a.output} ({n} frame{'s' if n > 1 else ''})")


if __name__ == "__main__":
    main()
