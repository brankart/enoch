"""Connectivity towards chosen locations, or towards destinations defined by a
condition, as curves of time, from the count files of ``enoch connectivity``
(one PNG figure per location or variable).

    python -m enoch_viz.connectivity_series [paths ...] (--locations FILE | --variable NAME ...)
        [--mode release | delay | both] [--delay DAYS] [--release-time DATE ...]
        [--window DAYS] [--period DATE DATE] [--delays D0 D1] [--block N]
        [--quantity first_arrival | occupancy] [--members M ...]
        [--stat none | mean | median | min | max | pooled] [--label L]
        [--max-distance KM] [--map] [-o connectivity_{name}.png]

Exactly one of ``--locations`` (cell destinations of the maps
``first_arrival_b<n>``, ``occupancy_b<n>``) and ``--variable`` (variables of
dimensions (delay, release), see "Variables" below).

`paths`: connectivity files (one per member and label), or directories
holding them (default: the current directory), as for
``enoch_viz.connectivity``.

Locations: a text file with one location per line, "name lon lat" (the name
may contain spaces; the last two fields are the longitude and latitude in
degrees), or "name, lon, lat"; '#' starts a comment. Each location is
represented by one destination of the file: the nearest destination block (of
``--block`` × ``--block`` model cells) with ocean cells, by great-circle
distance between the location and the block centre; it must be closer than
``--max-distance`` (default: 1.5 × the local width of a block). The figure
gives the block and its distance (and, with ``--map``, draws them). First arrivals in different blocks cannot be
added (a particle may reach both), so a location is a single block: for an
island wider than a block, it is one coastal block, not the whole island.

Quantity: the connectivity of a source window W (release bins b with weights
w_b) towards the destination d, for each member:

    C = Σ_b w_b N(d, b) / Σ_b w_b R(b)

with the same N, R, source window and completeness rule as
``enoch_viz.connectivity`` (fraction of the released particles; N = first
arrivals cumulated over the delay bins up to D, or occupancy at age D).

Variables (``--variable``): the counts of the destinations defined by a
condition (ICONNECT2a), with dimensions (delay, release), one figure per
variable; ``--block``, ``--quantity``, ``--max-distance`` and ``--map`` do
not apply:
- ``holds_<name>``: number of particles for which the condition holds at age
  delay_end(a) (observation at that age). N(D, b) = holds(a_D, b), not
  cumulated: C is the fraction of the released particles for which the
  condition holds at age D (lost particles count as not holding);
- ``event_<name>``: number of particles whose first fulfilment is in delay
  bin a. N(D, b) = Σ_{a ≤ a_D} event(a, b): C is the fraction of the
  released particles that fulfilled the condition within D. Only for
  ``count = "first"`` and ``reset = "none"`` (attributes of the variable):
  with entries or periods, the sum counts several events per particle and is
  not a fraction, so it is refused;
- ``lost``: particles lost with a loss delay in bin a, cumulated as for
  ``event``: fraction of the released particles lost within D.
The same source windows, completeness rule (all particles of the window
followed for D), modes and ensemble statistics as for the locations apply.

Modes (abscissa):
- ``release`` (default): C as a function of the source time (centre of the
  window) at a fixed delay D (``--delay``, default: the largest of the file);
  only the windows whose particles all reached D (default: all of them);
- ``delay``: C as a function of the delay for one source window centred on
  ``--release-time`` (default: all release bins complete for the largest
  delay drawn, equal weights); delays beyond the complete data are not drawn;
- ``both``: the ``release`` curve (solid), with a dashed curve joining it at
  each of a few source times T (``--release-time T1 T2 ...``, at most 6,
  marked by circles on the ensemble curve, or on the members without it):
  for dt from D down to 0, the connectivity of the
  source window centred on T − dt at delay D − dt, drawn at T − dt; dt runs
  over the multiples of the release bin width with D − dt the end of a delay
  bin (delay 0 itself is not stored). At dt = 0 it is the release curve at T.

Members: every member drawn is a thin curve (categorical colours in fixed
order, up to 8 members; with more, thin grey lines). ``--stat`` adds the
ensemble statistic over the members (default: the mean, when there are
several).

Ordinate: logarithmic. C = 0 is drawn at ZERO_FLOOR = 1e-32, far below the
ordinate range, so the curve goes down to the abscissa axis; it is not used
for the default range (smallest and largest positive values drawn).

``--map`` (optional) adds a small map next to the curves: the location
(cross), the destination block (black outline), land in light grey and the
model coastline in black.

All optional parameters have defaults (see `DEFAULTS` and ``--help``).
"""
import argparse
import re
import warnings
from dataclasses import dataclass, field

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon

from . import style
from .coast import crop
from .connectivity import (DAY, QUANTITIES, _parse_time, block_corners, delay_index, find_count_files,
                           mask_from_file, read_bins, usable, window_weights)
from .particles import draw_land_and_coast

DEFAULTS = {
    "paths": ["."],             # current directory
    "locations": None,          # text file "name lon lat" (or variables)
    "variables": None,          # names of (delay, release) variables, e.g. ["holds_deep600"] (or locations)
    "mode": "release",          # abscissa: source time (release), delay, or both
    "delay": None,              # release / both: delay D [days] (default: largest delay of the file)
    "release_times": None,      # delay: one source time; both: 1 to MAX_RELEASE_TIMES (required)
    "window": None,             # source window [days] (default: one release bin)
    "period": None,             # release / both: (first, last) source time drawn (default: all complete)
    "delays": None,             # delay: (first, last) delay drawn [days] (default: all)
    "block": None,              # destination block size (default: the smallest of the file)
    "quantity": "first_arrival",
    "members": None,            # all members found
    "stat": "mean",             # ensemble statistic drawn over the members (if several); "none": not drawn
    "label": None,              # the label of the files (first in alphabetical order if several)
    "max_distance": None,       # [km] (default: 1.5 × the local block width)
    "ylim": None,               # ordinate range (default: positive values drawn)
    "map": False,               # small map of the location and its destination block next to the curves
    "map_size": 4.0,            # width and height of the location map [degrees]
    "dpi": 110,
    "title": None,              # default: location name, label, block size
    "output": "connectivity_{name}.png",
}

STATS = ("none", "mean", "median", "min", "max", "pooled")
ZERO_FLOOR = 1e-32              # zero connectivity drawn at this value (below the ordinate range)
MODES = ("release", "delay", "both")
MAX_RELEASE_TIMES = 6
EARTH_RADIUS_KM = 6371.0


@dataclass
class Location:
    name: str
    lon: float
    lat: float


def read_locations(path):
    """Locations of a text file: "name lon lat" or "name, lon, lat" per line."""
    out = []
    with open(path) as f:
        for n, line in enumerate(f, 1):
            line = line.split("#", 1)[0].strip()
            if not line:
                continue
            parts = [p.strip() for p in line.split(",")] if "," in line else line.rsplit(None, 2)
            try:
                if len(parts) != 3 or not parts[0]:
                    raise ValueError
                out.append(Location(parts[0], float(parts[1]), float(parts[2])))
            except ValueError:
                raise ValueError(f"{path}, line {n}: expected 'name lon lat', got '{line}'") from None
    if not out:
        raise ValueError(f"{path}: no location")
    names = [l.name for l in out]
    if len(set(names)) != len(names):
        raise ValueError(f"{path}: duplicate location names")
    return out


def distance_km(lon0, lat0, lon, lat):
    """Great-circle distance [km] (haversine, sphere of radius 6371 km)."""
    p0, p, dl = np.deg2rad(lat0), np.deg2rad(lat), np.deg2rad(np.asarray(lon) - lon0)
    h = np.sin(0.5 * (p - p0)) ** 2 + np.cos(p0) * np.cos(p) * np.sin(0.5 * dl) ** 2
    return 2 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


@dataclass
class Destination:
    j: int
    i: int
    lon: float                 # block centre
    lat: float
    distance_km: float         # from the location
    lon_corner: np.ndarray     # (4,) outline of the block
    lat_corner: np.ndarray


def choose_destination(loc, lon, lat, ocean, lonc, latc, max_distance=None):
    """Nearest destination block with ocean cells (see the module documentation)."""
    d = distance_km(loc.lon, loc.lat, lon, lat)
    j0, i0 = np.unravel_index(np.argmin(d), d.shape)            # nearest block, land or ocean
    if max_distance is None:
        ny, nx = lon.shape
        nb = [(j0 + dj, i0 + di) for dj, di in ((0, 1), (0, -1), (1, 0), (-1, 0))
              if 0 <= j0 + dj < ny and 0 <= i0 + di < nx]
        width = np.mean([distance_km(lon[j0, i0], lat[j0, i0], lon[q], lat[q]) for q in nb])
        max_distance = 1.5 * width
    dd = np.where(ocean, d, np.inf)
    j, i = np.unravel_index(np.argmin(dd), dd.shape)
    if not np.isfinite(dd[j, i]) or dd[j, i] > max_distance:
        raise ValueError(f"{loc.name}: no destination block with ocean cells within {max_distance:.1f} km "
                         f"(nearest: {dd[j, i]:.1f} km); give --max-distance or a larger --block")
    cl = np.array([lonc[j, i], lonc[j, i + 1], lonc[j + 1, i + 1], lonc[j + 1, i]])
    ct = np.array([latc[j, i], latc[j, i + 1], latc[j + 1, i + 1], latc[j + 1, i]])
    return Destination(int(j), int(i), float(lon[j, i]), float(lat[j, i]), float(dd[j, i]), cl, ct)


def read_series(path, quantity, block, dest, ndelay):
    """Counts N(delay index, release bin, location) as float64 at the destinations
    `dest` [(j, i), ...], for the delay indices 0 .. ndelay − 1, cumulated over
    the delay bins for first_arrival; and released R(release bin). Each stored
    (delay, release) map is read once for all locations."""
    name = f"{quantity}_b{block}"
    jj = np.array([d[0] for d in dest])
    ii = np.array([d[1] for d in dest])
    with xr.open_dataset(path, decode_times=False) as ds:
        if name not in ds:
            raise ValueError(f"{path}: no variable {name}")
        var = ds[name].transpose("delay", "release", ...)
        out = np.zeros((ndelay, var.shape[1], len(dest)))
        for a in range(ndelay):
            out[a] = var.isel(delay=a).values[:, jj, ii]
        released = ds["released"].values.astype(float)
    if quantity == "first_arrival":
        out = np.cumsum(out, axis=0)
    return out, released


def ensemble_curve(num, den, stat):
    """Statistic over members (axis 0) of num/den; None for "none"."""
    if stat == "none":
        return None
    if stat == "pooled":
        return num.sum(axis=0) / den.sum(axis=0)
    return {"mean": np.mean, "median": np.median, "min": np.min, "max": np.max}[stat](num / den, axis=0)


@dataclass
class Curve:
    x: np.ndarray              # source times [s] (release) or delays [s]
    members: np.ndarray        # (member, x) fractions
    stat: np.ndarray           # (x,) or None
    source: str = ""           # description of the source window (delay curves)
    t_source: float = np.nan   # centre of the source window [s] (delay curves); mode both: T
    delay: np.ndarray = None   # mode both: delay D − dt of each point [s]


@dataclass
class Variable:
    name: str                  # variable of the file, dimensions (delay, release)
    kind: str                  # "holds", "event" or "lost"
    cumulate: bool             # counts per delay bin (event, lost): cumulated over the delays
    condition: str = ""        # condition of the destination (holds, event)


def variable_info(path, name):
    """Variable of dimensions (delay, release) drawn by --variable (see the
    module documentation); ValueError if it is absent or not a fraction."""
    with xr.open_dataset(path, decode_times=False) as ds:
        avail = sorted(v for v in ds.data_vars if set(ds[v].dims) == {"delay", "release"}
                       and (v == "lost" or v.startswith(("holds_", "event_"))))
        if name not in avail:
            raise ValueError(f"{path}: no variable {name} of dimensions (delay, release) that can be drawn "
                             f"(available: {', '.join(avail) or 'none'})")
        attrs = ds[name].attrs
    if name == "lost":
        return Variable(name, "lost", True)
    kind = name.split("_", 1)[0]
    cond = str(attrs.get("condition", ""))
    if kind == "event":
        count, reset = str(attrs.get("count", "first")), str(attrs.get("reset", "none"))
        if count != "first" or reset != "none":
            raise ValueError(f"{name}: count = '{count}', reset = '{reset}': the events cumulated over the "
                             "delays are not a fraction of the released particles (only count = 'first' "
                             "and reset = 'none' can be drawn)")
    return Variable(name, kind, kind == "event", cond)


def read_variable_series(path, variables, ndelay):
    """Counts N(delay index, release bin, variable) as float64 for the delay
    indices 0 .. ndelay − 1, cumulated over the delay bins for event and lost;
    and released R(release bin)."""
    with xr.open_dataset(path, decode_times=False) as ds:
        nb = ds.sizes["release"]
        out = np.zeros((ndelay, nb, len(variables)))
        for q, v in enumerate(variables):
            c = ds[v.name].transpose("delay", "release").values[:ndelay].astype(float)
            out[..., q] = np.cumsum(c, axis=0) if v.cumulate else c
        released = ds["released"].values.astype(float)
    return out, released


@dataclass
class Series:
    location: Location = None
    destination: Destination = None
    release: Curve = None      # release / both
    delays: list = field(default_factory=list)   # delay / both: Curve per source time
    variable: Variable = None  # --variable instead of a location

    @property
    def name(self):
        return self.variable.name if self.variable is not None else self.location.name


@dataclass
class SeriesSet:
    series: list
    members: list
    label: str
    block: int                 # None for variables
    delay_s: float             # D of the release curves
    window_s: float            # width of the source window [s]
    time_units: str
    quantity: str
    stat: str
    mode: str
    mask: object               # LandMask of the model cells (None for variables)


def compute_series(paths=None, locations=None, mode="release", delay=None, release_times=None, window=None,
                   period=None, delays=None, block=None, quantity="first_arrival", members=None, stat="mean",
                   label=None, max_distance=None, variables=None):
    """Curves of every location, or of every variable (see the module documentation)."""
    if mode not in MODES:
        raise ValueError(f"mode must be one of {MODES}, got {mode}")
    if quantity not in QUANTITIES:
        raise ValueError(f"quantity must be one of {QUANTITIES}, got {quantity}")
    if stat not in STATS:
        raise ValueError(f"stat must be one of {STATS}, got {stat}")
    if bool(locations) == bool(variables):
        raise ValueError("give either locations (--locations FILE) or variables (--variable NAME ...)")
    if variables:
        variables = list(variables)
        if len(set(variables)) != len(variables):
            raise ValueError(f"duplicate variables: {variables}")
        if block is not None or max_distance is not None:
            raise ValueError("--block and --max-distance apply to locations, not to --variable")
    if isinstance(locations, str):
        locations = read_locations(locations)
    release_times = list(release_times or [])
    if mode == "delay" and len(release_times) > 1:
        raise ValueError("mode delay: one --release-time at most (use mode both for several)")
    if mode == "both" and not 1 <= len(release_times) <= MAX_RELEASE_TIMES:
        raise ValueError(f"mode both: give 1 to {MAX_RELEASE_TIMES} --release-time")
    if mode == "release" and release_times:
        raise ValueError("mode release: --release-time is not used (use mode delay or both)")
    if mode == "both" and delays is not None:
        raise ValueError("mode both: --delays is not used (the dashed curves go from delay D down)")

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
    if variables:
        vinfo = [variable_info(files[0], v) for v in variables]
        for f in files[1:]:
            for v in variables:
                variable_info(f, v)
        block, mask = None, None
    else:
        if not bins.blocks:
            raise ValueError(f"{files[0]}: no cell destination (destination = 'none'); use --variable")
        block = bins.blocks[0] if block is None else int(block)
        if block not in bins.blocks:
            raise ValueError(f"block {block} not in the file (available: {bins.blocks or 'none'})")
        if 1 not in bins.blocks:
            raise ValueError("the file has no block size 1: cell corners unknown")
        if quantity == "occupancy":
            with xr.open_dataset(files[0], decode_times=False) as ds:
                if f"occupancy_b{block}" not in ds:
                    raise ValueError(f"{files[0]}: no occupancy (run enoch connectivity with occupancy = true)")

    w = window_weights(window, bins.release_bin_s)
    k = (len(w) - 1) // 2
    nb, nd = bins.release_start.size, bins.delay_end.size
    centre = 0.5 * (bins.release_start + bins.release_end)
    with xr.open_dataset(files[0], decode_times=False) as ds:
        released0 = ds["released"].values
        if not variables:
            lon = ds[f"lon_b{block}"].values.astype(float)
            lat = ds[f"lat_b{block}"].values.astype(float)
            ocean = ds[f"ocean_cells_b{block}"].values > 0
    if not variables:
        mask = mask_from_file(files[0], 1)
        lonc, latc = block_corners(mask.lon_corner, block), block_corners(mask.lat_corner, block)
        dests = [choose_destination(loc, lon, lat, ocean, lonc, latc, max_distance) for loc in locations]

    # delay indices drawn
    a_rel = nd - 1 if delay is None else delay_index(bins, delay)
    dsel = list(range(nd))
    if delays is not None:
        d0, d1 = sorted(delays)
        dsel = [a for a in dsel if d0 * DAY - 1e-6 <= bins.delay_end[a] <= d1 * DAY + 1e-6]
        if not dsel:
            raise ValueError(f"no delay bin ends within {d0}–{d1} days")
    need = max(dsel) + 1 if mode == "delay" else a_rel + 1

    if variables:
        reads = [read_variable_series(f, vinfo, need) for f in files]
        series = [Series(variable=v) for v in vinfo]
    else:
        reads = [read_series(f, quantity, block, [(d.j, d.i) for d in dests], need) for f in files]
        series = [Series(loc, dest) for loc, dest in zip(locations, dests)]
    num = np.stack([c for c, _ in reads])                              # (member, delay, release bin, location)
    rel = np.stack([r for _, r in reads])                              # (member, release bin)

    if mode in ("release", "both"):
        ok = usable(bins, bins.delay_end[a_rel]) & (released0 > 0)
        frames = [b for b in range(k, nb - k) if ok[b - k:b + k + 1].all()]
        if period is not None:
            t0, t1 = (_parse_time(p, bins.time_units) for p in period)
            frames = [b for b in frames if min(t0, t1) <= centre[b] <= max(t0, t1)]
        if not frames:
            raise ValueError("no source window with complete data for this delay and period")
        n = np.stack([[w @ num[m, a_rel, b - k:b + k + 1] for b in frames] for m in range(len(files))])
        r = np.stack([[w @ rel[m, b - k:b + k + 1] for b in frames] for m in range(len(files))])
        for q, s in enumerate(series):
            s.release = Curve(centre[frames], n[..., q] / r, ensemble_curve(n[..., q], r, stat))

    if mode == "both":
        complete = [b for b in range(k, nb - k) if ok[b - k:b + k + 1].all()]
        for t_text in release_times:
            t = _parse_time(t_text, bins.time_units)
            bt = int(np.argmin(np.abs(centre - t)))
            if not (bins.release_start.min() <= t <= bins.release_end.max()) or bt not in complete:
                raise ValueError(f"{t_text}: not a source time of the release curve (complete data at "
                                 f"delay {bins.delay_end[a_rel] / DAY:g} d)")
            # dashed curve: for dt = D − delay_end(a) ≥ 0, a multiple of the release bin width, the
            # source window centred on T − dt at delay D − dt, drawn at T − dt
            pts = []
            for a in range(a_rel, -1, -1):
                q = (bins.delay_end[a_rel] - bins.delay_end[a]) / bins.release_bin_s
                if abs(q - round(q)) > 1e-6:
                    continue
                b = bt - int(round(q))
                if b - k < 0:
                    break
                if usable(bins, bins.delay_end[a])[b - k:b + k + 1].all() and (released0[b - k:b + k + 1] > 0).all():
                    pts.append((b, a))
            pts.reverse()                                                 # increasing source time
            n = np.stack([[w @ num[m, a, b - k:b + k + 1] for b, a in pts] for m in range(len(files))])
            r = np.stack([[w @ rel[m, b - k:b + k + 1] for b, a in pts] for m in range(len(files))])
            src = f"release {_date(centre[bt], bins.time_units)} ± {0.5 * w.sum() * bins.release_bin_s / DAY:g} d"
            for q, s in enumerate(series):
                s.delays.append(Curve(centre[[b for b, _ in pts]], n[..., q] / r,
                                      ensemble_curve(n[..., q], r, stat), src, centre[bt],
                                      bins.delay_end[[a for _, a in pts]]))

    if mode == "delay":
        times = release_times or [None]
        for t_text in times:
            if t_text is None:
                ok = usable(bins, bins.delay_end[dsel[-1]]) & (released0 > 0)
                rbins = np.flatnonzero(ok)
                if rbins.size == 0:
                    raise ValueError("no release bin with complete data for these delays")
                ww = np.ones(rbins.size)
                src = f"release {_date(bins.release_start[rbins[0]], bins.time_units)} – " \
                      f"{_date(bins.release_end[rbins[-1]], bins.time_units)}"
                tc = np.nan
                adraw = dsel
            else:
                t = _parse_time(t_text, bins.time_units)
                b = int(np.argmin(np.abs(centre - t)))
                if not (bins.release_start.min() <= t <= bins.release_end.max()) or b - k < 0 or b + k >= nb \
                        or not (released0[b - k:b + k + 1] > 0).all():
                    raise ValueError(f"source window around {t_text} is outside the data")
                rbins, ww = np.arange(b - k, b + k + 1), w
                adraw = [a for a in dsel if usable(bins, bins.delay_end[a])[rbins].all()]
                if not adraw:
                    raise ValueError(f"source window around {t_text}: no delay with complete data")
                tc = centre[b]
                src = f"release {_date(tc, bins.time_units)} ± {0.5 * w.sum() * bins.release_bin_s / DAY:g} d"
            n = np.einsum("r,mard->mad", ww, num[:, adraw][:, :, rbins])    # (member, delay, location)
            r = rel[:, rbins] @ ww                                        # (member,)
            for q, s in enumerate(series):
                s.delays.append(Curve(bins.delay_end[adraw], n[..., q] / r[:, None],
                                      ensemble_curve(n[..., q], r[:, None], stat), src, tc))

    return SeriesSet(series, members, label, block, bins.delay_end[a_rel], w.sum() * bins.release_bin_s,
                     bins.time_units, quantity, stat if len(members) > 1 else "none", mode, mask)


def _date(seconds, units):
    return str(_datetime(seconds, units))[:10]


def _datetime(seconds, units):
    """numpy datetime64 of `seconds` since the origin of `units` (calendar ignored)."""
    head, sep, origin = units.partition(" since ")
    if not sep or head.strip() != "seconds":
        raise ValueError(f"cannot interpret dates with time units '{units}'")
    t0 = np.datetime64(origin.strip().replace(" ", "T"), "s")
    return t0 + np.round(np.asarray(seconds, float)).astype("timedelta64[s]")


def file_name(pattern, name):
    """Output path of a location: `pattern` with {name} replaced by the name
    (spaces → '_', other characters than letters, digits, '-', '_' removed)."""
    safe = re.sub(r"[^A-Za-z0-9_\-]", "", name.replace(" ", "_")) or "location"
    return pattern.replace("{name}", safe)


def _member_styles(members):
    if len(members) <= len(style.CATEGORICAL):
        return [dict(color=style.CATEGORICAL[n], linewidth=0.9) for n in range(len(members))]
    return [dict(color=style.INK_MUTED, linewidth=0.5, alpha=0.6) for _ in members]


def floor_zeros(y):
    """Values drawn: C = 0 replaced by ZERO_FLOOR (NaN kept: no data)."""
    return np.where(np.isfinite(y) & (y <= 0), ZERO_FLOOR, y)


def default_ylim(curves):
    """Ordinate range from the positive values of the curves (zeros excluded):
    smallest / 1.5 to min(1, largest × 1.5); None if there is none."""
    vals = np.concatenate([np.ravel(v) for v in curves])
    vals = vals[np.isfinite(vals) & (vals > 0)]
    if not vals.size:
        return None
    return vals.min() / 1.5, min(1.0, vals.max() * 1.5)


def series_figure(ss, s, output, ylim=None, show_map=False, map_size=4.0, dpi=110, title=None):
    """One PNG figure for the Series `s` of the SeriesSet `ss`."""
    mstyle = _member_styles(ss.members)
    stat_style = dict(color=style.INK_PRIMARY, linewidth=1.8)
    v = s.variable
    if v is not None:
        show_map = False                                                  # no location for a variable
        word = "within" if v.cumulate else "at age"
        ylabel = {"holds": "fraction of released particles for which\nthe condition holds",
                  "event": "fraction of released particles that\nfulfilled the condition",
                  "lost": "fraction of released particles lost"}[v.kind]
    else:
        word = "within" if ss.quantity == "first_arrival" else "at age"
        ylabel = ("fraction of released particles that reached the destination" if ss.quantity == "first_arrival"
                  else "fraction of released particles in the destination")
    win = f"source window {ss.window_s / DAY:g} d"
    with plt.rc_context(style.rc()):
        fig = plt.figure(figsize=(9.6, 4.4) if show_map else (7.6, 4.4), constrained_layout=True)
        gs = fig.add_gridspec(1, 2, width_ratios=[3.0, 1.0]) if show_map else fig.add_gridspec(1, 1)
        ax = fig.add_subplot(gs[0])
        style.apply(ax)
        ax.set_yscale("log", nonpositive="mask")
        handles = []
        positive = []

        def line(x, y, linestyle, st):
            # zeros drawn at ZERO_FLOOR (below the axis: the curve goes down to it), not used for the range
            ax.plot(x, floor_zeros(y), linestyle=linestyle, **st)
            positive.append(y)

        def plot(x, curve, linestyle="-"):
            for m in range(curve.members.shape[0]):
                line(x, curve.members[m], linestyle, mstyle[m])
            if curve.stat is not None:
                line(x, curve.stat, linestyle, stat_style)

        if ss.mode in ("release", "both"):
            x = _datetime(s.release.x, ss.time_units)
            plot(x, s.release)
            locator = mdates.AutoDateLocator()
            ax.xaxis.set_major_locator(locator)
            ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(locator))
            ax.set_xlabel("source time (centre of the source window)")
            sub = f"{win} · {word} {ss.delay_s / DAY:g} d"
            if ss.mode == "both":
                for c in s.delays:
                    plot(_datetime(c.x, ss.time_units), c, linestyle="--")
                    # T marked on the release curves: on the ensemble curve if drawn, else on the members
                    k = np.flatnonzero(np.abs(s.release.x - c.t_source) < 1.0)
                    if k.size:
                        ys = [s.release.stat[k[0]]] if s.release.stat is not None \
                            else list(s.release.members[:, k[0]])
                        ys = list(floor_zeros(np.array(ys)))
                        ax.plot([_datetime(c.t_source, ss.time_units)] * len(ys), ys, "o", markersize=8,
                                markerfacecolor=style.SURFACE, markeredgecolor=style.INK_PRIMARY, zorder=5)
                sub += f" (solid); dashed, towards each marked time T: source T − dt {word} " \
                       f"{ss.delay_s / DAY:g} d − dt"
                handles += [Line2D([], [], color=style.INK_SECONDARY, linestyle="-",
                                   label=f"{word} {ss.delay_s / DAY:g} d"),
                            Line2D([], [], color=style.INK_SECONDARY, linestyle="--",
                                   label=f"{word} {ss.delay_s / DAY:g} d − dt")]
        else:
            c = s.delays[0]
            plot(c.x / DAY, c)
            ax.set_xlabel("delay since release [days]")
            sub = f"{c.source} · {word} the delay"
        if len(ss.members) <= len(style.CATEGORICAL):
            handles = [Line2D([], [], label=f"member {m}", **mstyle[n]) for n, m in enumerate(ss.members)] + handles
        else:
            handles = [Line2D([], [], label=f"members ({len(ss.members)})", **mstyle[0])] + handles
        if ss.stat != "none":
            handles.insert(len(ss.members) if len(ss.members) <= len(style.CATEGORICAL) else 1,
                           Line2D([], [], label=f"{ss.stat} of members", **stat_style))
        ax.legend(handles=handles, loc="best")
        ax.set_ylabel(ylabel)
        lim = ylim if ylim is not None else default_ylim(positive)
        if lim is not None:
            ax.set_ylim(*lim)
        d = s.destination
        if v is not None:
            name = title or f"{v.name} · {ss.label}"
            where = f"\ncondition: {v.condition}" if v.condition else ""
        else:
            name = title or f"{s.location.name} · {ss.label} · blocks of {ss.block}×{ss.block} cells"
            where = "" if show_map else (f"\ndestination block {d.lon:.2f}°E {d.lat:.2f}°N, {d.distance_km:.1f} "
                                         f"km from {s.location.lon:g}°E {s.location.lat:g}°N")
        ax.set_title(f"{name}\n{sub}{where}", loc="left", fontsize="medium")
        if not show_map:
            fig.savefig(output, dpi=dpi)
            plt.close(fig)
            return

        mp = fig.add_subplot(gs[1])
        style.apply(mp)
        mp.grid(False)
        half = 0.5 * map_size
        region = (s.location.lon - half, s.location.lon + half, s.location.lat - half, s.location.lat + half)
        draw_land_and_coast(mp, crop(ss.mask, region))
        mp.add_patch(Polygon(np.c_[d.lon_corner, d.lat_corner], closed=True, fill=False,
                             edgecolor=style.INK_PRIMARY, linewidth=1.5, zorder=4))
        mp.plot(s.location.lon, s.location.lat, "+", color=style.INK_PRIMARY, markersize=10, zorder=5)
        mp.set_xlim(region[0], region[1])
        mp.set_ylim(region[2], region[3])
        mp.set_aspect(1 / np.cos(np.deg2rad(s.location.lat)))
        mp.set_xlabel("longitude [°E]")
        mp.set_ylabel("latitude [°N]")
        mp.set_title(f"location (+) {s.location.lon:g}°E {s.location.lat:g}°N\n"
                     f"destination block {d.lon:.2f}°E {d.lat:.2f}°N\n({d.distance_km:.1f} km away)",
                     loc="left", fontsize="small", color=style.INK_SECONDARY)
        fig.savefig(output, dpi=dpi)
        plt.close(fig)


def series_figures(paths=None, locations=None, mode=None, delay=None, release_times=None, window=None,
                   period=None, delays=None, block=None, quantity=None, members=None, stat=None, label=None,
                   max_distance=None, ylim=None, map=None, map_size=None, dpi=None, title=None, output=None,
                   variables=None):
    """Write one PNG per location or variable. Unset arguments take the values
    of `DEFAULTS`. Returns (SeriesSet, list of the files written)."""
    if variables and (quantity is not None or map):
        raise ValueError("--quantity and --map apply to locations, not to --variable")
    args = dict(DEFAULTS)
    args.update({k: v for k, v in dict(paths=paths, locations=locations, mode=mode, delay=delay,
                                       release_times=release_times, window=window, period=period,
                                       delays=delays, block=block, quantity=quantity, members=members,
                                       stat=stat, label=label, max_distance=max_distance, ylim=ylim,
                                       map=map, map_size=map_size, dpi=dpi, title=title,
                                       output=output, variables=variables).items() if v is not None})
    out = args["output"]
    if not out.endswith(".png"):
        raise ValueError(f"output must end with .png: {out}")
    if args["ylim"] is not None and not 0 < args["ylim"][0] < args["ylim"][1]:
        raise ValueError(f"ylim must be 0 < YMIN < YMAX, got {args['ylim']}")
    ss = compute_series(args["paths"], args["locations"], args["mode"], args["delay"], args["release_times"],
                        args["window"], args["period"], args["delays"], args["block"], args["quantity"],
                        args["members"], args["stat"], args["label"], args["max_distance"], args["variables"])
    if "{name}" not in out and len(ss.series) > 1:
        raise ValueError("several locations or variables: the output must contain {name}")
    written = []
    for s in ss.series:
        path = file_name(out, s.name)
        if path in written:
            raise ValueError(f"two locations give the same file name {path}")
        series_figure(ss, s, path, args["ylim"], args["map"], args["map_size"], args["dpi"], args["title"])
        written.append(path)
    return ss, written


def main(argv=None):
    d = DEFAULTS
    p = argparse.ArgumentParser(
        description="Connectivity towards chosen locations, or (delay, release) variables of destinations "
                    "defined by a condition, as curves of source time or delay (fraction of the released "
                    "particles, log scale), one PNG per location or variable.")
    p.add_argument("paths", nargs="*", default=d["paths"],
                   help="connectivity files or directories holding them (default: .)")
    target = p.add_mutually_exclusive_group(required=True)
    target.add_argument("--locations", help="text file, one location per line: 'name lon lat'")
    target.add_argument("--variable", nargs="+", dest="variables", metavar="NAME",
                        help="variables of dimensions (delay, release): holds_<name> (condition holds at "
                             "age D), event_<name> (fulfilled within D, cumulated), lost (lost within D)")
    p.add_argument("--mode", choices=MODES, default=d["mode"],
                   help="abscissa: source time at a fixed delay (release, default), delay for a fixed "
                        "source window (delay), or the release curve joined by dashed curves at a few "
                        "source times (both)")
    p.add_argument("--delay", type=float,
                   help="release / both: delay D [days], the end of a delay bin (default: the largest)")
    p.add_argument("--release-time", nargs="+", dest="release_times",
                   help="delay: centre of the source window, 'YYYY-MM-DD' (default: all release bins with "
                        f"complete data); both: 1 to {MAX_RELEASE_TIMES} source times (required)")
    p.add_argument("--window", type=float,
                   help="source window [days], centred, multiple of the release bin width "
                        "(default: one release bin)")
    p.add_argument("--period", nargs=2, metavar=("FIRST", "LAST"),
                   help="release / both: first and last source times, 'YYYY-MM-DD' (default: all complete)")
    p.add_argument("--delays", type=float, nargs=2, metavar=("D0", "D1"),
                   help="delay: first and last delays drawn [days] (default: all)")
    p.add_argument("--block", type=int, help="destination block size of the file (default: the smallest)")
    p.add_argument("--quantity", choices=QUANTITIES,
                   help="locations: first_arrival: reached within the delay (default); occupancy: present "
                        "at that age")
    p.add_argument("--members", type=int, nargs="+", help="members drawn (default: all found)")
    p.add_argument("--stat", choices=STATS, default=d["stat"],
                   help="ensemble statistic drawn over the members, if several (default: mean)")
    p.add_argument("--label", help="label of the particles (default: the label of the files)")
    p.add_argument("--max-distance", type=float,
                   help="largest distance [km] between a location and its destination block centre "
                        "(default: 1.5 × the local block width)")
    p.add_argument("--ylim", type=float, nargs=2, metavar=("YMIN", "YMAX"),
                   help="ordinate range (default: the positive values drawn)")
    p.add_argument("--map", action="store_true",
                   help="add a small map of the location and its destination block (default: no map)")
    p.add_argument("--map-size", type=float, default=d["map_size"],
                   help=f"width of the location map [degrees] (default {d['map_size']:g})")
    p.add_argument("--dpi", type=int, default=d["dpi"])
    p.add_argument("--title", help="title (default: location, label, block size)")
    p.add_argument("-o", "--output", default=d["output"],
                   help=f"output .png, {{name}} replaced by the location or variable name "
                        f"(default {d['output']})")
    a = p.parse_args(argv)
    ss, written = series_figures(paths=a.paths, locations=a.locations, mode=a.mode, delay=a.delay,
                                 release_times=a.release_times, window=a.window, period=a.period,
                                 delays=a.delays, block=a.block, quantity=a.quantity, members=a.members,
                                 stat=a.stat, label=a.label, max_distance=a.max_distance, ylim=a.ylim,
                                 map=a.map, map_size=a.map_size, dpi=a.dpi, title=a.title, output=a.output,
                                 variables=a.variables)
    for s, path in zip(ss.series, written):
        if s.variable is not None:
            print(f"{s.variable.name}: {s.variable.condition or s.variable.kind} -> {path}")
            continue
        d = s.destination
        print(f"{s.location.name}: block ({d.j}, {d.i}) of {ss.block}×{ss.block} cells, centre "
              f"{d.lon:.3f}°E {d.lat:.3f}°N, {d.distance_km:.1f} km away -> {path}")


if __name__ == "__main__":
    main()
