"""Distributions of the arrival time and arrival depth at a destination defined
by a condition (e.g. an area), from the files of ``enoch connectivity``.

    python -m enoch_viz.arrival [paths ...] --destination NAME
        [--release-time DATE ... | --average] [--window DAYS] [--period DATE DATE]
        [--max-delay DAYS] [--plots time depth joint] [--depth-step M] [--depth-max M]
        [--delay-step DAYS] [--conditional] [--members M ...] [--stat median | mean]
        [--vmin V] [--vmax V] [--no-markers]
        [-o arrival_{name}_{date}.png]

The destination is one written with ``count = "first"`` and no reset, e.g.

    [destinations]
    tromelin_area = { condition = "in tromelin", table = true }

An event is the first fulfilment of the condition (for an area: the first
entry into its ocean cells). For one member and a source window W (release
bins b with weights w_b; R = Σ_b w_b released(b)):

- **Arrival time** (``time``, from ``event_<name>(delay, release)``, no table
  needed): cumulative distribution at the ends D of the delay bins,

      F(D) = Σ_b w_b Σ_{a: delay_end(a) ≤ D} event(a, b) / R,

  the fraction of the released particles that arrived within D (a "defective"
  CDF: its limit is the fraction that ever arrives within the largest delay).
- **Arrival depth** (``depth``, from the per-particle table: ``<name>_time``,
  ``<name>_depth``, ``particle_release_time``; ``table = true``): density over
  depth bins of width Δz of the events within the largest delay drawn,

      p(z) = Σ_b w_b n(z, b) / (R Δz)   [1/m],

  so that Σ p Δz = F(D_max). Depth is positive down; a negative depth (particle
  above z = 0 when the free surface is raised) is counted in the first bin.
- **Joint** (``joint``, table): fraction of the released particles per bin
  of (delay, depth) (delay bins of ``--delay-step``, a multiple of the delay
  bin of the file), shown for the ensemble statistic.

``--conditional`` divides instead by the number of events within the largest
delay drawn (per member and window): F then ends at 1 and Σ p Δz = 1 (the
distribution among the particles that arrived).

Delays of the table events follow the delay bins of the Julia code (bin
⌈τ/Δ − 1e-9⌉, τ = |t_event − t_release|), so the table reproduces
``event_<name>`` exactly; release bins are [release_start, release_end).
Only complete data are used: every release bin of a window must have all
its particles followed for the largest delay drawn (as in
``enoch_viz.connectivity``). Source windows: ``--release-time`` (one figure
per date; window ``--window`` days centred on the closest release bin, half
weights at the ends for an even number of bins), or ``--average`` (every
release bin with complete data, within ``--period``).

Ensemble: one thin curve per member and the pointwise ``--stat`` over the
members (median by default; a pointwise median of CDFs is again a CDF).
"""
import argparse
import math
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.colors import LogNorm

from . import style
from .connectivity import (DAY, _parse_time, delay_index, find_count_files, read_bins, usable,
                           window_weights)
from .particles import _date_string

DEFAULTS = {
    "paths": ["."],
    "destination": None,        # name of the destination (event_<name>)
    "release_time": None,       # list of centres of source windows (dates)
    "window": None,             # source window [days] (default: one release bin)
    "average": False,           # one window: every release bin with complete data
    "period": None,             # --average: (first, last) release times
    "max_delay": None,          # largest delay drawn [days] (default: the largest of the file)
    "plots": ["time", "depth"],
    "depth_step": None,         # [m] (default: a round step giving about 40 bins)
    "depth_max": None,          # [m] (default: deepest event, rounded up)
    "delay_step": None,         # joint: [days], multiple of the delay bin (default: about 40 bins)
    "conditional": False,       # normalise by the events instead of the released particles
    "members": None,
    "stat": "median",
    "label": None,
    "vmin": None,               # joint: colour scale limits (default: smallest and largest positive value)
    "vmax": None,
    "markers": True,            # time panel: a marker per point when there are at most 40 points
    "dpi": 110,
    "output": "arrival_{name}_{date}.png",
}
STATS = ("median", "mean")
PLOTS = ("time", "depth", "joint")


def destination_check(path, name):
    """Condition of destination `name`; ValueError unless event_<name> is a
    (delay, release) count of first events without reset."""
    with xr.open_dataset(path, decode_times=False) as ds:
        v = f"event_{name}"
        if v not in ds:
            avail = sorted(k[len("event_"):] for k in ds.data_vars
                           if k.startswith("event_") and not k.startswith("event_period_"))
            raise ValueError(f"{path}: no destination {name} (available: {', '.join(avail) or 'none'})")
        if set(ds[v].dims) != {"delay", "release"}:
            raise ValueError(f"{path}: {v} has dimensions {ds[v].dims}")
        a = ds[v].attrs
        if str(a.get("count", "first")) != "first" or str(a.get("reset", "none")) != "none":
            raise ValueError(f"{name}: count = {a.get('count')}, reset = {a.get('reset')}: "
                             "distributions need first events (count = \"first\", no reset)")
        return str(a.get("condition", ""))


def has_table(path, name):
    with xr.open_dataset(path, decode_times=False) as ds:
        return all(n in ds and ds[n].dims == ("particle",)
                   for n in (f"{name}_time", f"{name}_depth", "particle_release_time"))


def read_events(path, name):
    """Counts event(a, b) (delay, release) and released(b)."""
    with xr.open_dataset(path, decode_times=False) as ds:
        return (ds[f"event_{name}"].transpose("delay", "release").values.astype(float),
                ds["released"].values.astype(float))


def read_table(path, name):
    """Table events: release bin b (0-based; −1 outside), delay bin a (1-based,
    Julia rule; 0 beyond max_delay_s), depth [m]."""
    with xr.open_dataset(path, decode_times=False) as ds:
        if str(ds.attrs.get("trajectories.advection.direction", "forward")) != "forward":
            raise ValueError(f"{path}: the table is used for forward runs only")
        t = ds[f"{name}_time"].values.astype(float)
        has = np.isfinite(t)
        t = t[has]
        rt = ds["particle_release_time"].values.astype(float)[has]
        z = ds[f"{name}_depth"].values.astype(float)[has]
        rs, re_ = ds["release_start"].values.astype(float), ds["release_end"].values.astype(float)
        dbin = float(ds.attrs["connectivity.delay_bin_s"])
        dmax = float(ds.attrs["connectivity.max_delay_s"])
        nd = ds["delay_end"].size
    tau = np.abs(t - rt)
    a = np.clip(np.ceil(tau / dbin - 1e-9), 1, nd).astype(np.int64)
    a[tau > dmax * (1 + 1e-12)] = 0
    b = np.searchsorted(rs, rt, side="right") - 1
    bad = (b < 0) | (rt >= re_[np.clip(b, 0, rs.size - 1)])
    b[bad] = -1
    return b, a, z


def _nice(x):
    """Round step 1, 2 or 5 × 10^k ≥ x."""
    if x <= 0:
        return 1.0
    e = 10 ** math.floor(math.log10(x))
    return next(m * e for m in (1, 2, 5, 10) if m * e >= x - 1e-12)


def _windows(bins, released0, release_times, window, average, period, a_max):
    """Source windows: list of (date text, release bins, weights)."""
    ok = usable(bins, bins.delay_end[a_max]) & (released0 > 0)
    centre = 0.5 * (bins.release_start + bins.release_end)
    if average:
        if release_times:
            raise ValueError("--average uses every release bin with complete data, not --release-time")
        sel = ok.copy()
        if period is not None:
            t0, t1 = (_parse_time(p, bins.time_units) for p in period)
            sel &= (centre >= min(t0, t1)) & (centre <= max(t0, t1))
        rb = np.flatnonzero(sel)
        if rb.size == 0:
            raise ValueError("no release bin with complete data for this delay and period")
        return [("all", rb, np.ones(rb.size))]
    if not release_times:
        raise ValueError("give --release-time DATE [DATE ...] or --average")
    w = window_weights(window, bins.release_bin_s)
    k = (len(w) - 1) // 2
    out = []
    for text in release_times:
        t = _parse_time(text, bins.time_units)
        b = int(np.argmin(np.abs(centre - t)))
        half = 0.5 * bins.release_bin_s                     # a date up to half a bin outside: closest bin
        if not (bins.release_start.min() - half <= t <= bins.release_end.max() + half) or b - k < 0 \
                or b + k >= centre.size or not ok[b - k:b + k + 1].all():
            raise ValueError(f"source window around {text} is outside the complete data for a delay of "
                             f"{bins.delay_end[a_max] / DAY:g} days (reduce --max-delay?)")
        out.append((text, np.arange(b - k, b + k + 1), w))
    return out


def compute(paths=None, destination=None, release_time=None, window=None, average=False, period=None,
            max_delay=None, plots=("time", "depth"), depth_step=None, depth_max=None, delay_step=None,
            conditional=False, members=None, stat="median", label=None):
    """Member distributions and their ensemble statistic for every source
    window. Returns a dict (see the module documentation)."""
    if destination is None:
        raise ValueError("give --destination NAME")
    if stat not in STATS:
        raise ValueError(f"stat must be one of {STATS}")
    plots = list(plots)
    for p in plots:
        if p not in PLOTS:
            raise ValueError(f"plots must be among {PLOTS}, got {p}")
    found = find_count_files(paths or DEFAULTS["paths"])
    labels = sorted({l for _, l in found})
    if not labels:
        raise ValueError(f"no EnOCH connectivity file found in {paths}")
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
            raise ValueError(f"member {m} not found (available: {all_members})")
    files = [found[(m, label)].path for m in members]
    bins = read_bins(files[0])
    for f in files[1:]:
        b = read_bins(f)
        if not (np.array_equal(b.release_start, bins.release_start) and np.array_equal(b.delay_end, bins.delay_end)):
            raise ValueError(f"{f}: release or delay bins differ from {files[0]}")
    condition = destination_check(files[0], destination)
    for f in files[1:]:
        destination_check(f, destination)
    need_table = any(p in ("depth", "joint") for p in plots)
    if need_table and not all(has_table(f, destination) for f in files):
        raise ValueError(f"depth and joint distributions need the per-particle table of {destination} "
                         f"(table = true): {destination}_time, {destination}_depth, particle_release_time")
    a_max = len(bins.delay_end) - 1 if max_delay is None else delay_index(bins, max_delay)
    dbin = bins.delay_end[0]
    with xr.open_dataset(files[0], decode_times=False) as ds:
        released0 = ds["released"].values
    wins = _windows(bins, released0, release_time, window, average, period, a_max)

    ev, rel, tab = [], [], []
    for f in files:
        e, r = read_events(f, destination)
        ev.append(e)
        rel.append(r)
        if need_table:
            tab.append(read_table(f, destination))

    if need_table:
        # Negative depths (particle above z = 0 when the free surface is raised; positive down)
        # are counted in the first depth bin: depth clipped at 0 (NaN kept).
        neg = [np.count_nonzero(z[(a >= 1) & (a <= a_max + 1) & (b >= 0)] < 0) for b, a, z in tab]
        if sum(neg):
            zneg = min(float(np.nanmin(z[(a >= 1) & (a <= a_max + 1) & (b >= 0)], initial=0.0)) for b, a, z in tab)
            warnings.warn(f"{sum(neg)} arrivals (all members and release bins) have a negative depth "
                          f"(down to {zneg:.3g} m, free surface above z = 0): counted in the first depth bin")
            tab = [(b, a, np.where(z < 0, 0.0, z)) for b, a, z in tab]
        zall = np.concatenate([z[(a >= 1) & (a <= a_max + 1) & (b >= 0)] for b, a, z in tab])
        if zall.size and not np.isfinite(zall).any():
            raise ValueError(f"{destination}_depth is NaN: the trajectories have no depth")
        zmax_data = float(np.nanmax(zall)) if zall.size else 1.0
        zmax = float(depth_max) if depth_max is not None else None
        dz = float(depth_step) if depth_step is not None else _nice((zmax or zmax_data) / 40)
        if zmax is None:
            zmax = dz * math.ceil(zmax_data / dz + 1e-9)
            zmax = max(zmax, dz)
        edges = np.arange(0.0, zmax + 0.5 * dz, dz)
        if edges.size < 2:
            raise ValueError("depth bins: need depth_max > 0")
        outside = np.count_nonzero(zall > edges[-1]) + np.count_nonzero(~np.isfinite(zall))
        if outside:
            warnings.warn(f"{outside} of {zall.size} arrivals (all members and release bins) are outside the "
                          f"depth bins 0–{edges[-1]:g} m and are not in the depth distributions")
    if "joint" in plots:
        nk = a_max + 1
        k = int(round(delay_step * DAY / dbin)) if delay_step is not None else max(1, math.ceil(nk / 40))
        if delay_step is not None and abs(k * dbin - delay_step * DAY) > 1e-6 * dbin:
            raise ValueError(f"delay step must be a multiple of the delay bin ({dbin / DAY:g} days)")
        ngroups = math.ceil(nk / k)

    out = []
    for text, rb, w in wins:
        res = {"date": text, "rbins": rb, "weights": w}
        R = np.array([w @ r[rb] for r in rel])
        tot = np.array([w @ e[:a_max + 1, rb].sum(axis=0) for e in ev])          # events within D_max
        den = tot if conditional else R
        with np.errstate(invalid="ignore", divide="ignore"):
            cdf = np.stack([np.cumsum(e[:a_max + 1, rb] @ w) for e in ev]) / den[:, None]
        res["delay_end_days"] = bins.delay_end[:a_max + 1] / DAY
        res["time"] = cdf
        if need_table:
            pos = np.full(bins.release_start.size, -1)
            pos[rb] = np.arange(rb.size)
            hz, hj = [], []
            for (b, a, z), d in zip(tab, den):
                sel = (b >= 0) & (a >= 1) & (a <= a_max + 1)
                sel[sel] = pos[b[sel]] >= 0
                wt = w[pos[b[sel]]]
                zz = z[sel]
                h, _ = np.histogram(zz, bins=edges, weights=wt)
                with np.errstate(invalid="ignore", divide="ignore"):
                    hz.append(h / (d * np.diff(edges)))
                if "joint" in plots:
                    g = (a[sel] - 1) // k
                    iz = np.searchsorted(edges, zz, side="right") - 1
                    ok = (iz >= 0) & (iz < edges.size - 1)
                    hh = np.zeros((ngroups, edges.size - 1))
                    np.add.at(hh, (g[ok], iz[ok]), wt[ok])
                    with np.errstate(invalid="ignore", divide="ignore"):
                        hj.append(hh / d)
            res["depth"] = np.stack(hz)
            res["depth_edges"] = edges
            if "joint" in plots:
                res["joint"] = np.stack(hj)
                res["joint_delay_edges_days"] = np.r_[0.0, np.minimum(np.arange(1, ngroups + 1) * k, nk)] * dbin / DAY
        res["released"] = R
        res["events"] = tot
        out.append(res)

    def date(t):
        return (_date_string(t, bins.time_units) or f"{t / DAY:.1f} d")[:10]

    for res in out:
        rb = res["rbins"]
        half = 0.5 * res["weights"].sum() * bins.release_bin_s / DAY
        if res["date"] == "all":
            res["text"] = (f"releases {date(bins.release_start[rb[0]])} – {date(bins.release_end[rb[-1]])} "
                           f"({rb.size} bins with complete data)")
        else:
            c = 0.5 * (bins.release_start[rb[len(rb) // 2]] + bins.release_end[rb[len(rb) // 2]])
            res["text"] = f"release {date(c)} ± {half:g} d"
    agg = {"median": np.nanmedian, "mean": np.nanmean}[stat]
    for res in out:
        for key in ("time", "depth", "joint"):
            if key in res:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    res[key + "_stat"] = agg(res[key], axis=0)
    return {"windows": out, "members": members, "label": label, "condition": condition, "stat": stat,
            "destination": destination, "conditional": conditional, "plots": plots,
            "max_delay_days": bins.delay_end[a_max] / DAY}


def _member_styles(n):
    if n <= len(style.CATEGORICAL):
        return [dict(color=style.CATEGORICAL[i], linewidth=0.9, alpha=0.9) for i in range(n)]
    return [dict(color=style.INK_MUTED, linewidth=0.5, alpha=0.6) for _ in range(n)]


def arrival_figure(paths=None, output=None, dpi=None, **kw):
    """Write one figure per source window. Returns the result of `compute`
    and the list of files written."""
    args = dict(DEFAULTS)
    args.update({k: v for k, v in kw.items() if v is not None})
    if output is not None:
        args["output"] = output
    if dpi is not None:
        args["dpi"] = dpi
    vmin, vmax = args["vmin"], args["vmax"]
    if (vmin is not None and not vmin > 0) or (vmax is not None and not vmax > 0):
        raise ValueError("vmin and vmax must be > 0 (logarithmic colour scale)")
    if vmin is not None and vmax is not None and not vmin < vmax:
        raise ValueError("vmin must be smaller than vmax")
    res = compute(paths, args["destination"], args["release_time"], args["window"], args["average"],
                  args["period"], args["max_delay"], args["plots"], args["depth_step"], args["depth_max"],
                  args["delay_step"], args["conditional"], args["members"], args["stat"], args["label"])
    wins = res["windows"]
    outp = args["output"]
    if not outp.endswith(".png"):
        raise ValueError("output must be a .png file")
    if len(wins) > 1 and "{date}" not in outp:
        raise ValueError("several release times: put {date} in the output name")
    nm = len(res["members"])
    mst = _member_styles(nm)
    sst = dict(color=style.INK_PRIMARY, linewidth=1.9)
    norm_txt = "of the particles that arrived" if res["conditional"] else "of the released particles"
    written = []
    for wres in wins:
        plots = res["plots"]
        with plt.rc_context(style.rc()):
            fig, axes = plt.subplots(1, len(plots), figsize=(4.3 * len(plots) + 0.6, 4.4),
                                     constrained_layout=True, squeeze=False)
            for ax, p in zip(axes[0], plots):
                style.apply(ax)
                if p == "time":
                    x = wres["delay_end_days"]                     # F is known at the ends of the delay bins
                    mk = dict(marker="o", markersize=2.5) if args["markers"] and x.size <= 40 else {}
                    for i in range(nm):
                        ax.plot(x, wres["time"][i], **mst[i], **mk)
                    ax.plot(x, wres["time_stat"], label=f"{res['stat']} of {nm} members", **sst, **mk)
                    ax.set_xlabel("delay since release [days]")
                    ax.set_ylabel(f"fraction {norm_txt}\narrived within the delay")
                    ax.set_xlim(0, x[-1])
                    ax.set_ylim(bottom=0)
                    ax.set_title("arrival time (cumulative)", loc="left")
                elif p == "depth":
                    e = wres["depth_edges"]
                    for i in range(nm):
                        ax.stairs(wres["depth"][i], e, orientation="horizontal", **mst[i])
                    ax.stairs(wres["depth_stat"], e, orientation="horizontal",
                              label=f"{res['stat']} of {nm} members", **sst)
                    ax.set_ylim(e[-1], 0)
                    ax.set_xlim(left=0)
                    ax.set_ylabel("depth at arrival [m]")
                    ax.set_xlabel(f"density {norm_txt} [1/m]")
                    ax.set_title(f"arrival depth (within {res['max_delay_days']:g} d)", loc="left")
                else:
                    v = np.ma.masked_less_equal(np.nan_to_num(wres["joint_stat"]), 0)
                    if v.count() == 0:
                        ax.text(0.5, 0.5, "no arrival", transform=ax.transAxes, ha="center")
                    else:
                        cmap = style.SEQUENTIAL_WIDE_CMAP.copy()
                        cmap.set_bad((0, 0, 0, 0))
                        lo = vmin if vmin is not None else min(v.min(), vmax) if vmax is not None else v.min()
                        hi = vmax if vmax is not None else max(v.max(), vmin) if vmin is not None else v.max()
                        if not lo < hi:
                            hi = lo * 10
                        # values outside [lo, hi] take the end colours; the colour bar shows an arrow
                        ext = {(False, False): "neither", (True, False): "min", (False, True): "max",
                               (True, True): "both"}[(bool(v.min() < lo), bool(v.max() > hi))]
                        m = ax.pcolormesh(wres["joint_delay_edges_days"], wres["depth_edges"], v.T,
                                          cmap=cmap, norm=LogNorm(vmin=lo, vmax=hi), shading="flat")
                        bar = fig.colorbar(m, ax=ax, shrink=0.9, pad=0.02, extend=ext)
                        bar.set_label(f"fraction {norm_txt} per bin ({res['stat']})", color=style.INK_SECONDARY)
                        bar.outline.set_edgecolor(style.BASELINE)
                    ax.set_ylim(wres["depth_edges"][-1], 0)
                    ax.set_xlabel("delay since release [days]")
                    ax.set_ylabel("depth at arrival [m]")
                    ax.set_title("joint (delay, depth)", loc="left")
                if p != "joint":
                    ax.legend(loc="best")
            cond = f" · {res['condition']}" if res["condition"] else ""
            fig.suptitle(f"{res['destination']}{cond} · {res['label']} · {nm} members\n{wres['text']}",
                         x=0.01, ha="left", fontsize=10, color=style.INK_PRIMARY)
            path = outp.replace("{name}", res["destination"]).replace("{date}", wres["date"])
            fig.savefig(path, dpi=args["dpi"])
            plt.close(fig)
            written.append(path)
    return res, written


def main(argv=None):
    d = DEFAULTS
    p = argparse.ArgumentParser(description="Distributions of the arrival time (cumulative) and arrival depth "
                                            "(density) at a destination defined by a condition, per member "
                                            "and ensemble statistic.")
    p.add_argument("paths", nargs="*", default=d["paths"], help="connectivity files or directories")
    p.add_argument("--destination", required=True, help="destination name (variable event_<name>)")
    p.add_argument("--release-time", nargs="+", help="centres of the source windows, 'YYYY-MM-DD' (one figure each)")
    p.add_argument("--window", type=float, help="source window [days], multiple of the release bin (default: one bin)")
    p.add_argument("--average", action="store_true", help="one window: every release bin with complete data")
    p.add_argument("--period", nargs=2, metavar=("FIRST", "LAST"), help="--average: release times used")
    p.add_argument("--max-delay", type=float, help="largest delay [days], end of a delay bin (default: the largest)")
    p.add_argument("--plots", nargs="+", choices=PLOTS, default=d["plots"], help="panels (default: time depth)")
    p.add_argument("--depth-step", type=float, help="depth bin [m] (default: round step, about 40 bins)")
    p.add_argument("--depth-max", type=float, help="deepest depth bin edge [m] (default: deepest arrival)")
    p.add_argument("--delay-step", type=float, help="joint: delay bin [days], multiple of the file delay bin")
    p.add_argument("--conditional", action="store_true",
                   help="normalise by the particles that arrived within the largest delay")
    p.add_argument("--members", type=int, nargs="+", help="members (default: all)")
    p.add_argument("--stat", choices=STATS, default=d["stat"], help="ensemble statistic (default: median)")
    p.add_argument("--label", help="label of the particles (default: that of the files)")
    p.add_argument("--vmin", type=float, help="joint: lower limit of the colour scale (default: smallest value)")
    p.add_argument("--vmax", type=float, help="joint: upper limit of the colour scale (default: largest value)")
    p.add_argument("--no-markers", dest="markers", action="store_false",
                   help="time panel: lines only (default: a marker per point when there are at most 40 points)")
    p.add_argument("--dpi", type=int, default=d["dpi"])
    p.add_argument("-o", "--output", default=d["output"],
                   help="output .png; {name}, {date} replaced (default arrival_{name}_{date}.png)")
    a = p.parse_args(argv)
    _, written = arrival_figure(a.paths, output=a.output, dpi=a.dpi, destination=a.destination,
                                release_time=a.release_time, window=a.window, average=a.average,
                                period=a.period, max_delay=a.max_delay, plots=a.plots,
                                depth_step=a.depth_step, depth_max=a.depth_max, delay_step=a.delay_step,
                                conditional=a.conditional, members=a.members, stat=a.stat, label=a.label,
                                markers=a.markers, vmin=a.vmin, vmax=a.vmax)
    for f in written:
        print(f"wrote {f}")


if __name__ == "__main__":
    main()
