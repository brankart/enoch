"""Figures of the entropy diagnostics written by ``enoch entropy``.

    python -m enoch_viz.entropy entropy_tromelin.nc [--plot age release all]
        [--delay DAYS ...] [--band 10 90] [--origin] [--no-relative]
        [-o entropy_{plot}.png]

- ``age``: against the age of the particles (delay),
  (a) the entropies of the climatological distribution, of the synoptic
  distributions (mean over the windows of the climatology, weighted by the
  numbers of particles, and the band between two percentiles over the
  windows) and of the member distributions (weighted mean, band over the
  members and windows); (b) the information given by the release window
  (forcing), I_forced = H_clim − ⟨H_syn⟩, by the member (chaotic part),
  I_chaotic = ⟨H_syn⟩ − ⟨H_mem⟩, their sum, and the null level of I_chaotic
  (members drawn from the synoptic distribution); on a right axis, the
  relative information gains I_forced / H_clim and I_chaotic / <H_syn> in %
  (``--no-relative`` to omit them). ``--origin`` starts the curves at age 0
  with 0 (the seeding distribution taken as a Dirac, i.e. all particles in
  one state).
- ``release``: at the age ``--delay`` (one figure each), against the centre
  of the release windows: D(member ‖ synoptic) for every member (thin lines),
  its weighted mean over the members (= I_chaotic of the window, thick), its
  null level (dashed) and D(synoptic ‖ climatology) (forced part, thick).
  Windows outside the climatology period are drawn too (the period is
  shaded), except D(synoptic ‖ climatology), which can be infinite there.
- ``all``: the age figure (a, b) and the release figures (c, d, ...) of the
  ages ``--delay``, in one file, with rows of equal height. All release
  panels span the full period of the windows of the file, so that they
  align even when the windows at the end have no particles of that age.

Definitions: docs/src/entropy.md.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import xarray as xr  # noqa: E402

from . import style  # noqa: E402

DAY = 86400.0
PLOTS = ("age", "release")


def _dates(seconds, units):
    """datetime64 of times in "seconds since <origin>"."""
    head, sep, origin = units.partition(" since ")
    if not sep or head.strip() != "seconds":
        raise ValueError(f"cannot interpret times with units '{units}'")
    t0 = np.datetime64(origin.strip().replace(" ", "T"), "s")
    return t0 + np.round(np.asarray(seconds)).astype("timedelta64[s]")


def read_entropy(path):
    """Variables of an entropy file as numpy arrays (dimensions member, window, delay), and its attributes."""
    with xr.open_dataset(path, decode_times=False) as ds:
        out = {v: ds[v].transpose(*[d for d in ("member", "window", "delay") if d in ds[v].dims]).values
               for v in ds.data_vars}
        out["delay_days"] = ds["delay_end"].values / DAY
        units = ds["window_start"].attrs.get("units", "")
        out["window_centre"] = _dates(0.5 * (ds["window_start"].values + ds["window_end"].values), units)
        out["window_start_date"] = _dates(ds["window_start"].values, units)
        out["window_end_date"] = _dates(ds["window_end"].values, units)
        out["attrs"] = dict(ds.attrs)
    return out


def _weighted(values, weights):
    """Weighted mean of the finite values (NaN if none)."""
    v, w = np.asarray(values, float).ravel(), np.asarray(weights, float).ravel()
    ok = np.isfinite(v) & (w > 0)
    return float(np.sum(v[ok] * w[ok]) / np.sum(w[ok])) if ok.any() else np.nan


def _band(values, q):
    v = np.asarray(values, float).ravel()
    v = v[np.isfinite(v)]
    return (np.percentile(v, q[0]), np.percentile(v, q[1])) if v.size else (np.nan, np.nan)


def age_curves(e, band=(10, 90), origin=False):
    """Curves of the ``age`` figure: dict of arrays over the ages ``x`` [days].

    ``origin``: add the age 0 with all entropies and information terms at 0,
    i.e. the seeding distribution taken as a Dirac (all particles in one state).
    The relative information gains, in %, are I_forced / H_clim and
    I_chaotic / <H_syn> (NaN where the entropy is 0).
    """
    clim = e["in_climatology"].astype(bool)
    nd = len(e["delay_days"])
    out = {k: np.full(nd, np.nan) for k in ("H_syn", "H_syn_lo", "H_syn_hi", "H_mem", "H_mem_lo", "H_mem_hi")}
    for d in range(nd):
        out["H_syn"][d] = _weighted(e["H_syn"][clim, d], e["N_syn"][clim, d])
        out["H_syn_lo"][d], out["H_syn_hi"][d] = _band(e["H_syn"][clim, d], band)
        out["H_mem"][d] = _weighted(e["H_mem"][:, clim, d], e["N_mem"][:, clim, d])
        out["H_mem_lo"][d], out["H_mem_hi"][d] = _band(e["H_mem"][:, clim, d], band)
    out["H_clim"] = np.asarray(e["H_clim"], float)
    out["I_forced"], out["I_chaotic"] = np.asarray(e["I_forced"], float), np.asarray(e["I_chaotic"], float)
    out["I_total"] = out["I_forced"] + out["I_chaotic"]
    out["I_null"] = np.asarray(e["I_chaotic_null"], float)
    out["x"] = np.asarray(e["delay_days"], float)
    if origin:
        out = {k: np.concatenate(([0.0], v)) for k, v in out.items()}
    with np.errstate(divide="ignore", invalid="ignore"):
        out["R_forced"] = np.where(out["H_clim"] > 0, 100 * out["I_forced"] / out["H_clim"], np.nan)
        out["R_chaotic"] = np.where(out["H_syn"] > 0, 100 * out["I_chaotic"] / out["H_syn"], np.nan)
    return out


def draw_age(axes, e, band=(10, 90), origin=False, relative=True, labels=("a", "b")):
    """Draw the two panels of the age figure on ``axes`` (two axes)."""
    c = age_curves(e, band, origin)
    units = e["attrs"].get("entropy.units", "nat")
    x = c["x"]
    blue, orange = style.CATEGORICAL[0], style.CATEGORICAL[1]
    ax = axes[0]
    ax.plot(x, c["H_clim"], color=style.INK_PRIMARY, lw=2, label="climatology")
    ax.fill_between(x, c["H_syn_lo"], c["H_syn_hi"], color=orange, alpha=0.2, lw=0)
    ax.plot(x, c["H_syn"], color=orange, lw=2, label="synoptic (all members)")
    ax.fill_between(x, c["H_mem_lo"], c["H_mem_hi"], color=blue, alpha=0.2, lw=0)
    ax.plot(x, c["H_mem"], color=blue, lw=2, label="one member")
    ax.set_xlabel("age of the particles [days]")
    ax.set_ylabel(f"entropy [{units}]")
    ax.set_title(f"({labels[0]}) Entropy of the distribution of the particles", loc="left")
    ax.set_xlim(left=0)
    ax.legend(loc="lower right")
    style.apply(ax)
    ax = axes[1]
    lines = [ax.plot(x, c["I_total"], color=style.INK_PRIMARY, lw=1.5, label="total")[0],
             ax.plot(x, c["I_forced"], color=orange, lw=2, label="forced (release window)")[0],
             ax.plot(x, c["I_chaotic"], color=blue, lw=2, label="chaotic (member)")[0]]
    if np.isfinite(c["I_null"]).any():
        lines.append(ax.plot(x, c["I_null"], color=style.INK_MUTED, lw=1, ls="--",
                             label="null level of chaotic")[0])
    ax.set_xlabel("age of the particles [days]")
    ax.set_ylabel(f"information [{units}]")
    ax.set_title(f"({labels[1]}) Information on the position", loc="left")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    style.apply(ax)
    if relative:
        ar = ax.twinx()
        lines.append(ar.plot(x, c["R_forced"], color=orange, lw=1.2, ls=":",
                             label="forced / H(climatology) [%]")[0])
        lines.append(ar.plot(x, c["R_chaotic"], color=blue, lw=1.2, ls=":",
                             label="chaotic / H(synoptic) [%]")[0])
        ar.set_ylabel("relative information gain [%]")
        ar.set_ylim(bottom=0)
        ar.yaxis.label.set_color(style.INK_SECONDARY)
        ar.tick_params(colors=style.INK_MUTED, labelcolor=style.INK_SECONDARY, labelsize=8)
        for side in ("top", "left", "bottom"):
            ar.spines[side].set_visible(False)
    # Headroom above the curves for the legend (two columns, no overlap with the curves).
    top = np.nanmax(c["I_total"])
    if np.isfinite(top) and top > 0:
        ax.set_ylim(0, 1.45 * top)
    if relative:
        rtop = np.nanmax(np.concatenate([c["R_forced"], c["R_chaotic"]]))
        if np.isfinite(rtop) and rtop > 0:
            ar.set_ylim(0, 1.45 * rtop)
    ax.legend(handles=lines, loc="upper right", ncol=2, fontsize="small", columnspacing=1.0)


def age_figure(e, band=(10, 90), origin=False, relative=True):
    with plt.rc_context(style.rc()):
        fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
        draw_age(axes, e, band, origin, relative)
    return fig


def delay_index(e, days):
    k = np.flatnonzero(np.abs(e["delay_days"] - days) <= 1e-6 * max(days, 1.0))
    if k.size != 1:
        raise ValueError(f"age {days} days not in the file (available: "
                         f"{', '.join(f'{d:g}' for d in e['delay_days'])})")
    return int(k[0])


def draw_release(ax, e, days, label=None):
    """Draw the release figure at the age ``days`` on ``ax``.

    D(synoptic ‖ climatology) is drawn only for the windows of the
    climatology period: outside it, the synoptic distribution can have
    particles where the climatology has none (infinite relative entropy).
    """
    d = delay_index(e, days)
    units = e["attrs"].get("entropy.units", "nat")
    t = e["window_centre"]
    clim = e["in_climatology"].astype(bool)
    if clim.any():
        ax.axvspan(e["window_start_date"][clim][0], e["window_end_date"][clim][-1],
                   color=style.GRIDLINE, alpha=0.5, lw=0, label="climatology period")
    dms = e["D_mem_syn"][:, :, d]
    for m in range(dms.shape[0]):
        ax.plot(t, dms[m], color=style.CATEGORICAL[0], lw=0.5, alpha=0.4)
    ax.plot(t, e["I_chaotic_window"][:, d], color=style.CATEGORICAL[0], lw=2,
            label="D(member ‖ synoptic): members and mean (chaotic)")
    if np.isfinite(e["I_chaotic_null_window"][:, d]).any():
        ax.plot(t, e["I_chaotic_null_window"][:, d], color=style.INK_MUTED, lw=1, ls="--",
                label="null level of the mean")
    dsc = np.where(clim & np.isfinite(e["D_syn_clim"][:, d]), e["D_syn_clim"][:, d], np.nan)
    ax.plot(t, dsc, color=style.CATEGORICAL[1], lw=2, label="D(synoptic ‖ climatology) (forced)")
    ax.set_xlabel("centre of the release window")
    ax.set_ylabel(f"relative entropy [{units}]")
    prefix = f"({label}) " if label else ""
    ax.set_title(f"{prefix}Relative entropies at the age of {e['delay_days'][d]:g} days", loc="left")
    ax.set_xlim(e["window_start_date"][0], e["window_end_date"][-1])
    ax.set_ylim(bottom=0)
    ax.legend(loc="upper left")
    style.apply(ax)


def release_figure(e, days):
    with plt.rc_context(style.rc()):
        fig, ax = plt.subplots(figsize=(10, 4), constrained_layout=True)
        draw_release(ax, e, days)
    return fig


def all_figure(e, delays, band=(10, 90), origin=False, relative=True):
    """The age figure on top and one release figure per age below, in one file.

    All rows have the same height; the two age panels keep the aspect ratio
    of the age figure, so they are centred with blank space on both sides.
    """
    with plt.rc_context(style.rc()):
        n = len(delays)
        fig = plt.figure(figsize=(10, 3 * (n + 1)), constrained_layout=True)
        gs = fig.add_gridspec(n + 1, 1)
        top = gs[0].subgridspec(1, 4, width_ratios=[0.6, 4, 4, 0.6])
        draw_age([fig.add_subplot(top[0, 1]), fig.add_subplot(top[0, 2])], e, band, origin, relative)
        for i, days in enumerate(delays):
            draw_release(fig.add_subplot(gs[i + 1, 0]), e, days, label="cdefghij"[i])
    return fig


def entropy_figures(path, plots=PLOTS, delays=None, band=(10, 90), output="entropy_{plot}.png", dpi=150,
                    origin=False, relative=True):
    e = read_entropy(path)
    delays = delays or [e["delay_days"][-1]]
    written = []

    def save(fig, name):
        f = output.replace("{plot}", name)
        fig.savefig(f, dpi=dpi)
        plt.close(fig)
        written.append(f)

    if "age" in plots:
        save(age_figure(e, band, origin, relative), "age")
    if "release" in plots:
        for days in delays:
            save(release_figure(e, days), f"release_D{days:g}")
    if "all" in plots:
        save(all_figure(e, delays, band, origin, relative), "all")
    return written


def main(argv=None):
    p = argparse.ArgumentParser(description="Figures of the entropy diagnostics of enoch entropy.")
    p.add_argument("path", help="output file of enoch entropy")
    p.add_argument("--plot", nargs="+", choices=PLOTS + ("all",), default=list(PLOTS),
                   help="figures (default: age and release; all: both in one file)")
    p.add_argument("--delay", type=float, nargs="+", help="release figure: ages [days] (default: the largest)")
    p.add_argument("--band", type=float, nargs=2, default=(10, 90), metavar=("LOW", "HIGH"),
                   help="age figure: percentiles of the bands (default 10 90)")
    p.add_argument("--origin", action="store_true",
                   help="age figure: start the curves at age 0 with 0 (seeding distribution taken as a Dirac)")
    p.add_argument("--no-relative", dest="relative", action="store_false",
                   help="age figure: do not draw the relative information gains (right axis of panel b)")
    p.add_argument("--dpi", type=int, default=150)
    p.add_argument("-o", "--output", default="entropy_{plot}.png",
                   help="output .png; {plot} replaced by age, release_D<days> or all")
    a = p.parse_args(argv)
    for f in entropy_figures(a.path, a.plot, a.delay, tuple(a.band), a.output, a.dpi, a.origin, a.relative):
        print(f"wrote {f}")


if __name__ == "__main__":
    main()
