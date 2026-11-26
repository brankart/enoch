"""Figures of the entropy diagnostics written by ``enoch entropy``.

    python -m enoch_viz.entropy entropy_tromelin.nc [--plot age release]
        [--delay DAYS ...] [--band 10 90] [-o entropy_{plot}.png]

- ``age``: against the age of the particles (delay),
  (a) the entropies of the climatological distribution, of the synoptic
  distributions (mean over the windows of the climatology, weighted by the
  numbers of particles, and the band between two percentiles over the
  windows) and of the member distributions (weighted mean, band over the
  members and windows); (b) the information given by the release window
  (forcing), I_forced = H_clim − ⟨H_syn⟩, by the member (chaotic part),
  I_chaotic = ⟨H_syn⟩ − ⟨H_mem⟩, their sum, and the null level of I_chaotic
  (members drawn from the synoptic distribution).
- ``release``: at the age ``--delay`` (one figure each), against the centre
  of the release windows: D(member ‖ synoptic) for every member (thin lines),
  its weighted mean over the members (= I_chaotic of the window, thick), its
  null level (dashed) and D(synoptic ‖ climatology) (forced part, thick).
  Windows outside the climatology period are drawn too; the period is shaded.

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


def age_curves(e, band=(10, 90)):
    """Curves of the ``age`` figure: dict of arrays over the delays."""
    clim = e["in_climatology"].astype(bool)
    nd = len(e["delay_days"])
    out = {k: np.full(nd, np.nan) for k in ("H_syn", "H_syn_lo", "H_syn_hi", "H_mem", "H_mem_lo", "H_mem_hi")}
    for d in range(nd):
        out["H_syn"][d] = _weighted(e["H_syn"][clim, d], e["N_syn"][clim, d])
        out["H_syn_lo"][d], out["H_syn_hi"][d] = _band(e["H_syn"][clim, d], band)
        out["H_mem"][d] = _weighted(e["H_mem"][:, clim, d], e["N_mem"][:, clim, d])
        out["H_mem_lo"][d], out["H_mem_hi"][d] = _band(e["H_mem"][:, clim, d], band)
    out["H_clim"] = e["H_clim"]
    out["I_forced"], out["I_chaotic"] = e["I_forced"], e["I_chaotic"]
    out["I_total"] = e["I_forced"] + e["I_chaotic"]
    out["I_null"] = e["I_chaotic_null"]
    return out


def age_figure(e, band=(10, 90)):
    c = age_curves(e, band)
    units = e["attrs"].get("entropy.units", "nat")
    x = e["delay_days"]
    with plt.rc_context(style.rc()):
        fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
        ax = axes[0]
        blue, orange = style.CATEGORICAL[0], style.CATEGORICAL[1]
        ax.plot(x, c["H_clim"], color=style.INK_PRIMARY, lw=2, label="climatology")
        ax.fill_between(x, c["H_syn_lo"], c["H_syn_hi"], color=orange, alpha=0.2, lw=0)
        ax.plot(x, c["H_syn"], color=orange, lw=2, label="synoptic (all members)")
        ax.fill_between(x, c["H_mem_lo"], c["H_mem_hi"], color=blue, alpha=0.2, lw=0)
        ax.plot(x, c["H_mem"], color=blue, lw=2, label="one member")
        ax.set_xlabel("age of the particles [days]")
        ax.set_ylabel(f"entropy [{units}]")
        ax.set_title("(a) Entropy of the distribution of the particles", loc="left")
        ax.legend(loc="lower right")
        style.apply(ax)
        ax = axes[1]
        ax.plot(x, c["I_total"], color=style.INK_PRIMARY, lw=1.5, label="total")
        ax.plot(x, c["I_forced"], color=orange, lw=2, label="forced (release window)")
        ax.plot(x, c["I_chaotic"], color=blue, lw=2, label="chaotic (member)")
        if np.isfinite(c["I_null"]).any():
            ax.plot(x, c["I_null"], color=style.INK_MUTED, lw=1, ls="--", label="null level of chaotic")
        ax.set_xlabel("age of the particles [days]")
        ax.set_ylabel(f"information [{units}]")
        ax.set_title("(b) Information on the position", loc="left")
        ax.set_ylim(bottom=0)
        ax.legend(loc="upper right")
        style.apply(ax)
    return fig


def delay_index(e, days):
    k = np.flatnonzero(np.abs(e["delay_days"] - days) <= 1e-6 * max(days, 1.0))
    if k.size != 1:
        raise ValueError(f"age {days} days not in the file (available: "
                         f"{', '.join(f'{d:g}' for d in e['delay_days'])})")
    return int(k[0])


def release_figure(e, days):
    d = delay_index(e, days)
    units = e["attrs"].get("entropy.units", "nat")
    t = e["window_centre"]
    clim = e["in_climatology"].astype(bool)
    with plt.rc_context(style.rc()):
        fig, ax = plt.subplots(figsize=(10, 4), constrained_layout=True)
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
        dsc = np.where(np.isfinite(e["D_syn_clim"][:, d]), e["D_syn_clim"][:, d], np.nan)
        ax.plot(t, dsc, color=style.CATEGORICAL[1], lw=2, label="D(synoptic ‖ climatology) (forced)")
        ax.set_xlabel("centre of the release window")
        ax.set_ylabel(f"relative entropy [{units}]")
        ax.set_title(f"Relative entropies at the age of {e['delay_days'][d]:g} days", loc="left")
        ax.set_ylim(bottom=0)
        ax.legend(loc="upper left")
        style.apply(ax)
    return fig


def entropy_figures(path, plots=PLOTS, delays=None, band=(10, 90), output="entropy_{plot}.png", dpi=150):
    e = read_entropy(path)
    written = []
    if "age" in plots:
        fig = age_figure(e, band)
        f = output.replace("{plot}", "age")
        fig.savefig(f, dpi=dpi)
        plt.close(fig)
        written.append(f)
    if "release" in plots:
        for days in (delays or [e["delay_days"][-1]]):
            fig = release_figure(e, days)
            f = output.replace("{plot}", f"release_D{days:g}")
            fig.savefig(f, dpi=dpi)
            plt.close(fig)
            written.append(f)
    return written


def main(argv=None):
    p = argparse.ArgumentParser(description="Figures of the entropy diagnostics of enoch entropy.")
    p.add_argument("path", help="output file of enoch entropy")
    p.add_argument("--plot", nargs="+", choices=PLOTS, default=list(PLOTS), help="figures (default: both)")
    p.add_argument("--delay", type=float, nargs="+", help="release figure: ages [days] (default: the largest)")
    p.add_argument("--band", type=float, nargs=2, default=(10, 90), metavar=("LOW", "HIGH"),
                   help="age figure: percentiles of the bands (default 10 90)")
    p.add_argument("--dpi", type=int, default=150)
    p.add_argument("-o", "--output", default="entropy_{plot}.png",
                   help="output .png; {plot} replaced by age or release_D<days>")
    a = p.parse_args(argv)
    for f in entropy_figures(a.path, a.plot, a.delay, tuple(a.band), a.output, a.dpi):
        print(f"wrote {f}")


if __name__ == "__main__":
    main()
