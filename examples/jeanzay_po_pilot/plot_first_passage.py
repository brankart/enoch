"""Maps of the first passage below each depth (Po pilot, SIMUMED2).

    python plot_first_passage.py analysis/first_passage_map.nc -o analysis/first_passage.png

Reads the file written by analyse_pilot.jl: number of particles whose first
daily output below each depth falls in each model T cell, split by the Kv
sampled at the passage (>= or < kv_split_m2_s). One column per depth; rows:
all passages, high Kv (convective mixing), low Kv (advection). Log colour
scale, land in grey. Needs numpy, matplotlib, netCDF4 (as the EnOCH
visualization tools, visualization/requirements.txt).
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, LogNorm
from netCDF4 import Dataset

# Colours of enoch_viz/style.py (wide blue ramp for log-scaled maps).
BLUE_WIDE = ["#dbe8f8", "#b5d0f3", "#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#104281", "#0a2a52"]
CMAP = LinearSegmentedColormap.from_list("enoch_blue_wide", BLUE_WIDE)
SURFACE, LAND, INK_SECONDARY, INK_MUTED = "#fcfcfb", "#e1e0d9", "#52514e", "#898781"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("map_file")
    parser.add_argument("-o", "--output", default="first_passage.png")
    args = parser.parse_args()

    with Dataset(args.map_file) as ds:
        # Variables are (x, y[, depth]) in Julia order, i.e. (depth, y, x) here.
        lon = np.asarray(ds["nav_lon"][:])
        lat = np.asarray(ds["nav_lat"][:])
        tmask = np.asarray(ds["tmask"][:])
        hi = np.asarray(ds["count_high_kv"][:], dtype=float)
        lo = np.asarray(ds["count_low_kv"][:], dtype=float)
        depths = np.asarray(ds["depth"][:])
        kv_split = float(ds.getncattr("kv_split_m2_s"))
    # netCDF4 returns the ncdump order: (y, x) and (depth, y, x).
    rows = [("all first passages", hi + lo),
            (f"Kv ≥ {kv_split:g} m²/s at the passage", hi),
            (f"Kv < {kv_split:g} m²/s (or not sampled)", lo)]
    vmax = max(1.0, (hi + lo).max())
    norm = LogNorm(vmin=1, vmax=vmax)
    sea = tmask == 1
    land = np.ma.masked_where(sea, np.ones_like(lon))

    # Extent: cells with passages, 1° margin (whole grid if there are none).
    any_pass = ((hi + lo).sum(axis=0) > 0) & sea
    sel = any_pass if any_pass.any() else sea
    x0, x1 = lon[sel].min() - 1, lon[sel].max() + 1
    y0, y1 = lat[sel].min() - 1, lat[sel].max() + 1
    aspect = 1 / np.cos(np.deg2rad(0.5 * (y0 + y1)))
    nd = len(depths)
    w = 3.2
    h = min(6.0, max(1.5, w * (y1 - y0) * aspect / (x1 - x0)))
    fig, axes = plt.subplots(3, nd, figsize=(w * nd + 1.2, 3 * h + 1.0), sharex=True, sharey=True,
                             constrained_layout=True, facecolor=SURFACE)
    axes = np.atleast_2d(axes)
    mesh = None
    for r, (title, counts) in enumerate(rows):
        for m in range(nd):
            ax = axes[r, m]
            ax.set_facecolor(SURFACE)
            ax.pcolormesh(lon, lat, land, cmap=ListedColormap([LAND]), shading="nearest")
            c = np.ma.masked_where(counts[m] <= 0, counts[m])
            mesh = ax.pcolormesh(lon, lat, c, cmap=CMAP, norm=norm, shading="nearest")
            total = int(counts[m].sum())
            ax.set_title(f"below {depths[m]:g} m: {total} particles" if r == 0 else f"{total} particles",
                         fontsize=9, color=INK_SECONDARY)
            ax.tick_params(colors=INK_MUTED, labelcolor=INK_SECONDARY, labelsize=7)
            ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)
            ax.set_aspect(aspect)
        axes[r, 0].set_ylabel(title, fontsize=9, color=INK_SECONDARY)
    cb = fig.colorbar(mesh, ax=axes, shrink=0.6, label="first passages per model cell")
    cb.ax.tick_params(labelsize=7, colors=INK_MUTED, labelcolor=INK_SECONDARY)
    fig.suptitle("Po pilot: where particles first went below each depth (daily outputs)",
                 fontsize=11, color=INK_SECONDARY)
    fig.savefig(args.output, dpi=150, facecolor=SURFACE)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
