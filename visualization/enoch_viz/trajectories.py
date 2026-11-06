"""Map of particle trajectories (one panel per trajectory file).

    python -m enoch_viz.trajectories traj_A_m1.nc [traj_A_m2.nc ...] \\
        [--grid mesh_mask.nc] [--color source|none|<tracer>] [--max-particles 500] -o map.png

Several files (e.g. ensemble members) give small multiples with shared extent
and colour scale. Colours: release site (``source``, categorical, fixed order),
a sampled tracer (sequential blue ramp, with colour bar), or a single ink.
Start positions are dots, positions where particles were lost are crosses.
"""
import argparse
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D

from . import style
from .data import read_land_mask, read_trajectories, subsample


def source_colors(sources):
    """Colour of each release site: categorical slots in fixed order of the
    sorted site indices; site 0 (undefined) in muted ink. More than 8 sites:
    a single colour (no generated hues)."""
    sites = sorted(s for s in set(int(s) for s in sources) if s != 0)
    colors = {0: style.INK_MUTED}
    if len(sites) > len(style.CATEGORICAL):
        warnings.warn(f"{len(sites)} release sites: more than {len(style.CATEGORICAL)} "
                      "categorical colours, drawing all tracks in one colour")
        colors.update({s: style.INK_SECONDARY for s in sites})
    else:
        colors.update({s: style.CATEGORICAL[k] for k, s in enumerate(sites)})
    return colors


def track_segments(lon, lat, values=None):
    """Segments between consecutive finite positions of one particle, and the
    mean value of each segment."""
    ok = np.isfinite(lon) & np.isfinite(lat)
    if values is not None:
        ok &= np.isfinite(values)
    pairs = np.flatnonzero(ok[:-1] & ok[1:])
    segments = np.stack([np.column_stack([lon[pairs], lat[pairs]]),
                         np.column_stack([lon[pairs + 1], lat[pairs + 1]])], axis=1)
    seg_values = None if values is None else 0.5 * (values[pairs] + values[pairs + 1])
    return segments, seg_values


def first_position(lon, lat):
    ok = np.flatnonzero(np.isfinite(lon) & np.isfinite(lat))
    return (lon[ok[0]], lat[ok[0]]) if ok.size else (np.nan, np.nan)


def draw_land(ax, land):
    if land is not None:
        lon, lat, mask = land
        ax.pcolormesh(lon, lat, np.where(mask, 1.0, np.nan), shading="nearest",
                      cmap=matplotlib.colors.ListedColormap([style.LAND]), zorder=1)


def plot_panel(ax, traj, idx, color, colors=None, norm=None, land=None, linewidth=0.6):
    """Draw the trajectories `idx` of `traj` on `ax`."""
    style.apply(ax)
    draw_land(ax, land)
    if color in traj.tracers:
        values = traj.tracers[color][0]
        segs, vals = zip(*(track_segments(traj.lon[i], traj.lat[i], values[i]) for i in idx))
        lc = LineCollection(list(np.concatenate(segs)), cmap=style.SEQUENTIAL_CMAP, norm=norm,
                            linewidths=linewidth, zorder=3)
        lc.set_array(np.concatenate(vals))
        ax.add_collection(lc)
        start_color = style.INK_SECONDARY
    else:
        for site in sorted(set(traj.source[idx])):
            members = idx[traj.source[idx] == site]
            segs = [track_segments(traj.lon[i], traj.lat[i])[0] for i in members]
            c = colors[site] if color == "source" else style.INK_SECONDARY
            ax.add_collection(LineCollection(list(np.concatenate(segs)), colors=c,
                                             linewidths=linewidth, alpha=0.8, zorder=3))
        start_color = None
    starts = np.array([first_position(traj.lon[i], traj.lat[i]) for i in idx])
    start_c = (start_color if start_color else
               [colors[s] if color == "source" else style.INK_SECONDARY for s in traj.source[idx]])
    ax.scatter(starts[:, 0], starts[:, 1], s=6, c=start_c, edgecolors=style.SURFACE,
               linewidths=0.3, zorder=4)
    lost = idx[np.isfinite(traj.lon_lost[idx])]
    if lost.size:
        ax.scatter(traj.lon_lost[lost], traj.lat_lost[lost], s=14, marker="x",
                   c=style.INK_PRIMARY, linewidths=0.8, zorder=5)
    title = " · ".join(t for t in (f"label {traj.label}" if traj.label else "",
                                   f"member {traj.member}" if traj.member else "") if t)
    ax.set_title(title or traj.path, loc="left")
    ax.set_xlabel("longitude [°E]")
    ax.set_ylabel("latitude [°N]")


def plot_trajectories(paths, grid=None, color="source", max_particles=500, seed=0,
                      output="trajectories.png", extent=None, title=None, dpi=150):
    """Make the figure and save it to `output`. Returns the matplotlib figure."""
    trajs = [read_trajectories(p) for p in paths]
    if color not in ("source", "none") and any(color not in t.tracers for t in trajs):
        raise ValueError(f"tracer '{color}' not found in every file")
    land = read_land_mask(grid) if grid else None
    idxs = [subsample(t.lon.shape[0], max_particles, seed) for t in trajs]
    colors = source_colors(np.concatenate([t.source for t in trajs]))
    norm = None
    if color in trajs[0].tracers:
        allv = np.concatenate([t.tracers[color][0][i].ravel() for t, i in zip(trajs, idxs)])
        norm = Normalize(np.nanmin(allv), np.nanmax(allv))

    if extent is None:
        lon = np.concatenate([t.lon[i].ravel() for t, i in zip(trajs, idxs)])
        lat = np.concatenate([t.lat[i].ravel() for t, i in zip(trajs, idxs)])
        pad_lon, pad_lat = 0.05 * np.nanmax(np.ptp(lon[np.isfinite(lon)])), 0.05 * np.nanmax(np.ptp(lat[np.isfinite(lat)]))
        extent = (np.nanmin(lon) - pad_lon, np.nanmax(lon) + pad_lon,
                  np.nanmin(lat) - pad_lat, np.nanmax(lat) + pad_lat)
    ncols = min(len(trajs), 3)
    nrows = int(np.ceil(len(trajs) / ncols))
    aspect = 1 / np.cos(np.deg2rad(0.5 * (extent[2] + extent[3])))
    width = 4.2 * ncols
    height = 4.2 * nrows * (extent[3] - extent[2]) * aspect / (extent[1] - extent[0]) + 0.5
    with plt.rc_context(style.rc()):
        fig, axes = plt.subplots(nrows, ncols, figsize=(width, max(height, 2.5)), squeeze=False,
                                 sharex=True, sharey=True, constrained_layout=True)
        for ax, traj, idx in zip(axes.flat, trajs, idxs):
            plot_panel(ax, traj, idx, color, colors=colors, norm=norm, land=land)
            ax.set_xlim(extent[0], extent[1])
            ax.set_ylim(extent[2], extent[3])
            ax.set_aspect(aspect)
        for ax in list(axes.flat)[len(trajs):]:
            ax.set_visible(False)
        handles = []
        if color == "source":
            sites = sorted(s for s in set(np.concatenate([t.source for t in trajs])))
            if len(sites) >= 2:                     # one series: no legend entry
                handles += [Line2D([], [], color=colors[s], lw=1.5,
                                   label="undefined site" if s == 0 else f"site {s}") for s in sites]
        handles.append(Line2D([], [], ls="", marker="o", ms=3, color=style.INK_SECONDARY, label="start"))
        if any(np.isfinite(t.lon_lost[i]).any() for t, i in zip(trajs, idxs)):
            handles.append(Line2D([], [], ls="", marker="x", ms=4, color=style.INK_PRIMARY, label="lost"))
        fig.legend(handles=handles, loc="outside lower center", ncols=len(handles))
        if norm is not None:
            units = trajs[0].tracers[color][1]
            sm = plt.cm.ScalarMappable(norm=norm, cmap=style.SEQUENTIAL_CMAP)
            cb = fig.colorbar(sm, ax=axes, shrink=0.8, label=f"{color} [{units}]" if units else color)
            cb.ax.tick_params(colors=style.INK_MUTED, labelcolor=style.INK_SECONDARY, labelsize=8)
            cb.outline.set_visible(False)
        if title:
            fig.suptitle(title, color=style.INK_PRIMARY, fontsize=11)
        fig.savefig(output, dpi=dpi)
    return fig


def main(argv=None):
    parser = argparse.ArgumentParser(description="Map of EnOCH particle trajectories.")
    parser.add_argument("files", nargs="+", help="trajectory files (one panel each)")
    parser.add_argument("--grid", help="mesh_mask file (land mask)")
    parser.add_argument("--color", default="source",
                        help="'source' (release site), 'none', or the name of a tracer")
    parser.add_argument("--max-particles", type=int, default=500,
                        help="random subset of particles drawn per file (default 500)")
    parser.add_argument("--seed", type=int, default=0, help="seed of the random subset")
    parser.add_argument("--extent", type=float, nargs=4, metavar=("LON0", "LON1", "LAT0", "LAT1"))
    parser.add_argument("--title")
    parser.add_argument("-o", "--output", default="trajectories.png")
    args = parser.parse_args(argv)
    plot_trajectories(args.files, grid=args.grid, color=args.color,
                      max_particles=args.max_particles, seed=args.seed, output=args.output,
                      extent=args.extent, title=args.title)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
