"""Animation of particle positions (GIF, or MP4 if ffmpeg is available).

    python -m enoch_viz.animate traj_A_m1.nc [--grid mesh_mask.nc] \\
        [--color source|none|<tracer>] [--max-particles 2000] [--tail 4] [--fps 8] -o anim.gif

One frame per output time: current positions as dots, with an optional fading
tail over the previous `tail` outputs. Colours as in `enoch_viz.trajectories`.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation, PillowWriter
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D

from . import style
from .data import read_land_mask, read_trajectories, subsample
from .trajectories import draw_land, source_colors


def animate(path, grid=None, color="source", max_particles=2000, seed=0, tail=4, fps=8,
            output="animation.gif", extent=None, dpi=110):
    """Write the animation to `output` (.gif or .mp4). Returns the number of frames."""
    traj = read_trajectories(path, on_common_clock=True)
    if color not in ("source", "none") and color not in traj.tracers:
        raise ValueError(f"tracer '{color}' not found in {path}")
    idx = subsample(traj.lon.shape[0], max_particles, seed)
    lon, lat = traj.lon[idx], traj.lat[idx]
    nobs = lon.shape[1]
    if extent is None:
        ok = np.isfinite(lon)
        pad_lon, pad_lat = 0.05 * np.ptp(lon[ok]), 0.05 * np.ptp(lat[ok])
        extent = (lon[ok].min() - pad_lon, lon[ok].max() + pad_lon,
                  lat[ok].min() - pad_lat, lat[ok].max() + pad_lat)
    aspect = 1 / np.cos(np.deg2rad(0.5 * (extent[2] + extent[3])))

    tracer = traj.tracers[color][0][idx] if color in traj.tracers else None
    norm = Normalize(np.nanmin(tracer), np.nanmax(tracer)) if tracer is not None else None
    if tracer is None:
        colors = source_colors(traj.source)
        point_colors = [colors[s] if color == "source" else style.INK_SECONDARY
                        for s in traj.source[idx]]

    with plt.rc_context(style.rc()):
        height = 5.0 * (extent[3] - extent[2]) * aspect / (extent[1] - extent[0]) + 0.8
        fig, ax = plt.subplots(figsize=(5.6, max(height, 2.5)), constrained_layout=True)
        style.apply(ax)
        draw_land(ax, read_land_mask(grid) if grid else None)
        ax.set_xlim(extent[0], extent[1])
        ax.set_ylim(extent[2], extent[3])
        ax.set_aspect(aspect)
        ax.set_xlabel("longitude [°E]")
        ax.set_ylabel("latitude [°N]")
        tails = LineCollection([], linewidths=0.6, alpha=0.5, zorder=3)
        ax.add_collection(tails)
        dots = ax.scatter([], [], s=5, zorder=4, linewidths=0)
        if tracer is not None:
            dots.set_cmap(style.SEQUENTIAL_CMAP)
            dots.set_norm(norm)
            units = traj.tracers[color][1]
            cb = fig.colorbar(dots, ax=ax, shrink=0.8, label=f"{color} [{units}]" if units else color)
            cb.ax.tick_params(colors=style.INK_MUTED, labelcolor=style.INK_SECONDARY, labelsize=8)
            cb.outline.set_visible(False)
        if tracer is None and color == "source":
            sites = sorted(set(int(v) for v in traj.source[idx]))
            if len(sites) >= 2:
                ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=colors[k],
                                          label="undefined site" if k == 0 else f"site {k}")
                                   for k in sites], loc="upper right")
        name = " · ".join(t for t in (f"label {traj.label}" if traj.label else "",
                                      f"member {traj.member}" if traj.member else "") if t)

        def frame(n):
            ok = np.isfinite(lon[:, n]) & np.isfinite(lat[:, n])
            dots.set_offsets(np.column_stack([lon[ok, n], lat[ok, n]]))
            if tracer is not None:
                dots.set_array(tracer[ok, n])
            else:
                dots.set_color([c for c, k in zip(point_colors, ok) if k])
            if tail > 0 and n > 0:
                n0 = max(0, n - tail)
                seg = [np.column_stack([lon[i, n0:n + 1], lat[i, n0:n + 1]]) for i in np.flatnonzero(ok)]
                tails.set_segments(seg)
                tails.set_color(style.INK_MUTED)
            ax.set_title(f"{name}   day {traj.days[n]:.2f}".strip(), loc="left")
            return dots, tails

        anim = FuncAnimation(fig, frame, frames=nobs, blit=False)
        if output.endswith(".mp4"):
            if not FFMpegWriter.isAvailable():
                raise RuntimeError("ffmpeg not available: write a .gif instead")
            writer = FFMpegWriter(fps=fps)
        else:
            writer = PillowWriter(fps=fps)
        anim.save(output, writer=writer, dpi=dpi)
        plt.close(fig)
    return nobs


def main(argv=None):
    parser = argparse.ArgumentParser(description="Animation of EnOCH particle positions.")
    parser.add_argument("file", help="trajectory file")
    parser.add_argument("--grid", help="mesh_mask file (land mask)")
    parser.add_argument("--color", default="source", help="'source', 'none', or a tracer name")
    parser.add_argument("--max-particles", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--tail", type=int, default=4, help="outputs shown as a tail (0 = none)")
    parser.add_argument("--fps", type=int, default=8)
    parser.add_argument("--extent", type=float, nargs=4, metavar=("LON0", "LON1", "LAT0", "LAT1"))
    parser.add_argument("-o", "--output", default="animation.gif")
    args = parser.parse_args(argv)
    n = animate(args.file, grid=args.grid, color=args.color, max_particles=args.max_particles,
                seed=args.seed, tail=args.tail, fps=args.fps, output=args.output, extent=args.extent)
    print(f"wrote {args.output} ({n} frames)")


if __name__ == "__main__":
    main()
