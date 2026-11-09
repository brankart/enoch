"""Particle positions at each output time, and their animation, for one or
several ensemble members (one colour per member).

    python -m enoch_viz.particles [paths ...] [--members 1 2] [--labels A B] \\
        [--region LON0 LON1 LAT0 LAT1] [--dot-size 2.5] [--grid grid.nc] \\
        [-o particles.gif]

`paths`: trajectory files written by ``enoch advect``, or directories holding
them (default: the current directory). Member and label are read from the
attributes of each file; files that are parts of the same member and label
(``--part K/N``) are joined. Each frame shows one date of a regular clock
with the observation interval, from the first observation to the last: every
particle present at that date (released and not lost or completed) is a dot
coloured by its member; the model land is shaded light grey and its
coastline drawn in black. With particles released at various times, a
position between two observations of a particle is interpolated linearly in
time (``enoch_viz.data.on_clock``; display only).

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
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D

from . import style
from .coast import coast_segments, crop, read_land_mask
from .data import observation_interval, observation_times, on_clock, output_clock

DEFAULTS = {
    "paths": ["."],           # current directory
    "members": None,          # all members found (at most len(style.CATEGORICAL))
    "labels": None,           # all labels found
    "region": None,           # extent of the drawn particles + 5 %
    "dot_size": 2.5,          # dot diameter [points]
    "grid": None,             # attribute input.grid_file of the files, if found
    "frame": -1,              # frame written for a .png output (-1 = last)
    "every": 1,               # draw one output time in `every`
    "fps": 8,                 # frames per second of the animation
    "max_particles": None,    # all particles (else random subset per member and label)
    "seed": 0,                # seed of the subset and of the drawing order
    "dpi": 110,
    "title": None,
    "output": "particles.gif",
}

COAST_COLOR = "#000000"          # coastline in black (VISU1)
COAST_WIDTH = 0.6


@dataclass
class Group:
    """Particles of one (member, label), all parts joined."""
    member: int
    label: str
    files: list
    lon: np.ndarray        # (particle, obs) float32, NaN when absent; after `prepare`: (particle, time)
    lat: np.ndarray
    time: np.ndarray       # (particle, obs) observation times [s since the `time_units` origin];
                           # after `prepare`: (time,) the common clock
    time_units: str
    grid_file: str
    interval: float        # observation interval [s], signed


def _file_info(path):
    """(member, label, part) of an EnOCH trajectory file, or None if `path`
    is not one."""
    try:
        with xr.open_dataset(path, decode_times=False) as ds:
            if not {"lon", "lat", "time"} <= set(ds.variables) or "obs" not in ds.dims:
                return None
            if "member" not in ds.attrs or "label" not in ds.attrs:
                return None
            return int(ds.attrs["member"]), str(ds.attrs["label"]), str(ds.attrs.get("part", "1/1"))
    except (OSError, ValueError):
        return None


def find_trajectory_files(paths):
    """Map (member, label) -> sorted list of (part, file) for the trajectory files
    given directly or found (``*.nc``, not recursive) in the directories of `paths`."""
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
        member, label, part = info
        k, _, n = part.partition("/")
        found.setdefault((member, label), []).append(((int(k), int(n or 1)), f))
    for key, parts in found.items():
        parts.sort()
        if len({n for (_, n), _ in parts}) != 1 or [k for (k, _), _ in parts] != list(range(1, parts[0][0][1] + 1)):
            raise ValueError(f"member {key[0]}, label {key[1]}: incomplete or mixed parts "
                             f"{[f for _, f in parts]}")
    return found


def read_group(member, label, parts):
    """Read and join the parts of one (member, label)."""
    lons, lats, times, units, interval, grid_file = [], [], [], None, None, ""
    for _, f in parts:
        with xr.open_dataset(f, decode_times=False) as ds:
            lons.append(ds["lon"].transpose("trajectory", "obs").values.astype(np.float32))
            lats.append(ds["lat"].transpose("trajectory", "obs").values.astype(np.float32))
            t, u = observation_times(ds), ds["time"].attrs.get("units", "")
            dt = observation_interval(ds, t)
            times.append(t)
            if units is None:
                units, interval = u, dt
                grid_file = str(ds.attrs.get("input.grid_file", ""))
            elif not (u == units and dt == interval and t.shape[1] == times[0].shape[1]):
                raise ValueError(f"{f}: time units or observations differ from the other parts")
    return Group(member, label, [f for _, f in parts], np.concatenate(lons), np.concatenate(lats),
                 np.concatenate(times), units, grid_file, interval)


def member_colors(all_members, members):
    """Colour of each drawn member. A member keeps its colour whichever members
    are selected (fixed categorical order of all members found); if more
    members were found than colours, the order of the selected members is used."""
    if len(members) > len(style.CATEGORICAL):
        raise ValueError(f"{len(members)} members selected: at most {len(style.CATEGORICAL)} can be "
                         "distinguished by colour; choose them with --members")
    order = sorted(all_members) if len(all_members) <= len(style.CATEGORICAL) else sorted(members)
    return {m: style.CATEGORICAL[order.index(m)] for m in members}


def _date_string(seconds, units):
    """Date of `seconds` since the origin of `units` ("seconds since YYYY-MM-DD hh:mm:ss");
    calendar ignored (offsets only, as in EnOCH). None if the origin cannot be parsed."""
    head, sep, origin = units.partition(" since ")
    if not sep or head.strip() != "seconds":
        return None
    try:
        t0 = np.datetime64(origin.strip().replace(" ", "T"), "s")
    except ValueError:
        return None
    return str(t0 + np.timedelta64(int(round(seconds)), "s"))[:16].replace("T", " ")


def _resolve_grid(grid, groups):
    """Grid file: the given one, else the attribute input.grid_file of the
    trajectory files if that path exists (as given, or relative to the
    directories above the trajectory file)."""
    if grid:
        return grid
    for g in groups:
        if not g.grid_file:
            continue
        candidates = [g.grid_file]
        d = os.path.dirname(os.path.abspath(g.files[0]))
        for _ in range(4):
            candidates.append(os.path.join(d, g.grid_file))
            d = os.path.dirname(d)
        for c in candidates:
            if os.path.isfile(c):
                return c
    return None


def prepare(paths=None, members=None, labels=None, max_particles=None, seed=0):
    """Select and read the groups; return (groups, colors, times)."""
    found = find_trajectory_files(paths or DEFAULTS["paths"])
    if not found:
        raise ValueError(f"no EnOCH trajectory file found in {paths}")
    all_members = sorted({m for m, _ in found})
    all_labels = sorted({l for _, l in found})
    given = bool(members)
    members = sorted(set(members)) if given else all_members
    labels = list(dict.fromkeys(labels)) if labels else all_labels
    for m in members:
        if m not in all_members:
            raise ValueError(f"member {m} not found (available: {all_members})")
    for l in labels:
        if l not in all_labels:
            raise ValueError(f"label '{l}' not found (available: {all_labels})")
    if len(members) > len(style.CATEGORICAL) and not given:
        warnings.warn(f"{len(members)} members found: drawing the first {len(style.CATEGORICAL)} "
                      "(choose with --members)")
        members = members[:len(style.CATEGORICAL)]
    colors = member_colors(all_members, members)
    rng = np.random.default_rng(seed)
    groups = []
    for m in members:
        for l in labels:
            if (m, l) not in found:
                warnings.warn(f"no file for member {m}, label '{l}'")
                continue
            g = read_group(m, l, found[(m, l)])
            if max_particles is not None and g.lon.shape[0] > max_particles:
                keep = np.sort(rng.choice(g.lon.shape[0], max_particles, replace=False))
                g.lon, g.lat, g.time = g.lon[keep], g.lat[keep], g.time[keep]
            groups.append(g)
    units = {g.time_units for g in groups}
    if len(units) != 1:
        raise ValueError(f"trajectory files have different time units: {units}")
    # Common clock: the smallest observation interval, from the first observation.
    steps = [abs(g.interval) for g in groups if g.interval != 0]
    times = output_clock(np.concatenate([g.time.ravel() for g in groups]), min(steps) if steps else 0.0)
    for g in groups:
        g.lon, g.lat = (on_clock(a, g.time, g.interval, times) for a in (g.lon, g.lat))
        g.time = times
    return groups, colors, times


def stack_positions(groups, times, seed=0):
    """Positions of all particles at the common output `times`:
    lon, lat (particle, time) float32 with NaN where absent, and the member of
    each particle. Particles are shuffled once (fixed seed) so that no member
    is systematically drawn on top of the others."""
    n = sum(g.lon.shape[0] for g in groups)
    lon = np.full((n, times.size), np.nan, np.float32)
    lat = np.full((n, times.size), np.nan, np.float32)
    member = np.zeros(n, int)
    k = 0
    for g in groups:
        cols = np.searchsorted(times, g.time)
        sl = slice(k, k + g.lon.shape[0])
        lon[sl, cols], lat[sl, cols] = g.lon, g.lat
        member[sl] = g.member
        k += g.lon.shape[0]
    order = np.random.default_rng(seed).permutation(n)
    return lon[order], lat[order], member[order]


def default_region(lon, lat, pad=0.05):
    ok = np.isfinite(lon) & np.isfinite(lat)
    if not ok.any():
        raise ValueError("no particle position to draw")
    x0, x1, y0, y1 = lon[ok].min(), lon[ok].max(), lat[ok].min(), lat[ok].max()
    dx, dy = max(x1 - x0, 0.1), max(y1 - y0, 0.1)
    return (float(x0 - pad * dx), float(x1 + pad * dx), float(y0 - pad * dy), float(y1 + pad * dy))


def draw_land_and_coast(ax, mask):
    """Land cells in light grey, coastline (land/ocean cell edges) in black."""
    if mask is None:
        return
    ax.pcolormesh(mask.lon_corner, mask.lat_corner, np.where(mask.land, 1.0, np.nan),
                  shading="flat", cmap=ListedColormap([style.LAND]), zorder=1)
    ax.add_collection(LineCollection(coast_segments(mask), colors=COAST_COLOR,
                                     linewidths=COAST_WIDTH, zorder=2))


def particle_figure(paths=None, members=None, labels=None, region=None, dot_size=None, grid=None,
                    frame=None, every=None, fps=None, max_particles=None, seed=None, dpi=None,
                    title=None, output=None):
    """Write the animation (.gif, .mp4) or one frame (.png). Unset arguments take
    the values of `DEFAULTS`. Returns the list of output times drawn [s]."""
    args = dict(DEFAULTS)
    args.update({k: v for k, v in dict(paths=paths, members=members, labels=labels, region=region,
                                       dot_size=dot_size, grid=grid, frame=frame, every=every,
                                       fps=fps, max_particles=max_particles, seed=seed, dpi=dpi,
                                       title=title, output=output).items() if v is not None})
    if args["dot_size"] <= 0 or args["every"] < 1 or args["fps"] < 1:
        raise ValueError("dot_size must be > 0, every and fps ≥ 1")
    groups, colors, times = prepare(args["paths"], args["members"], args["labels"],
                                    args["max_particles"], args["seed"])
    lon, lat, member = stack_positions(groups, times, args["seed"])
    region = tuple(args["region"]) if args["region"] else default_region(lon, lat)
    if not (region[0] < region[1] and region[2] < region[3]):
        raise ValueError(f"region must be LON0 < LON1, LAT0 < LAT1, got {region}")
    grid = _resolve_grid(args["grid"], groups)
    mask = crop(read_land_mask(grid), region) if grid else None
    if grid is None:
        warnings.warn("no grid file found: land and coastline not drawn (give --grid)")

    output = args["output"]
    frames = list(range(0, times.size, args["every"]))
    if output.endswith(".png"):
        frames = [frames[args["frame"]] if -len(frames) <= args["frame"] < len(frames) else None]
        if frames[0] is None:
            raise ValueError(f"frame {args['frame']} out of range (0..{len(range(0, times.size, args['every'])) - 1})")
    dot_colors = np.array([matplotlib.colors.to_rgba(colors[m]) for m in member])
    drawn_labels = sorted({g.label for g in groups})
    drawn_members = sorted(colors)
    units = groups[0].time_units

    aspect = 1 / np.cos(np.deg2rad(0.5 * (region[2] + region[3])))
    with plt.rc_context(style.rc()):
        # Map width 5.2 in; height from the region (degrees of latitude are
        # longer than degrees of longitude by `aspect`), plus room for the
        # axis labels and title; width reduced instead for tall regions.
        map_w = 5.2
        map_h = map_w * (region[3] - region[2]) * aspect / (region[1] - region[0])
        if map_h > 7.5:
            map_w, map_h = map_w * 7.5 / map_h, 7.5
        fig, ax = plt.subplots(figsize=(map_w + 0.9, max(map_h, 1.5) + 0.8), constrained_layout=True)
        style.apply(ax)
        draw_land_and_coast(ax, mask)
        ax.set_xlim(region[0], region[1])
        ax.set_ylim(region[2], region[3])
        ax.set_aspect(aspect)
        ax.set_xlabel("longitude [°E]")
        ax.set_ylabel("latitude [°N]")
        dots = ax.scatter([], [], s=args["dot_size"] ** 2, marker="o", linewidths=0, zorder=3)
        if len(drawn_members) >= 2:
            ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=5, color=colors[m],
                                      label=f"member {m}") for m in drawn_members],
                      loc="upper right", frameon=True, facecolor=style.SURFACE, edgecolor=style.GRIDLINE)
        name = args["title"] or " · ".join(
            [("labels " if len(drawn_labels) > 1 else "label ") + ", ".join(drawn_labels)] +
            ([f"member {drawn_members[0]}"] if len(drawn_members) == 1 else []))
        title = ax.set_title("", loc="left")

        def draw(n):
            ok = np.isfinite(lon[:, n]) & np.isfinite(lat[:, n])
            dots.set_offsets(np.column_stack([lon[ok, n], lat[ok, n]]))
            dots.set_facecolors(dot_colors[ok])
            date = _date_string(times[n], units)
            days = (times[n] - times[0]) / 86400.0
            when = f"{date} (day {days:.2f})" if date else f"day {days:.2f}"
            title.set_text(f"{name}   {when}   {ok.sum()} particles")
            return dots, title

        if output.endswith(".png"):
            draw(frames[0])
            fig.savefig(output, dpi=args["dpi"])
        else:
            anim = FuncAnimation(fig, draw, frames=frames, blit=False)
            if output.endswith(".mp4"):
                if not FFMpegWriter.isAvailable():
                    raise RuntimeError("ffmpeg not available: write a .gif instead")
                writer = FFMpegWriter(fps=args["fps"])
            elif output.endswith(".gif"):
                writer = PillowWriter(fps=args["fps"])
            else:
                raise ValueError(f"output must end with .gif, .mp4 or .png: {output}")
            anim.save(output, writer=writer, dpi=args["dpi"])
        plt.close(fig)
    return [float(times[n]) for n in frames]


def main(argv=None):
    d = DEFAULTS
    parser = argparse.ArgumentParser(
        description="Particle positions of EnOCH trajectory files at each output time "
                    "(animation, or one frame), one colour per member.")
    parser.add_argument("paths", nargs="*", default=d["paths"],
                        help="trajectory files or directories holding them (default: .)")
    parser.add_argument("--members", type=int, nargs="+",
                        help="members to draw (default: all found, at most 8)")
    parser.add_argument("--labels", nargs="+", help="labels of the particle sets (default: all found)")
    parser.add_argument("--region", type=float, nargs=4, metavar=("LON0", "LON1", "LAT0", "LAT1"),
                        help="map region [°] (default: extent of the particles + 5 %%)")
    parser.add_argument("--dot-size", type=float, default=d["dot_size"],
                        help=f"dot diameter [points] (default {d['dot_size']})")
    parser.add_argument("--grid", help="NEMO mesh_mask or CROCO grid file for land and coastline "
                                       "(default: input.grid_file of the trajectory files, if found)")
    parser.add_argument("--frame", type=int, default=d["frame"],
                        help="frame written for a .png output (default -1: last)")
    parser.add_argument("--every", type=int, default=d["every"],
                        help="draw one output time in EVERY (default 1)")
    parser.add_argument("--fps", type=int, default=d["fps"], help=f"frames per second (default {d['fps']})")
    parser.add_argument("--max-particles", type=int,
                        help="random subset of particles per member and label (default: all)")
    parser.add_argument("--seed", type=int, default=d["seed"], help="seed of the subset and drawing order")
    parser.add_argument("--dpi", type=int, default=d["dpi"])
    parser.add_argument("--title", help="title (default: labels and member)")
    parser.add_argument("-o", "--output", default=d["output"],
                        help=f"output .gif, .mp4 or .png (default {d['output']})")
    a = parser.parse_args(argv)
    drawn = particle_figure(paths=a.paths, members=a.members, labels=a.labels, region=a.region,
                            dot_size=a.dot_size, grid=a.grid, frame=a.frame, every=a.every,
                            fps=a.fps, max_particles=a.max_particles, seed=a.seed, dpi=a.dpi,
                            title=a.title, output=a.output)
    print(f"wrote {a.output} ({len(drawn)} frame{'s' if len(drawn) > 1 else ''})")


if __name__ == "__main__":
    main()
