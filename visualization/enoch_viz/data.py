"""Reading EnOCH trajectory files and NEMO-like grid files with xarray.

Trajectory files (written by ``enoch advect``): dimensions (trajectory, obs),
``time/lon/lat/depth(trajectory, obs)`` with NaN where a particle has no
position, per-trajectory ``status``, ``source``, ``lon_lost``/``lat_lost``,
optional tracer variables (trajectory, obs). Observation k of a particle is at
``release_time + k * obs_interval_s`` (k from 0). Files of earlier versions,
with ``time(obs)`` shared by all particles, are also read.

Figures at common dates (animations) use a regular clock (``output_clock``)
and the positions at those dates (``on_clock``): exact at the observation
times, linearly interpolated in time between two consecutive observations of
a particle otherwise (for display only).
"""
from dataclasses import dataclass

import numpy as np
import xarray as xr

TRAJECTORY_VARIABLES = {"trajectory", "time", "lon", "lat", "depth", "release_time", "source",
                        "status", "time_lost", "lon_lost", "lat_lost", "depth_lost"}


@dataclass
class Trajectories:
    path: str
    lon: np.ndarray            # (trajectory, obs)
    lat: np.ndarray
    days: np.ndarray           # (obs,) days since the first output (former layout), age in days
                               # (by observation), or clock days (on_common_clock)
    source: np.ndarray         # (trajectory,)
    status: np.ndarray
    lon_lost: np.ndarray
    lat_lost: np.ndarray
    tracers: dict              # name -> (values (trajectory, obs), units)
    label: str
    member: str


def observation_times(ds):
    """Times of the observations, (trajectory, obs): the variable time(trajectory, obs),
    or the former time(obs) shared by all particles."""
    t = ds["time"]
    shape = (ds.sizes["trajectory"], ds.sizes["obs"])
    if t.dims == ("obs",):
        return np.broadcast_to(t.values.astype(float), shape).copy()
    return t.transpose("trajectory", "obs").values.astype(float)


def observation_interval(ds, times):
    """Interval between consecutive observations [s], signed (< 0 backward)."""
    if "obs_interval_s" in ds.attrs:
        return float(ds.attrs["obs_interval_s"])
    d = np.diff(times, axis=1)
    d = d[np.isfinite(d) & (d != 0)]
    return float(d.flat[0]) if d.size else 0.0


def output_clock(times, interval):
    """Regular clock t_min, t_min + |interval|, ... covering the finite `times`."""
    finite = times[np.isfinite(times)]
    if finite.size == 0:
        return np.zeros(0)
    t0, t1 = finite.min(), finite.max()
    if interval == 0 or t1 == t0:
        return np.unique(finite)
    step = abs(interval)
    return t0 + step * np.arange(int(np.floor((t1 - t0) / step + 1e-9)) + 1)


def on_clock(values, times, interval, clock):
    """`values` (trajectory, obs), observed at `times` (observation k of particle i at
    times[i, 0] + k * interval), at the `clock` times: exact at an observation,
    linearly interpolated between two consecutive observations, NaN elsewhere."""
    n, nobs = values.shape
    out = np.full((n, clock.size), np.nan, dtype=values.dtype)
    if n == 0 or clock.size == 0 or interval == 0:
        if interval == 0 and n > 0:                  # single observation
            for j, c in enumerate(clock):
                hit = times[:, 0] == c
                out[hit, j] = values[hit, 0]
        return out
    f = (clock[None, :] - times[:, :1]) / interval          # fractional observation index
    k = np.floor(f + 1e-9)
    w = np.where(f - k < 1e-9, 0.0, f - k)
    ok = np.isfinite(f) & (k >= 0) & (k <= nobs - 1) & ((w == 0) | (k + 1 <= nobs - 1))
    k0 = np.where(ok, k, 0).astype(int)
    k1 = np.where(ok & (w > 0), k0 + 1, k0)
    v0 = np.take_along_axis(values, k0, axis=1)
    v1 = np.take_along_axis(values, k1, axis=1)
    out[ok] = ((1 - w) * v0 + w * v1)[ok]
    return out


def read_trajectories(path, on_common_clock=False):
    """Read one trajectory file into numpy arrays: by observation (index since the
    release), or with `on_common_clock`, at the dates of a regular clock with the
    observation interval (see ``on_clock``; for animations)."""
    with xr.open_dataset(path, decode_times=False) as ds:
        for name in ("lon", "lat", "time"):
            if name not in ds:
                raise ValueError(f"{path}: variable '{name}' missing (not an EnOCH trajectory file?)")
        lon = ds["lon"].transpose("trajectory", "obs").values.astype(float)
        lat = ds["lat"].transpose("trajectory", "obs").values.astype(float)
        times = observation_times(ds)
        n = lon.shape[0]
        tracers = {}
        for name, var in ds.data_vars.items():
            if name not in TRAJECTORY_VARIABLES and set(var.dims) == {"trajectory", "obs"}:
                tracers[name] = (var.transpose("trajectory", "obs").values.astype(float),
                                 var.attrs.get("units", ""))
        interval = observation_interval(ds, times)
        if ds["time"].dims == ("obs",):
            time = ds["time"].values.astype(float)
        else:                                       # by observation: age since the release
            time = abs(interval) * np.arange(lon.shape[1])
        if on_common_clock:
            time = output_clock(times, interval)
            lon, lat = (on_clock(a, times, interval, time) for a in (lon, lat))
            tracers = {k: (on_clock(v, times, interval, time), u) for k, (v, u) in tracers.items()}
        nan = np.full(n, np.nan)
        days = (time - time[0]) / 86400.0 if time.size else time
        return Trajectories(
            path=str(path), lon=lon, lat=lat, days=days,
            source=ds["source"].values.astype(int) if "source" in ds else np.zeros(n, int),
            status=ds["status"].values.astype(int) if "status" in ds else np.ones(n, int),
            lon_lost=ds["lon_lost"].values.astype(float) if "lon_lost" in ds else nan,
            lat_lost=ds["lat_lost"].values.astype(float) if "lat_lost" in ds else nan,
            tracers=tracers, label=str(ds.attrs.get("label", "")),
            member=str(ds.attrs.get("member", "")))


def read_land_mask(path):
    """Longitudes, latitudes (T points, 2-D) and surface land mask (True = land)."""
    with xr.open_dataset(path) as ds:
        lon = ds["glamt"].isel(t=0).values
        lat = ds["gphit"].isel(t=0).values
        land = ds["tmask"].isel(t=0, z=0).values == 0
        return lon, lat, land


def subsample(n, max_particles, seed=0):
    """Indices of at most ``max_particles`` of ``n`` particles (reproducible, sorted)."""
    if max_particles is None or n <= max_particles:
        return np.arange(n)
    rng = np.random.default_rng(seed)
    return np.sort(rng.choice(n, size=max_particles, replace=False))
