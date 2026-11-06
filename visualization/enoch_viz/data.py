"""Reading EnOCH trajectory files and NEMO-like grid files with xarray.

Trajectory files (written by ``enoch advect``): dimensions (trajectory, obs),
``time(obs)``, ``lon/lat/depth(trajectory, obs)`` with NaN where a particle has no
position (not yet released, or lost), per-trajectory ``status``, ``source``,
``lon_lost``/``lat_lost``, optional tracer variables (trajectory, obs).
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
    days: np.ndarray           # (obs,) days since the first output
    source: np.ndarray         # (trajectory,)
    status: np.ndarray
    lon_lost: np.ndarray
    lat_lost: np.ndarray
    tracers: dict              # name -> (values (trajectory, obs), units)
    label: str
    member: str


def read_trajectories(path):
    """Read one trajectory file into numpy arrays."""
    with xr.open_dataset(path, decode_times=False) as ds:
        for name in ("lon", "lat", "time"):
            if name not in ds:
                raise ValueError(f"{path}: variable '{name}' missing (not an EnOCH trajectory file?)")
        lon = ds["lon"].transpose("trajectory", "obs").values.astype(float)
        lat = ds["lat"].transpose("trajectory", "obs").values.astype(float)
        time = ds["time"].values.astype(float)
        n = lon.shape[0]
        tracers = {}
        for name, var in ds.data_vars.items():
            if name not in TRAJECTORY_VARIABLES and set(var.dims) == {"trajectory", "obs"}:
                tracers[name] = (var.transpose("trajectory", "obs").values.astype(float),
                                 var.attrs.get("units", ""))
        nan = np.full(n, np.nan)
        return Trajectories(
            path=str(path), lon=lon, lat=lat, days=(time - time[0]) / 86400.0,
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
