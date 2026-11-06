"""Tests of the EnOCH visualization tools (standard library unittest).

Run from the visualization directory:  python -m unittest discover -s tests
"""
import os
import tempfile
import unittest
import warnings

import numpy as np
import xarray as xr
from PIL import Image

from enoch_viz import style
from enoch_viz.animate import animate
from enoch_viz.data import read_land_mask, read_trajectories, subsample
from enoch_viz.trajectories import plot_trajectories, source_colors, track_segments


def write_trajectory_file(path, ntraj=6, nobs=5, lost=True):
    """Small file with the layout written by `enoch advect`."""
    obs = np.arange(nobs)
    lon = np.array([np.linspace(0.0, 1.0, nobs) + 0.1 * k for k in range(ntraj)])
    lat = np.array([np.full(nobs, 45.0 + 0.1 * k) for k in range(ntraj)])
    lon[0, :2] = np.nan                       # released at obs 2
    lat[0, :2] = np.nan
    lon_lost = np.full(ntraj, np.nan)
    lat_lost = np.full(ntraj, np.nan)
    if lost:
        lon[1, 3:] = np.nan                   # lost after obs 2
        lat[1, 3:] = np.nan
        lon_lost[1], lat_lost[1] = 0.8, 45.1
    ds = xr.Dataset(
        {"time": (("obs",), 21600.0 * obs, {"units": "seconds since 2000-01-01 00:00:00"}),
         "lon": (("trajectory", "obs"), lon), "lat": (("trajectory", "obs"), lat),
         "depth": (("trajectory", "obs"), np.full((ntraj, nobs), 10.0)),
         "temp": (("trajectory", "obs"), lon * 2 + 10, {"units": "degC"}),
         "source": (("trajectory",), np.array([1, 1, 1, 2, 2, 2][:ntraj], dtype=np.int32)),
         "status": (("trajectory",), np.array([1, 2, 1, 1, 1, 1][:ntraj], dtype=np.int8)),
         "lon_lost": (("trajectory",), lon_lost), "lat_lost": (("trajectory",), lat_lost)},
        coords={"trajectory": np.arange(1, ntraj + 1)},
        attrs={"label": "A", "member": 1, "featureType": "trajectory"})
    ds.to_netcdf(path)


def write_mesh_mask(path):
    lon = np.arange(-0.5, 2.01, 0.25)
    lat = np.arange(44.5, 46.01, 0.25)
    glamt, gphit = np.meshgrid(lon, lat)
    tmask = np.ones((1, 2, lat.size, lon.size), dtype=np.int8)
    tmask[0, :, :, -2:] = 0
    xr.Dataset({"glamt": (("t", "y", "x"), glamt[None]), "gphit": (("t", "y", "x"), gphit[None]),
                "tmask": (("t", "z", "y", "x"), tmask)}).to_netcdf(path)


class TestData(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.traj = os.path.join(self.dir.name, "traj.nc")
        self.mesh = os.path.join(self.dir.name, "mesh.nc")
        write_trajectory_file(self.traj)
        write_mesh_mask(self.mesh)

    def tearDown(self):
        self.dir.cleanup()

    def test_read(self):
        t = read_trajectories(self.traj)
        self.assertEqual(t.lon.shape, (6, 5))
        np.testing.assert_allclose(t.days, [0, 0.25, 0.5, 0.75, 1.0])
        self.assertEqual(list(t.tracers), ["temp"])
        self.assertEqual(t.tracers["temp"][1], "degC")
        self.assertEqual((t.label, t.member), ("A", "1"))
        lon, lat, land = read_land_mask(self.mesh)
        self.assertEqual(land.shape, lon.shape)
        self.assertTrue(land[:, -1].all() and not land[:, 0].any())

    def test_helpers(self):
        self.assertTrue(np.array_equal(subsample(5, 10), np.arange(5)))
        s = subsample(100, 10, seed=3)
        self.assertEqual(len(s), 10)
        self.assertTrue(np.array_equal(s, subsample(100, 10, seed=3)))
        self.assertTrue(np.all(np.diff(s) > 0))
        colors = source_colors([2, 1, 0, 2])
        self.assertEqual((colors[1], colors[2], colors[0]),
                         (style.CATEGORICAL[0], style.CATEGORICAL[1], style.INK_MUTED))
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            many = source_colors(range(1, 11))
            self.assertEqual(len(set(many[k] for k in range(1, 11))), 1)
            self.assertTrue(w)
        lon = np.array([np.nan, 0.0, 1.0, np.nan, 2.0, 3.0])
        segs, vals = track_segments(lon, lon, lon)
        self.assertEqual(segs.shape, (2, 2, 2))
        np.testing.assert_allclose(vals, [0.5, 2.5])

    def test_figures(self):
        out = os.path.join(self.dir.name, "map.png")
        plot_trajectories([self.traj, self.traj], grid=self.mesh, output=out)
        self.assertGreater(os.path.getsize(out), 10000)
        out2 = os.path.join(self.dir.name, "map_temp.png")
        plot_trajectories([self.traj], grid=self.mesh, color="temp", output=out2)
        self.assertTrue(os.path.isfile(out2))
        with self.assertRaises(ValueError):
            plot_trajectories([self.traj], color="salt", output=out2)
        gif = os.path.join(self.dir.name, "anim.gif")
        self.assertEqual(animate(self.traj, grid=self.mesh, output=gif, tail=2), 5)
        with Image.open(gif) as im:
            self.assertEqual(im.n_frames, 5)
        animate(self.traj, color="temp", output=gif)


if __name__ == "__main__":
    unittest.main()
