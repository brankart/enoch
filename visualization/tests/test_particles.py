"""Tests of enoch_viz.particles and enoch_viz.coast (standard library unittest).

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
from enoch_viz.coast import coast_segments, crop, read_land_mask
from enoch_viz.particles import (DEFAULTS, find_trajectory_files, main, member_colors,
                                 particle_figure, prepare, stack_positions)


def write_member_file(path, member, label, ntraj=4, nobs=5, part="1/1", ids=None, t0=0.0,
                      grid_file=""):
    """Trajectory file as written by `enoch advect` (lon of particle k = member + k/10 + obs/100)."""
    obs = np.arange(nobs)
    ids = np.arange(1, ntraj + 1) if ids is None else ids
    lon = np.array([member + 0.1 * k + 0.01 * obs for k in ids], dtype=float)
    lat = np.full((len(ids), nobs), 45.0)
    lon[0, :2] = np.nan                     # first particle released at obs 2
    lat[0, :2] = np.nan
    ds = xr.Dataset(
        {"time": (("obs",), t0 + 3600.0 * obs, {"units": "seconds since 2000-01-01 00:00:00"}),
         "lon": (("trajectory", "obs"), lon), "lat": (("trajectory", "obs"), lat),
         "source": (("trajectory",), np.ones(len(ids), np.int32))},
        coords={"trajectory": ids},
        attrs={"label": label, "member": member, "part": part, "input.grid_file": grid_file})
    ds.to_netcdf(path)


def write_nemo_mesh(path, land_col=None):
    """Regular 0.5° NEMO mesh_mask: T at (i/2, 44 + j/2), f at T + 0.25°."""
    lon, lat = np.meshgrid(np.arange(0, 6.01, 0.5), np.arange(44, 47.01, 0.5))
    tmask = np.ones((1, 2) + lon.shape, np.int8)
    if land_col is not None:
        tmask[0, :, :, land_col] = 0
    xr.Dataset({"glamt": (("t", "y", "x"), lon[None]), "gphit": (("t", "y", "x"), lat[None]),
                "glamf": (("t", "y", "x"), lon[None] + 0.25), "gphif": (("t", "y", "x"), lat[None] + 0.25),
                "tmask": (("t", "z", "y", "x"), tmask)}).to_netcdf(path)


class TestCoast(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.dir.cleanup()

    def test_nemo_mask_and_coast(self):
        path = os.path.join(self.dir.name, "mesh.nc")
        write_nemo_mesh(path, land_col=4)                     # land column at lon = 2°
        m = read_land_mask(path)
        self.assertEqual(m.lon_corner.shape, (m.lon.shape[0] + 1, m.lon.shape[1] + 1))
        # f points are the north-east corners; the extrapolated first row and
        # column fall exactly on the regular grid.
        np.testing.assert_allclose(m.lon_corner[0, :], np.arange(-0.25, 6.26, 0.5))
        np.testing.assert_allclose(m.lat_corner[:, 0], np.arange(43.75, 47.26, 0.5))
        segs = coast_segments(m)
        ny = m.lon.shape[0]
        self.assertEqual(len(segs), 2 * ny)                   # both sides of the land column
        self.assertEqual(sorted(set(np.round(segs[:, :, 0].ravel(), 6))), [1.75, 2.25])
        sub = crop(m, (2.6, 3.4, 44.6, 45.4), margin=1)
        self.assertEqual(sub.lon.shape, (3, 3))          # T point (3°, 45°) ± 1 cell
        self.assertIsNone(crop(m, (20, 21, 0, 1)))

    def test_croco_mask(self):
        path = os.path.join(self.dir.name, "croco.nc")
        lon, lat = np.meshgrid(np.arange(40, 42.01, 0.25), np.arange(-20, -18.99, 0.25))
        mask = np.ones(lon.shape)
        mask[2, 3] = 0                                          # one land cell
        xr.Dataset({"lon_rho": (("eta_rho", "xi_rho"), lon), "lat_rho": (("eta_rho", "xi_rho"), lat),
                    "mask_rho": (("eta_rho", "xi_rho"), mask),
                    "lon_psi": (("eta_psi", "xi_psi"), 0.5 * (lon[:-1, :-1] + lon[1:, 1:])),
                    "lat_psi": (("eta_psi", "xi_psi"), 0.5 * (lat[:-1, :-1] + lat[1:, 1:]))}).to_netcdf(path)
        m = read_land_mask(path)
        np.testing.assert_allclose(m.lon_corner[0, :], np.arange(39.875, 42.126, 0.25))
        np.testing.assert_allclose(m.lat_corner[-1, :], -18.875)
        segs = coast_segments(m)
        self.assertEqual(len(segs), 4)                          # the 4 edges of the land cell
        np.testing.assert_allclose(sorted(set(segs[:, :, 0].ravel())), [40.625, 40.875])
        np.testing.assert_allclose(sorted(set(segs[:, :, 1].ravel())), [-19.625, -19.375])
        bad = os.path.join(self.dir.name, "bad.nc")
        xr.Dataset({"x": (("a",), [1.0])}).to_netcdf(bad)
        with self.assertRaises(ValueError):
            read_land_mask(bad)


class TestParticles(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        d = self.out = os.path.join(self.dir.name, "output")
        os.makedirs(d)
        self.mesh = os.path.join(self.dir.name, "mesh.nc")
        write_nemo_mesh(self.mesh, land_col=12)
        for m in (1, 2, 3):
            write_member_file(os.path.join(d, f"traj_A_m{m}.nc"), m, "A", grid_file="mesh.nc")
        # Member 2, label B, written in two parts.
        write_member_file(os.path.join(d, "traj_B_m2_p1of2.nc"), 2, "B", part="1/2", ids=np.array([1, 2]))
        write_member_file(os.path.join(d, "traj_B_m2_p2of2.nc"), 2, "B", part="2/2", ids=np.array([3, 4, 5]))
        xr.Dataset({"lon": (("trajectory",), [1.0])}).to_netcdf(os.path.join(d, "particles_A.nc"))

    def tearDown(self):
        self.dir.cleanup()

    def test_discovery_and_selection(self):
        found = find_trajectory_files([self.out])
        self.assertEqual(sorted(found), [(1, "A"), (2, "A"), (2, "B"), (3, "A")])   # seed file ignored
        self.assertEqual(len(found[(2, "B")]), 2)
        groups, colors, times = prepare([self.out], members=[2], labels=["B"])
        self.assertEqual(len(groups), 1)
        self.assertEqual(groups[0].lon.shape, (5, 5))          # parts joined
        np.testing.assert_allclose(times, 3600.0 * np.arange(5))
        groups, colors, _ = prepare([self.out])
        self.assertEqual(len(groups), 4)
        with self.assertRaises(ValueError):
            prepare([self.out], members=[7])
        with self.assertRaises(ValueError):
            prepare([self.out], labels=["Z"])
        os.remove(os.path.join(self.out, "traj_B_m2_p2of2.nc"))
        with self.assertRaises(ValueError):                    # incomplete parts
            find_trajectory_files([self.out])

    def test_member_colors(self):
        all_colors = member_colors([1, 2, 3], [1, 2, 3])
        self.assertEqual(all_colors, {m: style.CATEGORICAL[m - 1] for m in (1, 2, 3)})
        self.assertEqual(member_colors([1, 2, 3], [2, 3]), {2: all_colors[2], 3: all_colors[3]})
        many = list(range(1, 31))
        self.assertEqual(member_colors(many, [5, 17]), {5: style.CATEGORICAL[0], 17: style.CATEGORICAL[1]})
        with self.assertRaises(ValueError):
            member_colors(many, many[:9])
        with tempfile.TemporaryDirectory() as d:
            for m in range(1, 10):
                write_member_file(os.path.join(d, f"t{m}.nc"), m, "A")
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                groups, colors, _ = prepare([d])
                self.assertEqual(sorted(colors), list(range(1, 9)))      # first 8 by default
                self.assertTrue(any("first 8" in str(x.message) for x in w))

    def test_positions(self):
        groups, _, times = prepare([self.out], labels=["A"])
        lon, lat, member = stack_positions(groups, times)
        self.assertEqual(lon.shape, (12, 5))
        self.assertEqual(sorted(np.bincount(member)[1:]), [4, 4, 4])
        self.assertEqual(np.isnan(lon[:, 0]).sum(), 3)          # one unreleased particle per member
        # Positions are unchanged by the shuffle: member m, particle k at obs n.
        for i in range(12):
            ok = np.isfinite(lon[i])
            k = np.round((lon[i, ok][0] - member[i] - 0.01 * np.flatnonzero(ok)[0]) / 0.1)
            np.testing.assert_allclose(lon[i, ok], member[i] + 0.1 * k + 0.01 * np.flatnonzero(ok),
                                       atol=1e-5)
        # Files with shifted output times are placed on the union of times.
        with tempfile.TemporaryDirectory() as d:
            write_member_file(os.path.join(d, "a.nc"), 1, "A", nobs=3)
            write_member_file(os.path.join(d, "b.nc"), 2, "A", nobs=3, t0=7200.0)
            groups, _, times = prepare([d])
            np.testing.assert_allclose(times, 3600.0 * np.arange(5))
            lon, _, member = stack_positions(groups, times)
            self.assertTrue(np.isnan(lon[member == 2][:, :2]).all())
            self.assertTrue(np.isnan(lon[member == 1][:, 3:]).all())

    def test_age_layout_parts(self):
        """Current layout (time(trajectory, obs)): two parts released at different
        times, one in the middle of a clock interval, joined on the common clock."""
        with tempfile.TemporaryDirectory() as d:
            for k, (release, ids) in enumerate(((0.0, [1, 2]), (5400.0, [3, 4])), start=1):
                obs = np.arange(3)
                time = np.full((2, 3), release) + 3600.0 * obs
                lon = np.array([[1.0 + 0.1 * i + 0.01 * o for o in obs] for i in ids])
                xr.Dataset({"time": (("trajectory", "obs"), time, {"units": "seconds since 2000-01-01"}),
                            "lon": (("trajectory", "obs"), lon), "lat": (("trajectory", "obs"), lon + 44)},
                           coords={"trajectory": ids},
                           attrs={"label": "P", "member": 1, "part": f"{k}/2",
                                  "obs_interval_s": 3600.0}).to_netcdf(os.path.join(d, f"p{k}.nc"))
            groups, _, times = prepare([d])
            np.testing.assert_allclose(times, 3600.0 * np.arange(4))      # up to 5400 + 7200
            lon = groups[0].lon
            np.testing.assert_allclose(lon[0], [1.1, 1.11, 1.12, np.nan], atol=1e-6)
            np.testing.assert_allclose(lon[2], [np.nan, np.nan, 1.305, 1.315], atol=1e-6)

    def test_figures(self):
        gif = os.path.join(self.dir.name, "p.gif")
        drawn = particle_figure(paths=[self.out], grid=self.mesh, output=gif)
        self.assertEqual(len(drawn), 5)
        with Image.open(gif) as im:
            self.assertEqual(im.n_frames, 5)
        drawn = particle_figure(paths=[self.out], members=[1, 3], labels=["A"], every=2,
                                region=(0, 6, 44, 47), dot_size=6, output=gif)   # grid from attributes
        self.assertEqual(drawn, [0.0, 7200.0, 14400.0])
        png = os.path.join(self.dir.name, "p.png")
        self.assertEqual(particle_figure(paths=[self.out], frame=1, output=png), [3600.0])
        self.assertGreater(os.path.getsize(png), 5000)
        self.assertEqual(particle_figure(paths=[self.out], output=png), [14400.0])  # default: last
        with self.assertRaises(ValueError):
            particle_figure(paths=[self.out], frame=9, output=png)
        with self.assertRaises(ValueError):
            particle_figure(paths=[self.out], region=(3, 1, 44, 47), output=png)
        with self.assertRaises(ValueError):
            particle_figure(paths=[self.out], output=os.path.join(self.dir.name, "p.jpg"))
        with self.assertRaises(ValueError):
            particle_figure(paths=[self.out], dot_size=0, output=png)
        main([self.out, "--members", "2", "--labels", "A", "B", "--dot-size", "3",
              "--region", "1", "4", "44", "46", "-o", png])
        self.assertTrue(os.path.isfile(png))
        self.assertEqual(DEFAULTS["output"], "particles.gif")


if __name__ == "__main__":
    unittest.main()
