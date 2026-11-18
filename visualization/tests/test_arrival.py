"""Tests of enoch_viz.arrival (standard library unittest).

Run from the visualization directory:  python -m unittest discover -s tests
"""
import os
import tempfile
import unittest
import warnings
from unittest import mock

import numpy as np
import xarray as xr
from matplotlib.axes import Axes
from PIL import Image

from enoch_viz.arrival import arrival_figure, compute, main, read_table
from enoch_viz.connectivity import read_bins, usable

from test_connectivity import BIN, DAY, NB, ND, START, released, write_count_file


def write_area_file(path, member, n=3000, table=True, count="first"):
    """Connectivity file with destination `box` (event_box from known particle
    events) and its per-particle table. Returns the known (release bin,
    delay bin 1-based or 0, depth)."""
    write_count_file(path, member, blocks=(1,), occupancy=False)
    with xr.open_dataset(path, decode_times=False) as ds:
        ds = ds.load()
    ds = ds.drop_vars("first_arrival_b1")
    ds.attrs["connectivity.max_delay_s"] = ND * BIN
    rng = np.random.default_rng(10 + member)
    rt = START + rng.uniform(0, NB * BIN, n)
    tau = rng.uniform(0, ND * BIN, n)
    tau[:10] = BIN * (np.arange(10) % (ND + 1))                         # exact bin ends, and 0
    none = rng.random(n) < 0.4
    z = rng.uniform(0, 95, n)
    b = ((rt - START) // BIN).astype(int)
    a = np.where(none, 0, np.clip(np.ceil(tau / BIN - 1e-9), 1, ND)).astype(int)
    ev = np.zeros((ND, NB), np.int32)
    np.add.at(ev, (a[~none] - 1, b[~none]), 1)
    ds["event_box"] = (("delay", "release"), ev, {"condition": "in box", "count": count, "reset": "none"})
    if table:
        ds["particle_release_time"] = (("particle",), rt)
        ds["box_time"] = (("particle",), np.where(none, np.nan, rt + tau))
        ds["box_depth"] = (("particle",), np.where(none, np.nan, z).astype(np.float32))
    ds.to_netcdf(path)
    return b, a, z


class TestArrival(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.d = self.dir.name
        self.known = {m: write_area_file(os.path.join(self.d, f"conn_x_m{m}.nc"), m) for m in (1, 2, 3)}
        self.bins = read_bins(os.path.join(self.d, "conn_x_m1.nc"))

    def tearDown(self):
        self.dir.cleanup()

    def ref(self, m, rb, w, a_max, edges, k=1, conditional=False):
        b, a, z = self.known[m]
        wb = np.zeros(NB)
        wb[rb] = w
        R = wb @ released(m)
        sel = (a >= 1) & (a <= a_max + 1) & (wb[b] > 0)
        den = wb[b[sel]].sum() if conditional else R
        cdf = np.array([wb[b[(a >= 1) & (a <= j + 1)]].sum() for j in range(a_max + 1)]) / den
        h, _ = np.histogram(z[sel], bins=edges, weights=wb[b[sel]])
        g = (a[sel] - 1) // k
        joint = np.zeros((int(np.ceil((a_max + 1) / k)), edges.size - 1))
        iz = np.searchsorted(edges, z[sel], side="right") - 1
        ok = (iz >= 0) & (iz < edges.size - 1)
        np.add.at(joint, (g[ok], iz[ok]), wb[b[sel]][ok])
        return cdf, h / (den * np.diff(edges)), joint / den

    def test_window_values(self):
        res = compute([self.d], "box", ["2000-01-13"], 10, plots=["time", "depth", "joint"], depth_step=10,
                      depth_max=100, delay_step=10)
        w = res["windows"][0]
        b = int(np.argmin(np.abs(0.5 * (self.bins.release_start + self.bins.release_end) - 12 * DAY)))
        rb, ww = np.arange(b - 1, b + 2), np.array([0.5, 1.0, 0.5])
        np.testing.assert_array_equal(w["rbins"], rb)
        edges = np.arange(0, 101, 10.0)
        for i, m in enumerate((1, 2, 3)):
            cdf, pdf, joint = self.ref(m, rb, ww, ND - 1, edges, k=2)
            np.testing.assert_allclose(w["time"][i], cdf, rtol=1e-12)
            np.testing.assert_allclose(w["depth"][i], pdf, rtol=1e-12)
            np.testing.assert_allclose(w["joint"][i], joint, rtol=1e-12, atol=1e-15)
        np.testing.assert_allclose(w["time_stat"], np.median(w["time"], axis=0))
        # consistency: Σ p Δz = F(D_max) = Σ joint (all depths in 0–100 m)
        np.testing.assert_allclose((w["depth"] * 10).sum(axis=1), w["time"][:, -1], rtol=1e-12)
        np.testing.assert_allclose(w["joint"].sum(axis=(1, 2)), w["time"][:, -1], rtol=1e-12)

    def test_average_conditional_max_delay(self):
        res = compute([self.d], "box", average=True, max_delay=10, conditional=True, depth_step=5,
                      depth_max=100, stat="mean")
        w = res["windows"][0]
        rb = np.flatnonzero(usable(self.bins, 10 * DAY))
        np.testing.assert_array_equal(w["rbins"], rb)
        for i, m in enumerate((1, 2, 3)):
            cdf, pdf, _ = self.ref(m, rb, np.ones(rb.size), 1, np.arange(0, 101, 5.0), conditional=True)
            np.testing.assert_allclose(w["time"][i], cdf, rtol=1e-12)
            np.testing.assert_allclose(w["depth"][i], pdf, rtol=1e-12)
        self.assertAlmostEqual(w["time"][0, -1], 1.0)
        np.testing.assert_allclose(w["time_stat"], w["time"].mean(axis=0))

    def test_table_reproduces_events(self):
        for m in (1, 2, 3):
            p = os.path.join(self.d, f"conn_x_m{m}.nc")
            b, a, _ = read_table(p, "box")
            h = np.zeros((ND, NB), int)
            np.add.at(h, (a - 1, b), 1)
            with xr.open_dataset(p, decode_times=False) as ds:
                np.testing.assert_array_equal(h, ds["event_box"].transpose("delay", "release").values)

    def test_errors(self):
        for kw in (dict(destination="nothing", average=True),
                   dict(destination="box"),                                          # no window
                   dict(destination="box", average=True, release_time=["2000-01-13"]),
                   dict(destination="box", release_time=["2000-03-01"]),             # outside complete data
                   dict(destination="box", average=True, max_delay=7),               # not a bin end
                   dict(destination="box", average=True, plots=["map"]),
                   dict(destination="box", average=True, delay_step=7, plots=["joint"])):
            with self.assertRaises(ValueError, msg=str(kw)):
                compute([self.d], **kw)
        with self.assertRaises(ValueError):                                          # {date} needed
            arrival_figure([self.d], destination="box", release_time=["2000-01-13", "2000-01-23"],
                           output=os.path.join(self.d, "a.png"))

    def test_no_table_and_entries(self):
        d2 = os.path.join(self.d, "other")
        os.mkdir(d2)
        write_area_file(os.path.join(d2, "conn_y_m1.nc"), 1, table=False)
        compute([d2], "box", average=True, plots=["time"])                            # time only: fine
        with self.assertRaises(ValueError):
            compute([d2], "box", average=True, plots=["time", "depth"])
        d3 = os.path.join(self.d, "entries")
        os.mkdir(d3)
        write_area_file(os.path.join(d3, "conn_y_m1.nc"), 1, count="entries")
        with self.assertRaises(ValueError):
            compute([d3], "box", average=True, plots=["time"])

    def test_depth_outside_bins_warns(self):
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            compute([self.d], "box", average=True, depth_step=10, depth_max=50)
        self.assertTrue(any("outside the depth bins" in str(x.message) for x in wl))

    def test_negative_depth_in_first_bin(self):
        p = os.path.join(self.d, "conn_x_m1.nc")
        with xr.open_dataset(p, decode_times=False) as ds:
            ds = ds.load()
        z = ds["box_depth"].values.copy()
        idx = np.flatnonzero(np.isfinite(z))[:200]
        z[idx] = -0.5
        ds["box_depth"] = (("particle",), z)
        ds.to_netcdf(p)
        b, a, zk = self.known[1]
        zk = zk.copy()
        zk[idx] = 0.0                                                                # expected: first bin
        self.known[1] = (b, a, zk)
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            res = compute([self.d], "box", average=True, plots=["time", "depth", "joint"], depth_step=10,
                          depth_max=100, delay_step=10)
        self.assertTrue(any("negative depth" in str(x.message) for x in wl))
        self.assertFalse(any("outside the depth bins" in str(x.message) for x in wl))
        w = res["windows"][0]
        rb = w["rbins"]
        cdf, pdf, joint = self.ref(1, rb, w["weights"], ND - 1, np.arange(0, 101, 10.0), k=2)
        np.testing.assert_allclose(w["depth"][0], pdf, rtol=1e-12)
        np.testing.assert_allclose(w["joint"][0], joint, rtol=1e-12, atol=1e-15)
        np.testing.assert_allclose((w["depth"][0] * 10).sum(), w["time"][0, -1], rtol=1e-12)

    def test_figure_and_cli(self):
        out = os.path.join(self.d, "f_{name}_{date}.png")
        main([self.d, "--destination", "box", "--release-time", "2000-01-13", "2000-01-23", "--window", "10",
              "--plots", "time", "depth", "joint", "--max-delay", "10", "--dpi", "90", "-o", out])
        for date in ("2000-01-13", "2000-01-23"):
            with Image.open(os.path.join(self.d, f"f_box_{date}.png")) as im:
                self.assertGreater(im.size[0], 300)

    def test_no_markers(self):
        orig = Axes.plot
        for extra, expect in (([], True), (["--no-markers"], False)):
            calls = []

            def spy(ax, *a, **k):
                calls.append("marker" in k)
                return orig(ax, *a, **k)

            with mock.patch.object(Axes, "plot", spy):
                main([self.d, "--destination", "box", "--average", "--plots", "time", "--dpi", "90",
                      "-o", os.path.join(self.d, "m.png")] + extra)
            self.assertEqual(len(calls), 4)                                          # 3 members + statistic
            self.assertTrue(all(c == expect for c in calls), extra)

    def test_vmin_vmax(self):
        from matplotlib.colorbar import Colorbar
        bars = []
        orig = Colorbar.__init__

        def spy(cb, *a, **k):
            orig(cb, *a, **k)
            bars.append(cb)

        w = compute([self.d], "box", average=True, plots=["joint"], depth_step=10, depth_max=100,
                    delay_step=10)["windows"][0]
        jmin, jmax = w["joint_stat"][w["joint_stat"] > 0].min(), w["joint_stat"].max()
        self.assertGreater(jmax / jmin, 1.5)
        g = np.sqrt(jmin * jmax)                                                     # limits inside the range
        cases = (([], (jmin, jmax), "neither"),
                 (["--vmin", repr(float(g / 1.1)), "--vmax", repr(float(g * 1.1))], (g / 1.1, g * 1.1), "both"),
                 (["--vmax", str(jmax * 2)], (jmin, jmax * 2), "neither"))
        for extra, lims, ext in cases:
            bars.clear()
            with mock.patch.object(Colorbar, "__init__", spy):
                main([self.d, "--destination", "box", "--average", "--plots", "joint", "--depth-step", "10",
                      "--depth-max", "100", "--delay-step", "10", "--dpi", "90",
                      "-o", os.path.join(self.d, "j.png")] + extra)
            self.assertEqual(len(bars), 1)
            np.testing.assert_allclose((bars[0].norm.vmin, bars[0].norm.vmax), lims, rtol=1e-6)
            self.assertEqual(bars[0].extend, ext, extra)
        for kw in (dict(vmin=0), dict(vmax=-1), dict(vmin=1e-3, vmax=1e-4)):
            with self.assertRaises(ValueError, msg=str(kw)):
                arrival_figure([self.d], destination="box", average=True, plots=["joint"],
                               output=os.path.join(self.d, "j.png"), **kw)


if __name__ == "__main__":
    unittest.main()
