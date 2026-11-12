"""Tests of enoch_viz.connectivity_series (standard library unittest).

Run from the visualization directory:  python -m unittest discover -s tests
"""
import os
import tempfile
import unittest

import numpy as np
from PIL import Image

from enoch_viz.connectivity import compute_frames, read_bins, usable
from enoch_viz.connectivity_series import (DEFAULTS, ZERO_FLOOR, Location, compute_series, default_ylim,
                                           distance_km, file_name, floor_zeros, main, read_locations,
                                           series_figures)
from test_connectivity import BIN, DAY, NB, ND, START, counts, released, write_count_file

LOCATIONS = """# name lon lat
Site A   31.0 -19.0
Land spot, 30.0, -20.0     # the land cell (0, 0): nearest ocean cell (0, 1)
"""


def expected(members, quantity, block, a, bins, weights, j, i, stat="mean"):
    """Fraction at destination (j, i) from the known counts."""
    num, den = [], []
    for m in members:
        c = counts(m, quantity, block).astype(float)[..., j, i]
        c = c[:a + 1].sum(axis=0) if quantity == "first_arrival" else c[a]
        num.append(weights @ c[bins])
        den.append(weights @ released(m)[bins].astype(float))
    num, den = np.array(num), np.array(den)
    return num / den, (num.sum() / den.sum() if stat == "pooled" else np.mean(num / den))


class TestConnectivitySeries(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.d = self.dir.name
        for m in (1, 2, 3):
            write_count_file(os.path.join(self.d, f"conn_site_m{m}.nc"), m)
        self.loc = os.path.join(self.d, "locations.txt")
        with open(self.loc, "w") as f:
            f.write(LOCATIONS)

    def tearDown(self):
        self.dir.cleanup()

    def out(self, name):
        return os.path.join(self.d, name)

    def test_read_locations(self):
        locs = read_locations(self.loc)
        self.assertEqual([(l.name, l.lon, l.lat) for l in locs], [("Site A", 31.0, -19.0), ("Land spot", 30.0, -20.0)])
        for bad in ("A 1\n", "A x y\n", "A 1 2\nA 3 4\n", "# nothing\n"):
            with open(self.out("bad.txt"), "w") as f:
                f.write(bad)
            with self.assertRaises(ValueError):
                read_locations(self.out("bad.txt"))

    def test_destination(self):
        self.assertAlmostEqual(distance_km(0, 0, 1, 0), 6371.0 * np.pi / 180, places=6)
        ss = compute_series([self.d], self.loc, members=[1])
        a, land = ss.series[0].destination, ss.series[1].destination
        self.assertEqual((a.j, a.i, a.distance_km), (2, 2, 0.0))
        self.assertEqual((land.j, land.i), (0, 1))                           # (0, 0) is land
        self.assertAlmostEqual(land.distance_km, distance_km(30.0, -20.0, 30.5, -20.0))
        ss = compute_series([self.d], self.loc, block=2, members=[1])
        self.assertEqual((ss.series[0].destination.j, ss.series[0].destination.i), (1, 1))
        self.assertEqual(len(ss.series[0].destination.lon_corner), 4)
        far = [Location("far", 40.0, -20.0)]
        with self.assertRaises(ValueError):
            compute_series([self.d], far)
        compute_series([self.d], far, max_distance=1000.0)
        with self.assertRaises(ValueError):
            compute_series([self.d], [Location("A", 30.0, -20.0)], max_distance=10.0)

    def test_release_values(self):
        # Against the known counts and against the maps of enoch_viz.connectivity.
        ss = compute_series([self.d], self.loc, mode="release", delay=10, window=10)
        b = read_bins(self.out("conn_site_m1.nc"))
        ok = usable(b, 10 * DAY)
        frames = [c for c in range(1, NB - 1) if ok[c - 1:c + 2].all()]
        w = np.array([0.5, 1, 0.5])
        fr = compute_frames([self.d], animate="release", delay=10, window=10)
        for s in ss.series:
            j, i = s.destination.j, s.destination.i
            np.testing.assert_allclose(s.release.x, START + BIN * (np.array(frames) + 0.5))
            for n, c in enumerate(frames):
                mem, mean = expected([1, 2, 3], "first_arrival", 1, 1, np.arange(c - 1, c + 2), w, j, i)
                np.testing.assert_allclose(s.release.members[:, n], mem, rtol=1e-12)
                self.assertAlmostEqual(s.release.stat[n], mean, places=12)
            np.testing.assert_allclose(s.release.stat, fr.values[:, j, i], rtol=1e-6)    # maps are float32
        pooled = compute_series([self.d], self.loc, delay=10, window=10, stat="pooled")
        c = frames[0]
        _, p = expected([1, 2, 3], "first_arrival", 1, 1, np.arange(c - 1, c + 2), w, 2, 2, "pooled")
        self.assertAlmostEqual(pooled.series[0].release.stat[0], p, places=12)
        # default delay: the largest; period
        ss = compute_series([self.d], self.loc, period=("2000-01-10", "2000-01-25"))
        self.assertEqual(ss.delay_s, ND * BIN)
        self.assertTrue(all(START + 9 * DAY <= x <= START + 25 * DAY for x in ss.series[0].release.x))
        none = compute_series([self.d], self.loc, stat="none")
        self.assertIsNone(none.series[0].release.stat)

    def test_occupancy(self):
        ss = compute_series([self.d], self.loc, delay=10, members=[2], quantity="occupancy")
        s = ss.series[0]
        c = int(round((s.release.x[0] - START) / BIN - 0.5))
        mem, _ = expected([2], "occupancy", 1, 1, np.array([c]), np.ones(1), 2, 2)
        self.assertAlmostEqual(s.release.members[0, 0], mem[0], places=12)
        self.assertEqual(ss.stat, "none")                                    # one member

    def test_delay_values(self):
        # Source window complete for every delay: equal to the maps of the delay animation.
        ss = compute_series([self.d], self.loc, mode="delay", release_times=["2000-01-13"], window=10)
        fr = compute_frames([self.d], animate="delay", release_time="2000-01-13", window=10)
        w = np.array([0.5, 1, 0.5])
        for s in ss.series:
            c = s.delays[0]
            j, i = s.destination.j, s.destination.i
            np.testing.assert_allclose(c.x, BIN * np.arange(1, ND + 1))
            np.testing.assert_allclose(c.stat, fr.values[:, j, i], rtol=1e-6)
            for a in range(ND):
                mem, _ = expected([1, 2, 3], "first_arrival", 1, a, np.arange(1, 4), w, j, i)
                np.testing.assert_allclose(c.members[:, a], mem, rtol=1e-12)
            self.assertAlmostEqual(c.t_source, START + 2.5 * BIN)
        # Default source: all release bins complete for the largest delay, equal weights.
        ss = compute_series([self.d], self.loc, mode="delay")
        fr = compute_frames([self.d], animate="delay")
        np.testing.assert_allclose(ss.series[0].delays[0].stat, fr.values[:, 2, 2], rtol=1e-6)
        # Late source window: only the delays its particles all reached are drawn.
        ss = compute_series([self.d], self.loc, mode="delay", release_times=["2000-02-11"], window=10)
        b = read_bins(self.out("conn_site_m1.nc"))
        rb = np.arange(7, 10)
        keep = [a for a in range(ND) if usable(b, b.delay_end[a])[rb].all()]
        self.assertTrue(0 < len(keep) < ND)
        np.testing.assert_allclose(ss.series[0].delays[0].x, b.delay_end[keep])
        with self.assertRaises(ValueError):
            compute_series([self.d], self.loc, mode="delay", release_times=["2000-02-26"], window=10)

    def test_both(self):
        # Dashed curve towards T: source window centred on T − dt at delay D − dt, drawn at T − dt.
        # D = 20 days (delay index 3); T = 2000-01-18 is release bin 3, 2000-01-08 is bin 1.
        w = np.array([0.5, 1, 0.5])
        ss = compute_series([self.d], self.loc, mode="both", delay=20, release_times=["2000-01-08", "2000-01-18"],
                            window=10)
        s = ss.series[0]
        self.assertEqual(len(s.delays), 2)
        c1, c3 = s.delays
        # bin 3: dt = 0, 5, 10 days (dt = 15 needs bin −1 in the window)
        np.testing.assert_allclose(c3.x, START + BIN * (np.array([1, 2, 3]) + 0.5))
        np.testing.assert_allclose(c3.delay, BIN * np.array([2, 3, 4]))
        for n, (b, a) in enumerate([(1, 1), (2, 2), (3, 3)]):
            mem, mean = expected([1, 2, 3], "first_arrival", 1, a, np.arange(b - 1, b + 2), w, 2, 2)
            np.testing.assert_allclose(c3.members[:, n], mem, rtol=1e-12)
            self.assertAlmostEqual(c3.stat[n], mean, places=12)
        self.assertEqual(c1.x.size, 1)                                       # bin 1: dt = 0 only
        for c in (c1, c3):
            # it joins the release curve at T (dt = 0)
            k = np.flatnonzero(np.abs(s.release.x - c.t_source) < 1)[0]
            np.testing.assert_allclose(c.members[:, -1], s.release.members[:, k], rtol=1e-12)
            self.assertAlmostEqual(c.x[-1], c.t_source)
        # one-bin window: down to delay 5 days (dt = 15 days, bin 0)
        ss = compute_series([self.d], self.loc, mode="both", delay=20, release_times=["2000-01-18"], members=[2])
        c = ss.series[0].delays[0]
        np.testing.assert_allclose(c.delay, BIN * np.arange(1, 5))
        for n in range(4):
            mem, _ = expected([2], "first_arrival", 1, n, np.array([n]), np.ones(1), 2, 2)
            self.assertAlmostEqual(c.members[0, n], mem[0], places=12)
        for bad in (dict(mode="both"), dict(mode="both", release_times=["2000-01-08"] * 7),
                    dict(mode="both", release_times=["2000-02-20"], delay=20),       # not on the release curve
                    dict(mode="both", release_times=["2000-01-18"], delays=(5, 10)),
                    dict(mode="delay", release_times=["2000-01-08", "2000-01-18"]),
                    dict(mode="release", release_times=["2000-01-08"]), dict(mode="x"), dict(stat="std")):
            with self.assertRaises(ValueError):
                compute_series([self.d], self.loc, **bad)

    def test_zero_floor(self):
        y = np.array([0.0, 1e-3, np.nan, 0.5, 0.0])
        np.testing.assert_array_equal(floor_zeros(y), [ZERO_FLOOR, 1e-3, np.nan, 0.5, ZERO_FLOOR])
        lo, hi = default_ylim([y, np.array([2e-4, 0.0])])                   # zeros not used
        self.assertAlmostEqual(lo, 2e-4 / 1.5)
        self.assertAlmostEqual(hi, 0.75)
        self.assertIsNone(default_ylim([np.zeros(3)]))

    def test_figures(self):
        self.assertEqual(file_name("c_{name}.png", "Île de la Réunion (FR)"), "c_le_de_la_Runion_FR.png")
        for mode, extra in (("release", {}), ("delay", {"release_times": ["2000-01-13"]}),
                            ("both", {"release_times": ["2000-01-08", "2000-01-18"], "delay": 20})):
            sizes = []
            for show in (False, True):
                ss, written = series_figures([self.d], self.loc, mode=mode, window=10, map=show,
                                             output=self.out(mode + "_{name}.png"), **extra)
                self.assertEqual(written, [self.out(mode + "_Site_A.png"), self.out(mode + "_Land_spot.png")])
                with Image.open(written[0]) as im:
                    sizes.append(im.size[0])
            self.assertGreater(sizes[1], sizes[0])                           # the map widens the figure
        with self.assertRaises(ValueError):
            series_figures([self.d], self.loc, output=self.out("one.png"))      # several locations, no {name}
        with self.assertRaises(ValueError):
            series_figures([self.d], self.loc, output=self.out("x_{name}.gif"))
        with self.assertRaises(ValueError):
            series_figures([self.d], self.loc, ylim=(0, 1), output=self.out("x_{name}.png"))
        main([self.d, "--locations", self.loc, "--members", "1", "2", "--ylim", "1e-4", "1", "--map",
              "-o", self.out("cli_{name}.png")])
        self.assertTrue(os.path.exists(self.out("cli_Site_A.png")))
        self.assertIsNone(DEFAULTS["locations"])
        self.assertFalse(DEFAULTS["map"])


if __name__ == "__main__":
    unittest.main()
