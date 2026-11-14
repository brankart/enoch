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


def condition_counts(member, kind):
    """Known (delay, release) counts of the condition variables."""
    a, b = np.meshgrid(np.arange(ND), np.arange(NB), indexing="ij")
    return ((member + 2) * (a + 1) + 3 * b + (7 if kind == "holds" else 0)).astype(np.int32)


def write_condition_file(path, member, blocks=()):
    """Connectivity file with destinations defined by a condition (destination =
    "none" when blocks is empty): holds_deep, event_deep, event_cross (entries),
    event_winter (reset by year), lost."""
    import xarray as xr
    write_count_file(path, member, blocks=blocks, occupancy=bool(blocks))
    with xr.open_dataset(path, decode_times=False) as ds:
        ds = ds.load()
    dims = ("delay", "release")
    ds["holds_deep"] = (dims, condition_counts(member, "holds"), {"condition": "depth > 600", "count": "first",
                                                                  "reset": "none"})
    ds["event_deep"] = (dims, condition_counts(member, "event"), {"condition": "depth > 600", "count": "first",
                                                                  "reset": "none"})
    ds["event_cross"] = (dims, condition_counts(member, "event"), {"condition": "in a", "count": "entries",
                                                                   "reset": "none"})
    ds["event_winter"] = (dims, condition_counts(member, "event"), {"condition": "depth > 600", "count": "first",
                                                                    "reset": "year"})
    ds["lost"] = (dims, condition_counts(member, "lost").astype(np.int64))
    ds.to_netcdf(path)


class TestVariables(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.d = self.dir.name
        for m in (1, 2, 3):
            write_condition_file(os.path.join(self.d, f"conn_po_m{m}.nc"), m)

    def tearDown(self):
        self.dir.cleanup()

    def ref(self, name, kind, a, rbins, w, members=(1, 2, 3)):
        fr = []
        for m in members:
            c = condition_counts(m, kind).astype(float)
            n = c[a] if name.startswith("holds") else c[:a + 1].sum(axis=0)
            fr.append((w @ n[rbins]) / (w @ released(m)[rbins].astype(float)))
        return np.array(fr)

    def test_release_values(self):
        names = ["holds_deep", "event_deep", "lost"]
        kinds = ["holds", "event", "lost"]
        ss = compute_series([self.d], variables=names, delay=10, window=10)
        bins = read_bins(os.path.join(self.d, "conn_po_m1.nc"))
        self.assertIsNone(ss.block)
        self.assertEqual([s.name for s in ss.series], names)
        self.assertEqual([s.variable.cumulate for s in ss.series], [False, True, True])
        self.assertEqual(ss.series[0].variable.condition, "depth > 600")
        w = np.array([0.5, 1.0, 0.5])
        ok = usable(bins, 10 * DAY)
        frames = [b for b in range(1, NB - 1) if ok[b - 1:b + 2].all()]
        self.assertTrue(frames)
        for s, name, kind in zip(ss.series, names, kinds):
            np.testing.assert_allclose(s.release.x, 0.5 * (bins.release_start + bins.release_end)[frames])
            ref = np.stack([self.ref(name, kind, 1, np.arange(b - 1, b + 2), w) for b in frames], axis=1)
            np.testing.assert_allclose(s.release.members, ref, rtol=1e-12)
            np.testing.assert_allclose(s.release.stat, ref.mean(axis=0), rtol=1e-12)

    def test_delay_and_both(self):
        ss = compute_series([self.d], variables=["holds_deep"], mode="delay", release_times=["2000-01-13"])
        c = ss.series[0].delays[0]
        bins = read_bins(os.path.join(self.d, "conn_po_m1.nc"))
        b = int(np.argmin(np.abs(0.5 * (bins.release_start + bins.release_end) - 12 * DAY)))
        for n, d in enumerate(c.x):
            a = int(round(d / BIN)) - 1
            np.testing.assert_allclose(c.members[:, n], self.ref("holds_deep", "holds", a, np.array([b]), np.ones(1)))
        ss = compute_series([self.d], variables=["event_deep"], mode="both", delay=20, release_times=["2000-01-18"])
        c = ss.series[0].delays[0]
        np.testing.assert_allclose(c.members[:, -1], ss.series[0].release.members[
            :, np.flatnonzero(np.abs(ss.series[0].release.x - c.t_source) < 1)[0]])

    def test_errors(self):
        loc = os.path.join(self.d, "loc.txt")
        with open(loc, "w") as f:
            f.write("A 31 -19\n")
        for kw in (dict(variables=["event_cross"]),                 # entries: not a fraction
                   dict(variables=["event_winter"]),                # reset by year: not a fraction
                   dict(variables=["holds_none"]),                  # absent
                   dict(variables=["released"]),                    # not (delay, release)
                   dict(variables=["holds_deep", "holds_deep"]),
                   dict(variables=["holds_deep"], block=1),
                   dict(variables=["holds_deep"], max_distance=10.0),
                   dict(variables=["holds_deep"], locations=loc),
                   dict(),
                   dict(locations=loc)):                            # destination = "none": no cell blocks
            with self.assertRaises(ValueError, msg=str(kw)):
                compute_series([self.d], **kw)
        for kw in (dict(map=True), dict(quantity="occupancy")):
            with self.assertRaises(ValueError):
                series_figures([self.d], variables=["holds_deep"], output=os.path.join(self.d, "x.png"), **kw)

    def test_figures(self):
        ss, written = series_figures([self.d], variables=["holds_deep", "event_deep", "lost"], delay=10,
                                     output=os.path.join(self.d, "v_{name}.png"))
        self.assertEqual(written, [os.path.join(self.d, f"v_{n}.png") for n in ("holds_deep", "event_deep", "lost")])
        with self.assertRaises(ValueError):
            series_figures([self.d], variables=["holds_deep", "lost"], output=os.path.join(self.d, "one.png"))
        main([self.d, "--variable", "holds_deep", "--mode", "both", "--delay", "20", "--release-time", "2000-01-18",
              "-o", os.path.join(self.d, "cli_{name}.png")])
        self.assertTrue(os.path.exists(os.path.join(self.d, "cli_holds_deep.png")))
        with self.assertRaises(SystemExit):                                  # --locations and --variable
            main([self.d, "--variable", "holds_deep", "--locations", "x.txt"])
        # a file with cell destinations too: the variables are read the same way
        d2 = os.path.join(self.d, "with_cells")
        os.mkdir(d2)
        write_condition_file(os.path.join(d2, "conn_po_m1.nc"), 1, blocks=(1,))
        a = compute_series([d2], variables=["holds_deep"], delay=10).series[0].release
        b = compute_series([self.d], variables=["holds_deep"], delay=10, members=[1]).series[0].release
        np.testing.assert_array_equal(a.members, b.members)


if __name__ == "__main__":
    unittest.main()
