"""Tests of enoch_viz.connectivity (standard library unittest).

Run from the visualization directory:  python -m unittest discover -s tests
"""
import os
import tempfile
import unittest
import warnings

import numpy as np
import xarray as xr
from PIL import Image

from enoch_viz.connectivity import (DEFAULTS, block_corners, compute_frames, connectivity_figure,
                                    find_count_files, main, mask_from_file, read_bins, usable,
                                    window_weights)

DAY = 86400.0
NB, ND, NY, NX = 12, 4, 6, 8          # release bins, delay bins (5 days), model cells
BIN = 5 * DAY                         # release and delay bin width
DT = 1800.0                           # advection time step
START = 1000.0                        # start of the run [s since 2000-01-01]


def counts(member, quantity, block):
    """Known counts: value(a, b, y, x) = (member + 1) * (a + 1) * (b + 1) + y + x on
    ocean destinations (0 on land), a delay bin, b release bin."""
    ny, nx = -(-NY // block), -(-NX // block)
    a, b, y, x = np.meshgrid(np.arange(ND), np.arange(NB), np.arange(ny), np.arange(nx), indexing="ij")
    v = (member + 1) * (a + 1) * (b + 1) + y + x + (0 if quantity == "first_arrival" else 1000)
    v[:, :, 0, 0] = 0                                     # land destination
    return v.astype(np.int32)


def released(member):
    return (1000 + 10 * member + np.arange(NB)).astype(np.int64)


def write_count_file(path, member, label="site", blocks=(1, 2), occupancy=True, duration_days=60.0,
                     tracking_days=20.0):
    """Connectivity file as written by `enoch connectivity` (bins of 5 days, run of
    `duration_days`, tracking duration `tracking_days`)."""
    lon, lat = np.meshgrid(30.0 + 0.5 * np.arange(NX), -20.0 + 0.5 * np.arange(NY))
    ocean = np.ones((NY, NX), np.int32)
    ocean[0, 0] = 0
    data = {
        "release_start": (("release",), START + BIN * np.arange(NB), {"units": "seconds since 2000-01-01 00:00:00"}),
        "release_end": (("release",), START + BIN * np.arange(1, NB + 1), {"units": "seconds since 2000-01-01 00:00:00"}),
        "delay_end": (("delay",), BIN * np.arange(1, ND + 1), {"units": "s"}),
        "released": (("release",), released(member)),
        "lost": (("delay", "release"), np.zeros((ND, NB), np.int64)),
        "incomplete": (("release",), np.zeros(NB, np.int64)),
    }
    coords = {}
    for n in blocks:
        ny, nx = -(-NY // n), -(-NX // n)
        oc = np.zeros((ny, nx), np.int32)
        for j in range(ny):
            for i in range(nx):
                oc[j, i] = ocean[j * n:(j + 1) * n, i * n:(i + 1) * n].sum()
        coords[f"lon_b{n}"] = ((f"y_b{n}", f"x_b{n}"), lon[::n, ::n][:ny, :nx])
        coords[f"lat_b{n}"] = ((f"y_b{n}", f"x_b{n}"), lat[::n, ::n][:ny, :nx])
        data[f"ocean_cells_b{n}"] = ((f"y_b{n}", f"x_b{n}"), oc)
        dims = ("delay", "release", f"y_b{n}", f"x_b{n}")
        data[f"first_arrival_b{n}"] = (dims, counts(member, "first_arrival", n))
        if occupancy:
            data[f"occupancy_b{n}"] = (dims, counts(member, "occupancy", n))
    attrs = {"title": "EnOCH connectivity counts", "member": member, "label": label,
             "connectivity.release_bin_s": BIN, "connectivity.delay_bin_s": BIN,
             "trajectories.advection.timestep_s": DT, "trajectories.advection.start_time_s": START,
             "trajectories.advection.duration_s": duration_days * DAY,
             "trajectories.advection.direction": "forward",
             "trajectories.advection.tracking_duration_s": tracking_days * DAY,
             "trajectories.obs_interval_s": DAY}
    xr.Dataset(data, coords=coords, attrs=attrs).to_netcdf(path)


def expected(members, quantity, block, a, bins, weights, stat="mean"):
    """Fraction from the known counts (cumulated over delays for first_arrival)."""
    fr, num, den = [], [], []
    for m in members:
        c = counts(m, quantity, block).astype(float)
        c = c[:a + 1].sum(axis=0) if quantity == "first_arrival" else c[a]
        n = np.tensordot(weights, c[bins], axes=1)
        r = weights @ released(m)[bins].astype(float)
        fr.append(n / r)
        num.append(n)
        den.append(r)
    if stat == "pooled":
        return sum(num) / sum(den)
    return {"mean": np.mean, "median": np.median, "std": np.std, "min": np.min}[stat](fr, axis=0)


class TestConnectivity(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.d = self.dir.name
        for m in (1, 2, 3):
            write_count_file(os.path.join(self.d, f"conn_site_m{m}.nc"), m)
        open(os.path.join(self.d, "notes.nc"), "w").close()       # not a NetCDF file: ignored

    def tearDown(self):
        self.dir.cleanup()

    def out(self, name):
        return os.path.join(self.d, name)

    def test_discovery(self):
        found = find_count_files([self.d])
        self.assertEqual(sorted(found), [(1, "site"), (2, "site"), (3, "site")])
        write_count_file(self.out("dup.nc"), 1)
        with self.assertRaises(ValueError):
            find_count_files([self.d])

    def test_window_weights(self):
        np.testing.assert_array_equal(window_weights(None, BIN), [1])
        np.testing.assert_array_equal(window_weights(15, BIN), [1, 1, 1])           # 3 bins
        np.testing.assert_array_equal(window_weights(10, BIN), [0.5, 1, 0.5])       # 2 bins, centred
        np.testing.assert_array_equal(window_weights(30, BIN), [0.5] + [1] * 5 + [0.5])
        self.assertEqual(window_weights(30, BIN).sum() * BIN, 30 * DAY)
        for bad in (7, 2):
            with self.assertRaises(ValueError):
                window_weights(bad, BIN)

    def test_usable_bins(self):
        # Run of 60 days from START: a bin is complete for delay D when its last
        # release (release_end - DT) + D <= run end.
        b = read_bins(self.out("conn_site_m1.nc"))
        run_end = START + 60 * DAY
        for d in (5, 20):
            ok = usable(b, d * DAY)
            self.assertTrue(np.array_equal(ok, b.release_end - DT + d * DAY <= run_end))
        self.assertEqual(usable(b, 20 * DAY).sum(), 8)        # bins ending at day 5..40

    def test_release_animation_values(self):
        fr = compute_frames([self.d], animate="release", delay=10, window=10, members=[1, 2, 3])
        w = np.array([0.5, 1, 0.5])
        ok = usable(read_bins(self.out("conn_site_m1.nc")), 10 * DAY)     # 10 bins
        frames = [b for b in range(1, NB - 1) if ok[b - 1:b + 2].all()]
        self.assertEqual(fr.values.shape[0], len(frames))
        for k, b in enumerate(frames):
            e = expected([1, 2, 3], "first_arrival", 1, 1, np.arange(b - 1, b + 2), w)
            e[0, 0] = np.nan
            np.testing.assert_allclose(fr.values[k], e, rtol=1e-6)
        self.assertIn("within 10 d", fr.labels[0])
        self.assertIn("± 5 d", fr.labels[0])
        self.assertTrue(np.isnan(fr.values[:, 0, 0]).all())                # land

    def test_default_delay_and_period(self):
        fr = compute_frames([self.d])                     # largest delay (20 d), one bin, mean of 3
        ok = usable(read_bins(self.out("conn_site_m1.nc")), 20 * DAY)
        self.assertEqual(fr.values.shape[0], ok.sum())
        e = expected([1, 2, 3], "first_arrival", 1, ND - 1, np.array([0]), np.ones(1))
        np.testing.assert_allclose(fr.values[0][1:], e[1:], rtol=1e-6)
        # Period: source times (bin centres) between day 10 and day 25 of 2000.
        fr = compute_frames([self.d], period=("2000-01-10", "2000-01-25"))
        self.assertEqual(fr.values.shape[0], 3)              # centres at days 12.5, 17.5, 22.5

    def test_ensemble_statistics(self):
        b = np.array([2])
        for stat in ("mean", "median", "std", "min", "pooled"):
            fr = compute_frames([self.d], delay=15, members=[1, 3], stat=stat)
            e = expected([1, 3], "first_arrival", 1, 2, b, np.ones(1), stat)
            np.testing.assert_allclose(fr.values[2][1:], e[1:], rtol=1e-6, err_msg=stat)
        fr = compute_frames([self.d], delay=15, members=[2])
        e = expected([2], "first_arrival", 1, 2, b, np.ones(1))
        np.testing.assert_allclose(fr.values[2][1:], e[1:], rtol=1e-6)
        self.assertIn("member 2", fr.title)

    def test_occupancy_not_cumulated(self):
        fr = compute_frames([self.d], delay=15, members=[1], quantity="occupancy")
        e = expected([1], "occupancy", 1, 2, np.array([0]), np.ones(1))
        np.testing.assert_allclose(fr.values[0][1:], e[1:], rtol=1e-6)
        self.assertIn("at age 15 d", fr.labels[0])

    def test_delay_animation(self):
        # Fixed source window centred on the bin of 2000-01-23 (bin 4: days 20-25), 15 days.
        fr = compute_frames([self.d], animate="delay", release_time="2000-01-23", window=15, members=[1])
        self.assertEqual(fr.values.shape[0], ND)
        for a in range(ND):
            e = expected([1], "first_arrival", 1, a, np.arange(3, 6), np.ones(3))
            np.testing.assert_allclose(fr.values[a][1:], e[1:], rtol=1e-6)
        self.assertIn("within 20 d", fr.labels[-1])
        # Default source: all bins complete for the largest delay drawn.
        fr = compute_frames([self.d], animate="delay", members=[1], delays=(5, 10))
        ok = usable(read_bins(self.out("conn_site_m1.nc")), 10 * DAY)
        e = expected([1], "first_arrival", 1, 1, np.flatnonzero(ok), np.ones(ok.sum()))
        self.assertEqual(fr.values.shape[0], 2)
        np.testing.assert_allclose(fr.values[1][1:], e[1:], rtol=1e-6)
        with self.assertRaises(ValueError):                 # window beyond the complete data
            compute_frames([self.d], animate="delay", release_time="2000-02-25", window=15)

    def test_snapshot(self):
        # --delay and --release-time: one map, = the frame of the delay animation
        # (and of the release animation) for that source and delay.
        fr = compute_frames([self.d], delay=10, release_time="2000-01-23", window=15, members=[1, 2])
        self.assertEqual(fr.values.shape[0], 1)
        e = expected([1, 2], "first_arrival", 1, 1, np.arange(3, 6), np.ones(3))
        np.testing.assert_allclose(fr.values[0][1:], e[1:], rtol=1e-6)
        self.assertIn("within 10 d", fr.labels[0])
        anim = compute_frames([self.d], delay=10, window=15, members=[1, 2])
        k = [i for i, l in enumerate(anim.labels) if l == fr.labels[0]]
        self.assertEqual(len(k), 1)
        np.testing.assert_array_equal(anim.values[k[0]], fr.values[0])
        fr = compute_frames([self.d], animate="release", delay=5, release_time="2000-01-23",
                            members=[1], quantity="occupancy")
        e = expected([1], "occupancy", 1, 0, np.array([4]), np.ones(1))
        np.testing.assert_allclose(fr.values[0][1:], e[1:], rtol=1e-6)
        png = self.out("s.png")
        connectivity_figure([self.d], delay=10, release_time="2000-01-23", output=png, dpi=90)
        self.assertTrue(os.path.getsize(png) > 0)
        with self.assertRaises(ValueError):
            connectivity_figure([self.d], delay=10, release_time="2000-01-23", output=self.out("s.gif"))
        with self.assertRaises(ValueError):                 # incomplete for 20 days
            compute_frames([self.d], delay=20, release_time="2000-02-20")

    def test_blocks(self):
        fr = compute_frames([self.d], delay=5, members=[1], block=2)
        self.assertEqual(fr.values.shape[1:], (3, 4))
        self.assertEqual(fr.lon_corner.shape, (4, 5))
        e = expected([1], "first_arrival", 2, 0, np.array([0]), np.ones(1))
        np.testing.assert_allclose(fr.values[0][1:], e[1:], rtol=1e-6)
        # Block corners: every second cell corner, the last block possibly smaller.
        c = np.arange(8 * 6).reshape(6, 8).astype(float)
        np.testing.assert_array_equal(block_corners(c, 2), c[np.ix_([0, 2, 4, 5], [0, 2, 4, 6, 7])])

    def test_land_mask_from_file(self):
        m = mask_from_file(self.out("conn_site_m1.nc"), 1)
        self.assertEqual(m.lon_corner.shape, (NY + 1, NX + 1))
        np.testing.assert_allclose(m.lon_corner[0], 29.75 + 0.5 * np.arange(NX + 1))      # midpoints, extrapolated
        np.testing.assert_allclose(m.lat_corner[:, 0], -20.25 + 0.5 * np.arange(NY + 1))
        self.assertTrue(m.land[0, 0] and m.land.sum() == 1)

    def test_errors(self):
        with self.assertRaises(ValueError):
            compute_frames([self.d], delay=7)                 # not the end of a delay bin
        with self.assertRaises(ValueError):
            compute_frames([self.d], label="other")
        with self.assertRaises(ValueError):
            compute_frames([self.d], members=[9])
        with self.assertRaises(ValueError):
            compute_frames([self.d], block=3)
        with self.assertRaises(ValueError):
            compute_frames([self.d], stat="mode")
        with self.assertRaises(ValueError):
            connectivity_figure([self.d], output=self.out("x.jpg"))
        write_count_file(self.out("noocc.nc"), 7, label="b", occupancy=False)
        with self.assertRaises(ValueError):
            compute_frames([self.out("noocc.nc")], quantity="occupancy")

    def test_several_labels_default(self):
        write_count_file(self.out("conn_a_m1.nc"), 1, label="a")
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            fr = compute_frames([self.d])
        self.assertTrue(fr.title.startswith("a ·"))
        self.assertTrue(any("choose with --label" in str(x.message) for x in w))

    def test_figures(self):
        gif = self.out("c.gif")
        fr = connectivity_figure([self.d], delay=10, window=10, output=gif, dpi=90)
        with Image.open(gif) as im:
            self.assertEqual(im.n_frames, fr.values.shape[0])
        png = self.out("c.png")
        fr = connectivity_figure([self.d], animate="delay", members=[1], frame=0, output=png, dpi=90,
                                 region=(30, 33, -20, -18))
        self.assertTrue(os.path.getsize(png) > 0 and fr.drawn == [0])
        with self.assertRaises(ValueError):
            connectivity_figure([self.d], frame=99, output=png)
        main([self.d, "--animate", "delay", "--delays", "5", "10", "--stat", "pooled", "--block", "2",
              "-o", self.out("m.png"), "--dpi", "90"])
        self.assertTrue(os.path.isfile(self.out("m.png")))

    def test_defaults_documented(self):
        for key in ("animate", "delay", "release_time", "window", "period", "delays", "block", "quantity",
                    "members", "stat", "label", "region", "output"):
            self.assertIn(key, DEFAULTS)


def map_counts(member, kind):
    """Known counts of the condition maps: map_first (release, y, x) and
    map_arrival (delay, release, y, x); 0 on the land cell (0, 0)."""
    if kind == "first":
        b, y, x = np.meshgrid(np.arange(NB), np.arange(NY), np.arange(NX), indexing="ij")
        v = (member + 3) * (b + 1) + 2 * y + x
        v[:, 0, 0] = 0
    else:
        v = counts(member, "first_arrival", 1) + 7
        v[:, :, 0, 0] = 0
    return v.astype(np.int32)


def write_condition_map_file(path, member):
    """Connectivity file written with destination = "none": cells of block 1
    (lon_b1, lat_b1, ocean_cells_b1) but no first_arrival; map_first_deep_b1
    and map_arrival_deep_b1."""
    write_count_file(path, member, blocks=(1,), occupancy=False)
    with xr.open_dataset(path, decode_times=False) as ds:
        ds = ds.load()
    ds = ds.drop_vars("first_arrival_b1")
    ds.attrs["connectivity.max_delay_s"] = ND * BIN
    ds["map_first_deep_b1"] = (("release", "y_b1", "x_b1"), map_counts(member, "first"), {"condition": "depth > 600"})
    ds["map_arrival_deep_b1"] = (("delay", "release", "y_b1", "x_b1"), map_counts(member, "arrival"),
                                 {"condition": "depth > 600"})
    ds.to_netcdf(path)


class TestConditionMaps(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.d = self.dir.name
        for m in (1, 2, 3):
            write_condition_map_file(os.path.join(self.d, f"conn_po_m{m}.nc"), m)
        self.bins = read_bins(os.path.join(self.d, "conn_po_m1.nc"))

    def tearDown(self):
        self.dir.cleanup()

    def ref(self, kind, rbins, weights, a=ND - 1, members=(1, 2, 3)):
        fr = []
        for m in members:
            c = map_counts(m, kind).astype(float)
            c = c[rbins] if kind == "first" else c[:a + 1].sum(axis=0)[rbins]
            fr.append(np.tensordot(weights, c, axes=1) / (weights @ released(m)[rbins].astype(float)))
        fr = np.mean(fr, axis=0)
        fr[0, 0] = np.nan                                                   # land
        return fr

    def test_average(self):
        self.assertEqual(self.bins.blocks, [])                              # no cell destination
        ok = usable(self.bins, ND * BIN)
        fr = compute_frames([self.d], variable="map_first_deep_b1", average=True)
        rb = np.flatnonzero(ok)
        np.testing.assert_allclose(fr.values[0], self.ref("first", rb, np.ones(rb.size)), rtol=1e-12)
        self.assertIn("depth > 600", fr.title)
        self.assertIn(f"{rb.size} bins", fr.labels[0])
        # within a period (source times = bin centres)
        fr = compute_frames([self.d], variable="map_first_deep_b1", average=True, period=("2000-01-08", "2000-01-25"))
        centre = 0.5 * (self.bins.release_start + self.bins.release_end)
        rb = np.flatnonzero(ok & (centre >= 7 * DAY) & (centre <= 24 * DAY))
        self.assertEqual(rb.size, 4)                                   # centres 7.5 … 22.5 d
        np.testing.assert_allclose(fr.values[0], self.ref("first", rb, np.ones(rb.size)), rtol=1e-12)
        # map_arrival: cumulated over the delays, at D = 10 days
        fr = compute_frames([self.d], variable="map_arrival_deep_b1", average=True, delay=10)
        rb = np.flatnonzero(usable(self.bins, 10 * DAY))
        np.testing.assert_allclose(fr.values[0], self.ref("arrival", rb, np.ones(rb.size), a=1), rtol=1e-12)

    def test_release_animation_and_snapshot(self):
        fr = compute_frames([self.d], variable="map_first_deep_b1", window=10)
        ok = usable(self.bins, ND * BIN)
        frames = [b for b in range(1, NB - 1) if ok[b - 1:b + 2].all()]
        self.assertEqual(fr.values.shape[0], len(frames))
        w = np.array([0.5, 1.0, 0.5])
        for n, b in enumerate(frames):
            np.testing.assert_allclose(fr.values[n], self.ref("first", np.arange(b - 1, b + 2), w), rtol=1e-12)
        snap = compute_frames([self.d], variable="map_first_deep_b1", delay=20, release_time="2000-01-13", window=10)
        b = int(np.argmin(np.abs(0.5 * (self.bins.release_start + self.bins.release_end) - 12 * DAY)))
        np.testing.assert_allclose(snap.values[0], self.ref("first", np.arange(b - 1, b + 2), w), rtol=1e-12)

    def test_errors(self):
        for kw in (dict(variable="map_first_none_b1"),
                   dict(variable="released"),
                   dict(variable="map_first_deep_b1", delay=10),            # not the largest delay
                   dict(variable="map_first_deep_b1", animate="delay"),     # no delay dimension
                   dict(variable="map_first_deep_b1", block=3),
                   dict(variable="map_first_deep_b1", average=True, release_time="2000-01-13"),
                   dict(variable="map_first_deep_b1", average=True, period=("2001-01-01", "2001-02-01")),
                   dict()):                                                 # no first_arrival in the file
            with self.assertRaises(ValueError, msg=str(kw)):
                compute_frames([self.d], **kw)
        with self.assertRaises(ValueError):
            connectivity_figure([self.d], variable="map_first_deep_b1", average=True,
                                output=os.path.join(self.d, "x.gif"))
        with self.assertRaises(ValueError):
            connectivity_figure([self.d], variable="map_first_deep_b1", quantity="occupancy",
                                output=os.path.join(self.d, "x.png"))

    def test_figure_and_cli(self):
        png = os.path.join(self.d, "avg.png")
        main([self.d, "--variable", "map_first_deep_b1", "--average", "-o", png])
        with Image.open(png) as im:
            self.assertGreater(im.size[0], 100)
        gif = os.path.join(self.d, "anim.gif")
        fr = connectivity_figure([self.d], variable="map_arrival_deep_b1", delay=10, output=gif, dpi=90)
        self.assertTrue(os.path.exists(gif) and len(fr.drawn) > 1)
        self.assertFalse(DEFAULTS["average"])
        self.assertIsNone(DEFAULTS["variable"])


if __name__ == "__main__":
    unittest.main()
