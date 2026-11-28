"""Tests of enoch_viz.entropy (standard library unittest).

Run from the visualization directory:  python -m unittest discover -s tests
"""
import os
import tempfile
import unittest

import numpy as np
import xarray as xr
from PIL import Image

from enoch_viz.entropy import age_curves, delay_index, entropy_figures, main, read_entropy

DAY = 86400.0


def write_entropy_file(path, nm=3, nw=4, nd=2):
    """Entropy file with the layout of `enoch entropy` and known values."""
    rng = np.random.default_rng(1)
    dims3, dims2 = ("delay", "window", "member"), ("delay", "window")
    h_mem = rng.uniform(1, 2, (nd, nw, nm))
    n_mem = np.full((nd, nw, nm), 100.0)
    n_mem[:, 0, 0] = 300.0
    h_syn = h_mem.mean(axis=2) + 0.5
    n_syn = n_mem.sum(axis=2)
    clim = np.array([0, 1, 1, 1], np.int8)[:nw]
    ds = xr.Dataset(
        {"H_mem": (dims3, h_mem), "N_mem": (dims3, n_mem), "D_mem_syn": (dims3, rng.uniform(0, 1, (nd, nw, nm))),
         "D_mem_clim": (dims3, rng.uniform(0, 1, (nd, nw, nm))),
         "H_syn": (dims2, h_syn), "N_syn": (dims2, n_syn), "D_syn_clim": (dims2, np.full((nd, nw), np.inf)),
         "I_chaotic_window": (dims2, rng.uniform(0, 1, (nd, nw))),
         "I_chaotic_null_window": (dims2, np.full((nd, nw), 1e-3)),
         "H_clim": (("delay",), np.array([3.0, 4.0])[:nd]),
         "I_forced": (("delay",), np.array([0.2, 0.3])[:nd]),
         "I_chaotic": (("delay",), np.array([0.5, 0.6])[:nd]),
         "I_chaotic_null": (("delay",), np.array([0.001, 0.002])[:nd]),
         "in_climatology": (("window",), clim),
         "window_start": (("window",), np.arange(nw) * 30 * DAY, {"units": "seconds since 2017-01-01 00:00:00"}),
         "window_end": (("window",), (np.arange(nw) + 1) * 30 * DAY, {"units": "seconds since 2017-01-01 00:00:00"}),
         "delay_end": (("delay",), (np.arange(nd) + 1) * 5 * DAY, {"units": "s"})},
        attrs={"entropy.units": "nat"})
    ds.to_netcdf(path)
    return h_mem, n_mem, h_syn, n_syn, clim


class TestEntropy(unittest.TestCase):
    def test_read_and_curves(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "e.nc")
            h_mem, n_mem, h_syn, n_syn, clim = write_entropy_file(path)
            e = read_entropy(path)
            self.assertEqual(e["H_mem"].shape, (3, 4, 2))                   # (member, window, delay)
            self.assertEqual(str(e["window_centre"][0]), "2017-01-16T00:00:00")
            c = age_curves(e)
            sel = clim.astype(bool)
            for d in range(2):
                self.assertAlmostEqual(c["H_syn"][d], np.average(h_syn[d, sel], weights=n_syn[d, sel]))
                self.assertAlmostEqual(c["H_mem"][d], np.average(h_mem[d, sel, :], weights=n_mem[d, sel, :]))
                self.assertLessEqual(c["H_mem_lo"][d], c["H_mem_hi"][d])
            np.testing.assert_allclose(c["I_total"], [0.7, 0.9])
            np.testing.assert_allclose(c["R_forced"], [100 * 0.2 / 3.0, 100 * 0.3 / 4.0])
            np.testing.assert_allclose(c["R_chaotic"], 100 * np.array([0.5, 0.6]) / c["H_syn"])
            o = age_curves(e, origin=True)
            np.testing.assert_allclose(o["x"], [0.0, 5.0, 10.0])
            for k in ("H_clim", "H_syn", "H_mem", "I_forced", "I_chaotic", "I_total"):
                self.assertEqual(o[k][0], 0.0)
                np.testing.assert_allclose(o[k][1:], c[k])
            self.assertTrue(np.isnan(o["R_forced"][0]) and np.isnan(o["R_chaotic"][0]))
            np.testing.assert_allclose(o["R_chaotic"][1:], c["R_chaotic"])
            self.assertEqual(delay_index(e, 10), 1)
            with self.assertRaises(ValueError):
                delay_index(e, 7)

    def test_figures(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "e.nc")
            write_entropy_file(path)
            out = os.path.join(tmp, "fig_{plot}.png")
            written = entropy_figures(path, delays=[5, 10], output=out, dpi=50)
            self.assertEqual([os.path.basename(f) for f in written],
                             ["fig_age.png", "fig_release_D5.png", "fig_release_D10.png"])
            for f in written:
                with Image.open(f) as im:
                    self.assertGreater(im.size[0], 100)
            main([path, "--plot", "age", "-o", os.path.join(tmp, "cli_{plot}.png")])
            self.assertTrue(os.path.isfile(os.path.join(tmp, "cli_age.png")))
            main([path, "--plot", "all", "--delay", "5", "10", "--origin", "--no-relative",
                  "-o", os.path.join(tmp, "cli_{plot}.png")])
            with Image.open(os.path.join(tmp, "cli_all.png")) as im, \
                    Image.open(os.path.join(tmp, "cli_age.png")) as age:
                self.assertGreater(im.size[1], 2 * age.size[1])          # three rows: age + two release panels

    def test_release_hides_forced_outside_climatology(self):
        import matplotlib.pyplot as plt
        from enoch_viz.entropy import draw_release
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "e.nc")
            write_entropy_file(path)
            e = read_entropy(path)
            e["D_syn_clim"][:, 0] = [5.0, 0.4, 0.3, 0.2]                  # window 0 is outside the climatology
            fig, ax = plt.subplots()
            draw_release(ax, e, 5)
            forced = [ln for ln in ax.get_lines() if "climatology" in ln.get_label()][0]
            y = np.asarray(forced.get_ydata(), float)
            self.assertTrue(np.isnan(y[0]))
            np.testing.assert_allclose(y[1:], [0.4, 0.3, 0.2])
            plt.close(fig)

    def test_all_figure_release_panels_share_time_span(self):
        import matplotlib.pyplot as plt
        from enoch_viz.entropy import all_figure
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "e.nc")
            write_entropy_file(path)
            e = read_entropy(path)
            e["D_mem_syn"][:, -1, 1] = np.nan                            # last window: no particle of the longer age
            e["I_chaotic_window"][-1, 1] = np.nan
            e["I_chaotic_null_window"][-1, 1] = np.nan
            e["in_climatology"][-1] = 0                                   # no shading that would extend the axis
            fig = all_figure(e, [5, 10])
            release = [ax for ax in fig.axes if "Relative entropies" in ax.get_title(loc="left")]
            self.assertEqual(len(release), 2)
            np.testing.assert_allclose(release[0].get_xlim(), release[1].get_xlim())
            plt.close(fig)


if __name__ == "__main__":
    unittest.main()
