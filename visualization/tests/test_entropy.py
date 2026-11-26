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


if __name__ == "__main__":
    unittest.main()
