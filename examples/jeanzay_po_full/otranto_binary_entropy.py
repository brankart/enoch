"""Forced and chaotic information on the crossing of Otranto (binary state).

`enoch entropy` works on occupancy maps; it cannot yet use the counts of one
destination. This script applies the same diagnostics (docs/src/entropy.md)
to a binary state: a particle crossed the Otranto area within 2 years
(`event_otranto`: first entry at any depth; `event_otranto_deep`: first
entry below 400 m), or not.

- Input: the connectivity files of `connectivity_full.toml` (5-day release
  and delay bins), `conn_po_mNNN.nc`, members 1-30.
- Distributions: member p_{m,W}, synoptic p_W (members pooled for one release
  window W) and climatology (all windows of 35 years from 1980-06-28,
  i.e. from release bin start 11167.5 days since 1949-12-01).
- I_forced = H(clim) - <H(syn)>, I_chaotic = <H(syn)> - <H(mem)>, weighted
  means by the numbers of particles (plug-in estimates, in nats).
- Null level of I_chaotic: members drawn from the synoptic probability
  (binomial), mean of 20 draws.
- Windows of 1 year, 30 days and 5 days (73, 6 and 1 release bins).

Run (Python with numpy and xarray, e.g. the venv of visualization/):

    python otranto_binary_entropy.py /path/to/work/connectivity
"""
import sys

import numpy as np
import xarray as xr

MEMBERS = range(1, 31)
MAX_DELAY_DAYS = 730.0          # crossing within 2 years
CLIM_START_DAYS = 11167.5       # 1980-06-28 12:00, days since 1949-12-01 (start of a release bin)
CLIM_BINS = 35 * 73             # 35 years of 5-day release bins
NULL_DRAWS = 20


def read(root):
    E, Ed, N = [], [], []
    for m in MEMBERS:
        with xr.open_dataset(f"{root}/conn_po_m{m:03d}.nc", decode_times=False) as ds:
            k = ds.delay_end.values / 86400 <= MAX_DELAY_DAYS + 1e-6
            E.append(ds.event_otranto.values[k].sum(0))
            Ed.append(ds.event_otranto_deep.values[k].sum(0))
            N.append(ds.released.values)
            rs = ds.release_start.values / 86400
    i0 = int(np.argmin(abs(rs - CLIM_START_DAYS)))
    if abs(rs[i0] - CLIM_START_DAYS) > 1e-6 or i0 + CLIM_BINS > rs.size:
        raise ValueError("release bins do not cover the climatology period")
    return [np.array(a, float) for a in (E, Ed, N)], i0


def H(p):
    """Binary entropy [nat]."""
    p = np.asarray(p, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        a = np.where(p > 0, p * np.log(p), 0.0)
        b = np.where(p < 1, (1 - p) * np.log1p(-p), 0.0)
    return -(a + b)


def info(C, N, i0, wlen, rng):
    nwin = CLIM_BINS // wlen
    c = np.stack([C[:, i0 + w * wlen:i0 + (w + 1) * wlen].sum(1) for w in range(nwin)], 1)
    n = np.stack([N[:, i0 + w * wlen:i0 + (w + 1) * wlen].sum(1) for w in range(nwin)], 1)
    pm, pW, pc = c / n, c.sum(0) / n.sum(0), c.sum() / n.sum()
    wW, wm = n.sum(0) / n.sum(), n / n.sum()
    Hc, HW, Hm = H(pc), (wW * H(pW)).sum(), (wm * H(pm)).sum()
    nulls = []
    for _ in range(NULL_DRAWS):
        cs = rng.binomial(n.astype(int), np.broadcast_to(pW, n.shape))
        nulls.append((wW * H(cs.sum(0) / n.sum(0))).sum() - (wm * H(cs / n)).sum())
    return dict(nwin=nwin, p=pc, pW=pW, pm=pm, H=Hc, If=Hc - HW, Ic=HW - Hm, null=float(np.mean(nulls)))


def main(root):
    (E, Ed, N), i0 = read(root)
    rng = np.random.default_rng(0)
    for name, C in (("Otranto, any depth", E), ("Otranto below 400 m", Ed)):
        for lab, wl in (("1 year", 73), ("30 days", 6), ("5 days", 1)):
            r = info(C, N, i0, wl, rng)
            print(f"{name:20s} window {lab:7s} ({r['nwin']} windows): p_clim = {r['p']:.3f}, "
                  f"p_syn {r['pW'].min():.4f}-{r['pW'].max():.4f}, p_mem {r['pm'].min():.4f}-{r['pm'].max():.4f}; "
                  f"H_clim = {r['H']:.4f}, I_forced = {r['If']:.4f}, I_chaotic = {r['Ic']:.4f} "
                  f"(null {r['null']:.5f}) nat; I_forced/H_clim = {100 * r['If'] / r['H']:.1f} %, "
                  f"I_chaotic/<H_syn> = {100 * r['Ic'] / (r['H'] - r['If']):.1f} %")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "work/connectivity")
