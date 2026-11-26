# 0016 — Entropy diagnostics `enoch entropy` (ENTROPY1, ENTROPY1a)

Date: 2026-11-26.

| Decision | Rationale | Status |
|---|---|---|
| New command `enoch entropy` with its own schema: it reads the connectivity files of all members and writes one file per label | Diagnostics of the ensemble, after the counts; no change to `enoch connectivity` | approved (ENTROPY1a) |
| Distributions from `occupancy_b<n>` only | The occupancy is a probability distribution (one destination per particle at a given age); first-arrival maps are not (a particle reaches many destinations) | approved |
| Three distributions per age: member and release window; all members pooled (synoptic); all members and windows of a climatology period pooled | The pooled distributions are mixtures weighted by the particle numbers, so the decomposition is exact: I_forced = H(clim) − ⟨H(syn)⟩ = ⟨D(syn ‖ clim)⟩, I_chaotic = ⟨H(syn)⟩ − ⟨H(mem)⟩ = ⟨D(mem ‖ syn)⟩ | approved |
| Relative entropy D(narrow ‖ broad): D(mem ‖ syn), D(mem ‖ clim), D(syn ‖ clim) | Information gained; finite because the broad distribution contains the narrow one (inside the climatology) | approved (ENTROPY1a, 5) |
| Lost particles: one more state (default) or excluded (`lost`); lost state = released − particles in the map | The distribution then sums to the released particles; the files count a few particles both in the map and in `lost` at the last delay | approved (ENTROPY1a, 1) |
| Release windows (`window_s`, `window_step_s`), block size (`variable`), climatology period, units, estimator: parameters | The forced term depends on the window width, absolute entropies on the partition; the climatology should exclude the growth of the spread | approved (ENTROPY1a, 2, 3, 6, 7) |
| Plug-in estimator, optional Miller–Madow correction; null level of I_chaotic by multinomial samples of the members from the synoptic distribution (exact binomial sampler, no dependency), and a first-order value | The plug-in I_chaotic is biased high (members have M times fewer particles); the null level shows the sampling noise | approved (ENTROPY1a, 4) |
| Reading one delay at a time, all members in memory (`max_memory_gb`); windows on threads; random numbers seeded by (rng_seed, window, delay) | Memory independent of the number of delays; results independent of the threads | proposed |
| Python figures `enoch_viz.entropy`: entropies and information against age; relative entropies against release time | The comparison of the three curves and of the forced and chaotic parts | proposed |
| Horizontal distributions only; Po depth layers not now | The first target is the SWIO experiment | approved (ENTROPY1a, 8) |
