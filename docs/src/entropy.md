# Entropy diagnostics (`enoch entropy`)

`enoch entropy` measures, with information theory, how much of the spread
of the particles is explained by the forcing and how much by the chaotic
variability of the ensemble. It reads the connectivity files of all members
(`enoch connectivity` with `occupancy = true`) and writes one small file
per label. Code: `src/Diagnostics/entropy.jl` (formulas, samplers) and
`src/Run/entropy_run.jl` (reading, windows, output). Parameters:
[parameter_files.md](parameter_files.md#entropy-file-enoch-entropy).

## Distributions

At each age τ of the particles (end of a delay bin of the files), the
state X of a particle is the ocean destination (block of n × n cells,
`occupancy_b<n>`) where it is at age τ, or "lost" if it left the domain
before τ. Its distribution is given by the occupancy counts.

- **Release windows:**
  - W is a set of consecutive release bins, of width `window_s`, starting every `window_step_s`.
  - The windows must lie inside the release bins of the files.
- **Three distributions, for one window W:**

  | Name | Distribution | Particles |
  |---|---|---|
  | member | p_{m,W} | member m, released in W |
  | synoptic | p_W | all members pooled, released in W |
  | climatology | p̄ | all members and all windows of the climatology period pooled |

  The climatology is defined with multiplicity: a release bin in several windows (when `window_step_s < window_s`) counts once per window.
- **Lost particles** (`lost`):
  - `"state"` (default): the lost particles form one more state. The distribution then covers all the released particles.
  - `"exclude"`: the distribution covers only the particles still in the domain at age τ.
- **Complete data only:** a window is used at age τ only if all its particles were followed for τ before the end of the run. This is the rule of the figures (`enoch_viz`).

## Quantities

All quantities are in nats (natural logarithm), or in bits with `units = "bit"`.

- **Entropy:** H(p) = −Σ p log p.
- **Relative entropy** (Kullback–Leibler divergence) of q from p: D(q ‖ p) = Σ q log(q/p).
  - It is the information gained when the distribution p is replaced by the narrower q.
  - It is infinite if q > 0 where p = 0. This cannot happen for a member and its synoptic or climatological distribution, which contain it, except for a window outside the climatology period.
- **Weighted means:** ⟨·⟩ is the mean over the windows of the climatology (and over the members), weighted by the numbers of particles.

The pooled distributions are mixtures of the member distributions, with these weights. So, exactly (plug-in estimates):

    I_forced  = H(p̄) − ⟨H(p_W)⟩       = ⟨D(p_W ‖ p̄)⟩      = I(X; W)
    I_chaotic = ⟨H(p_W)⟩ − ⟨H(p_{m,W})⟩ = ⟨D(p_{m,W} ‖ p_W)⟩ = I(X; M | W)
    I_forced + I_chaotic               = ⟨D(p_{m,W} ‖ p̄)⟩

- **I_forced:** the information on the position given by knowing the release window, i.e. the forcing history (all members share the forcing).
- **I_chaotic:** the information added by knowing the velocity field of the member, i.e. the chaotic part.
- **Order of the curves:** H(p̄) ≥ ⟨H(p_W)⟩ ≥ ⟨H(p_{m,W})⟩.
- **Residual:** the member entropy is the uncertainty that remains with a known velocity field: the size of the source, the spread of the release times within W, and the diffusion.

The output keeps these quantities per window and per member. For example, `D_mem_syn` against the release time shows **when** the chaotic part is large, and `D_syn_clim` shows when the forcing is informative.

## What the numbers depend on

- **Partition** (block size n):
  - Absolute entropies depend on it, so compare curves only on the same partition.
  - The information terms are less sensitive. They increase towards their continuous values as the partition is refined, as long as there are enough particles.
- **Window width:**
  - It sets what "known forcing" means.
  - A wider window mixes forcing situations, so part of the forced information moves into the synoptic entropy.
  - With one release bin per window, the forced term is largest.
- **Climatology period:** exclude the period before the ensemble spread is developed (e.g. SWIO, releases before July 2017). Otherwise the chaotic term is underestimated.

## Sampling bias and null level

- **The bias:** with N particles over K₊ occupied states, the plug-in entropy is biased low, by about (K₊ − 1)/(2N). The plug-in I_chaotic is therefore biased high, because each member has M times fewer particles than the pooled distribution.
- **`bias_correction = "miller_madow"`:** adds (K₊ − 1)/(2N) to every entropy. The information terms are then differences of corrected entropies. The relative entropies are always plug-in.
- **Null level** (`null_draws > 0`): the value of I_chaotic expected if all members had the same distribution.
  - In each window, every member is replaced by a multinomial sample of its own size from the synoptic distribution, and I_chaotic is recomputed with the same estimator.
  - The output gives the mean over the samples, and their standard deviation per window.
  - The samples use an exact binomial sampler, seeded from `rng_seed`, the window and the delay, so the results do not depend on the threads.
  - A first-order value, (K₊ − 1)(M − 1)/(2N) (plus the correction terms with Miller–Madow), is also written. It is valid only when the counts are not sparse.
- **When the result is significant:** an I_chaotic well above its null level is not sampling noise.

## Output file

Dimensions are `member`, `window` and `delay`, in Julia order. The parameters and the input files are stored as global attributes. `max_lost_mismatch` is the largest difference between the lost state (released − in the map) and the cumulated `lost` counts of the files (see "Limits").

| Variable | Dimensions | Meaning |
|---|---|---|
| `H_mem`, `D_mem_syn`, `D_mem_clim` | (member, window, delay) | member entropy; D(member ‖ synoptic); D(member ‖ climatology) |
| `N_mem`, `K_mem`, `lost_fraction_mem` | (member, window, delay) | particles, occupied states, lost fraction |
| `H_syn`, `D_syn_clim`, `N_syn`, `K_syn`, `lost_fraction_syn` | (window, delay) | the same for the synoptic distribution |
| `I_chaotic_window`, `I_chaotic_null_window`, `I_chaotic_null_sd_window`, `I_chaotic_null_analytic_window` | (window, delay) | chaotic information of the window, its null level (mean and standard deviation over the samples) and the first-order null |
| `H_clim`, `N_clim`, `K_clim`, `lost_fraction_clim`, `n_windows_clim` | (delay) | climatology |
| `I_forced`, `I_chaotic`, `I_chaotic_null`, `I_chaotic_null_analytic` | (delay) | the decomposition, averaged over the climatology |
| `window_start`, `window_end`, `in_climatology`, `delay_end`, `member` | | coordinates (times in the units of the connectivity files) |

**Values:**
- NaN: the window is not complete at that age, or the distribution is empty.
- Inf: a relative entropy to the climatology for a window outside the period, with particles where the climatology has none.

## Figures

`python -m enoch_viz.entropy <file>` (in `visualization/`) draws two figures:
- **Against the age:** the three entropy curves, with their spread, and the two information terms with the null level.
- **Against the age:** also, on a right axis, the relative information gains I_forced / H(p̄) and I_chaotic / ⟨H(p_W)⟩ in %; `--origin` starts the curves at 0 at age 0 (seeding distribution taken as a Dirac).
- **Against the release time, at a chosen age:** the relative entropies D(member ‖ synoptic) (members as thin lines) and D(synoptic ‖ climatology), the latter only within the climatology period.
- **`--plot all`:** both in one file (age on top, one release panel per age), rows of equal height; the release panels share the time span of all the windows of the file, so that they align.

## Cost

- **Reading:** one delay at a time, all members, all release bins of the variable.
- **Computation:** the windows run on threads.
- **Measured (Mac, 8 threads):** SWIO, 30 members, 5 × 5 blocks, 36 delays, 30-day windows, 20 null samples: 85 s.

## Limits

- **Only occupancy maps.** First-arrival maps are not probability distributions: a particle reaches many destinations.
- **Horizontal distributions only:** the occupancy is by water column (all depths).
- **One "lost" state,** without the type of loss.
- **Lost state and the `lost` counts:** at the last delay bin, the connectivity files of the SWIO experiment count a few particles both in the map and in `lost`. That is at most 46 per release bin and member, for about 166 000 particles. The lost state is defined as released − in the map, so the distribution always sums to the released particles.
