# 0008 — Progressive release and per-particle observations (INSTRUCT9b/9c)

Date: 2026-11-09.

| Decision | Rationale | Status |
|---|---|---|
| Gaussian seeding `release = "uniform"`: `release_times_s` are boundaries of consecutive windows; `particles_per_center` per centre and window; release times drawn from the discrete uniform law on the `release_step_s` clock | Generalises the instant release with one parameter; exact count per window (e.g. per month); advection releases only on its time-step clock | approved (INSTRUCT9c) |
| Release resolution = the time step (uniform discrete distribution) | Closest to a uniform distribution without a partial first step (which would change the numerical scheme) | approved (INSTRUCT9c) |
| `release = "instant"` stays the default and draws the same particles as before | No change for existing configurations | proposed |
| Uniform seeding writes particles sorted by release time | Particles in flight form a contiguous index range: loops, device copies and output buffers cover that range only | proposed |
| Trajectory files: `time(trajectory, obs)` Float64 (CF multidimensional array representation); `obs` = output intervals since the release, the same number for all particles | CF compliant; the position at a given age (connectivity) is one column; files sized by the tracking duration, not the run. Replaces `time(obs)` of decision 0004 | approved (INSTRUCT9c) |
| `[advection] tracking_duration_s` D: a particle is advected for D after its release, then gets the status `completed` (5); D = 0: until the end of the run; truncated by the end of the run | Same tracking for all particles (INSTRUCT9c); a parameter of the advection, not of the seeding | approved (INSTRUCT9c) |
| Each (label, member, part) runs from the first release of its particles to the end of their tracking, on the clock of `start_time_s`; the diffusion counter is the step index of that clock | Parts of a progressive release read only their period; results identical to the full run (tested) | approved (INSTRUCT9c) |
| Output buffering: blocks of observations when all particles share one release time (as before); otherwise whole trajectories of a window of consecutive particles, written when complete | Bounded memory in both cases; warning above 4 GiB (unordered files without tracking duration) | proposed |
| (2026-11-11, replaces whole trajectories) Several release times: blocks of 8 observations per particle, 2 blocks in memory, completed blocks written as hyperslabs of consecutive particles | The whole-trajectory buffer grew with the tracking duration (≈ 2.5 GB per part of 570 000 particles for 180 days) and caused an out-of-memory failure with 192 tasks per Adastra node; same file contents, chunks (8 obs × 8192 trajectories) | proposed |
| Python animations: positions at the dates of a regular clock, linearly interpolated in time between two observations of a particle when its release is off the clock | Display only; observations stay exact in the files | proposed |
| Online seeding and online connectivity | File size acceptable for now (INSTRUCT9c) | postponed |
