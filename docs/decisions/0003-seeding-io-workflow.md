# 0003 — Seeding, file I/O and advection workflow (steps 6–8)

Date: 2026-11-06.

| Decision | Rationale | Status |
|---|---|---|
| Trajectory output: CF trajectory, multidimensional array (trajectory, obs); one file per label and member; one file per part with `--part K/N` | INSTRUCT4 | approved |
| Gaussian seeding: N(0, σ²) per tangent-plane component, mapped by the exponential map; σ in degrees of arc; new sample per release time | PROJECT.md (degrees on the sphere); exact isotropy on the sphere | proposed |
| Same particle file for all members | Differences between members come from the flow only | proposed |
| One label per `enoch seed` run; labels listed in the advect config | Simple, fits the parameter schemas | proposed |
| Particles seeded on land/outside are not resampled: lost at release | No silent change of the seeding distribution | proposed |
| Time origin of particle files must equal (string) that of the velocity files | No silent time shift | proposed |
| Particles released at t_n appear in the output at t_n at their initial position | Complete trajectories | proposed |
| `time(trajectory, obs)` filled only where a position exists; NaN fill values | CF layout, simple masking | proposed |
| Calendars ignored (offsets only); months/years units rejected | Offsets are calendar-independent | proposed |
| Velocity missing values replaced by 0 | NEMO land convention | proposed |
| `load = "progressive"` (default) or `"all"` | PROJECT.md: full map, progressive reading as an option. Default changed from `"all"` to `"progressive"` (INSTRUCT7b, approved): `"all"` reads every record of the files whatever the run duration (about 32 GB per 3-D variable for yearly CROCO files); results are identical | approved |
| Runtime stdlib dependency `Random`; test-only `Statistics` | Seeding RNG; test statistics | — |
