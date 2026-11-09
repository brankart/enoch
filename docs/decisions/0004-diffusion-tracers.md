# 0004 — Sub-grid diffusion and tracer sampling (request C)

Date: 2026-11-06.

| Decision | Rationale | Status |
|---|---|---|
| Constant Kh, Kv; interface ready for Kv from model files (with ∂Kv/∂z drift) | INSTRUCT5 | approved |
| Reproducible stochastic diffusion: counter-based random numbers keyed by (seed, member, label, id, step, component) | INSTRUCT5; independent of threads/parts/order | approved (method proposed) |
| Euler–Maruyama increment after the deterministic step (operator splitting) | Simple; exact for constant K | proposed |
| Independent noise per member by default (`same_noise_for_all_members` option) | Each member is a realisation; option to isolate flow differences | proposed |
| Surface `auto` (default): reflect when Kv > 0, clamp otherwise | INSTRUCT6 | approved |
| Bottom option `reflect` (default stays `lost`) | INSTRUCT6 | approved |
| Independent noise per member by default, `same_noise_for_all_members` option | INSTRUCT6 | approved |
| Backward diffusion: same random walk; refinements postponed | INSTRUCT6 | approved |
| Tracers sampled at output times only, with mask-aware trilinear interpolation (NaN if only land) | Land zeros would bias values near coasts | proposed |
| Trajectory files: time(obs) | INSTRUCT5 | approved; replaced by time(trajectory, obs), see 0008 |
| Gaussian seeding truncated by the mask (rejection sampling) | INSTRUCT5 | approved |
