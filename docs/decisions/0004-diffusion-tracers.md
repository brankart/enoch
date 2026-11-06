# 0004 — Sub-grid diffusion and tracer sampling (request C)

Date: 2026-11-06.

| Decision | Rationale | Status |
|---|---|---|
| Constant Kh, Kv; interface ready for Kv from model files (with ∂Kv/∂z drift) | INSTRUCT5 | approved |
| Reproducible stochastic diffusion: counter-based random numbers keyed by (seed, member, label, id, step, component) | INSTRUCT5; independent of threads/parts/order | approved (method proposed) |
| Euler–Maruyama increment after the deterministic step (operator splitting) | Simple; exact for constant K | proposed |
| Independent noise per member by default (`same_noise_for_all_members` option) | Each member is a realisation; option to isolate flow differences | proposed |
| Default surface stays `clamp`, warning when Kv > 0 (reflect recommended) | No silent change of a default | proposed — to decide |
| Tracers sampled at output times only, with mask-aware trilinear interpolation (NaN if only land) | Land zeros would bias values near coasts | proposed |
| Trajectory files: time(obs) | INSTRUCT5 | approved |
| Gaussian seeding truncated by the mask (rejection sampling) | INSTRUCT5 | approved |
