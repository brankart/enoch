# 0010 — Reflecting coast by default (INSTRUCT10b)

Date: 2026-11-11.

| Decision | Rationale | Status |
|---|---|---|
| `[boundaries] coast = "reflect"` (default) / `"lost"` | Requested (INSTRUCT10b). With the `linear` scheme, all coastal losses without diffusion are numerical (≈ 9 % in 5 days for particles starting next to the coast, INSTRUCT10a); with diffusion, losing particles on contact depletes coastal cells (7–12 %), against the well-mixed condition | approved (INSTRUCT10b) |
| Specular reflection of the displacement on the first land face crossed, in grid index space; repeated (corners), else no displacement for the step; applied to the deterministic step and to the diffusion increment | Simple, local, no new state, same per-particle code on CPU and GPU; exact on orthogonal grids | proposed |
| Displacements crossing no land face are unchanged (no coordinate round trip) | Results away from the coast bit-identical to `coast = "lost"` | proposed |
| Particles released on land stay lost at release; open boundary and bottom options unchanged | Reflection concerns motion, not seeding errors; bottom/lateral steps of z-level grids keep their own option | proposed |
| Reflection is a correction of the interpolation error for the deterministic step; the flux-preserving scheme remains planned (item 1 of POSTPONED.md) | A flux scheme removes the cause (normal flux through land faces); reflection only removes its consequence (loss) | proposed |
