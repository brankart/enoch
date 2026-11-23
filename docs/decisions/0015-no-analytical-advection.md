# 0015 — No analytical advection; fixed-step Runge–Kutta on the `cgrid_flux` field

Date: 2026-11-23.

| Decision | Rationale | Status |
|---|---|---|
| `cgrid_flux` is integrated with the fixed-step schemes (Euler, RK2, RK4). An analytical scheme that solves the trajectory exactly for the interpolated velocity field (Blanke and Raynaud 1997, as in Ariane and TRACMASS; de Vries and Döös 2001 for time-dependent fields) is not planned. | **Uses:** EnOCH targets connectivity statistics over weeks to years, not accurate single trajectories. | approved (discussion after REPO2) |
| | **Dominant errors:** the error of the model velocities and of their sampling (daily or 5-day means) is larger than the time-step error, and chaotic separation amplifies all errors alike within days to weeks. Both schemes use the same interpolated field (linear within each cell from the face fluxes, constant or linear in time between records), so only the time-stepping error differs. The time-step error with `cgrid_flux` and Δt = 30 min is small: 4-day forward–backward return error, median 0.5 m, 95 % below 411 m (`validation/uniformity_swio`). | |
| | **GPU:** with an analytical scheme, each particle crosses a different number of cells per output interval. This breaks the uniform fixed-step kernels of `src/Architectures`, and it would complicate the model Kv scheme and the sampling of tracers at fixed times. | |
| | **Difficulty:** technically difficult, with no target application. | |
| | **Accuracy can still be gained:** where needed, a smaller time step costs only GPU time (Δt = 900 s gives 95 % below 171 m). | |
| | **Other tools:** applications that need exact single trajectories are better served by them: TRACMASS, Ariane, and Parcels with its `AdvectionAnalytical` kernel. | |
