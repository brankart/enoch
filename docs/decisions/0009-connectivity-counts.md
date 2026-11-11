# 0009 — Connectivity diagnostic: first-arrival counts (ICONNECT1/1a)

Date: 2026-11-11.

| Decision | Rationale | Status |
|---|---|---|
| Destinations: disjoint blocks of `cell_block` × `cell_block` model T cells; a particle reaches a block when it enters one of its ocean cells | A partition (fractions over destinations add up), cheaper than overlapping disks around every node (report-ICONNECT1 §2) | approved (ICONNECT1a) |
| Several block sizes in one pass (`cell_block = [1, 3, ...]`): cells crossed mapped to their block at each size, first arrival per size | First arrival in a block cannot be aggregated from cell counts afterwards (a particle is counted in every cell it crosses); extra sizes cost ~6 % | approved (after ICONNECT1a) |
| Store counts by release bin and delay bin (`first_arrival`, `released`, `lost`, `incomplete`); source windows, cumulative values and confidence intervals computed when read | Exact information at the volume of one array; any window dt_o (multiple of the bin) chosen afterwards | approved (ICONNECT1a) |
| Offline detection along segments between observations (straight in grid index space, uniform in time), plus the path to the loss position | Points miss passages (daily displacement ≈ 1.5 cells on SWIO) | approved (ICONNECT1a) |
| Occupancy at ages k × delay_bin_s as an option | Dispersal kernel at fixed age, almost free in the same loop | approved (ICONNECT1a) |
| Command `enoch connectivity` in Julia, reusing grids, index search, file patterns, task distribution | Natural complement to seeding and advection | approved (ICONNECT1a) |
| Release bins from the start of the advection run (attribute `advection.start_time_s`) over its duration; files of one (member, label) must share the run attributes | Bins identical for all parts and members, whatever the files read | proposed |
| `max_delay_s` ≤ tracking duration (error otherwise); `incomplete` counts the particles cut by the end of the run | No silent zeros at long delays | proposed |
| Segments crossing more than `max_segment_cells` (default 50) cells not followed, counted in `rejected_segments`, warning | Corrupted input (a transferred file had 1 MiB of zeros, ICONNECT1 §0) must not create spurious arrivals | proposed |
| First arrival per particle with a stamp array per thread (particles processed one after the other); per-thread increment buffers added to dense totals | No set per particle offline; memory independent of the grid per thread; online version will keep a set per particle in flight | proposed |
| Online computation, ensemble diagnostics, transition matrices between selected sources and destinations, destinations defined by tracers | — | postponed |
