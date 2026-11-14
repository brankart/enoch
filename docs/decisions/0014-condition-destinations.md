# 0014 — Destinations defined by a condition; release-bin groups (ICONNECT2/2a)

Date: 2026-11-14.

| Decision | Rationale | Status |
|---|---|---|
| Destinations defined by a named Boolean condition in a `[destinations]` table (`name = "condition"` or an inline table with options), areas in an `[areas]` table (polygon file or list of [lon, lat]) | Your one-line format `name: condition` is a TOML key–value pair: no new file format | approved (ICONNECT2a, 1) |
| Closed grammar (comparisons, `in [a, b]`, `month in {...}`, `in area`, and/or/not), parsed by EnOCH; no evaluation of Julia code | Safe, reportable errors, compiles to a plain program usable on a GPU (online later) | proposed (report-ICONNECT2 §2.1) |
| Variables: lon, lat, age_days, year, month, doy, and any variable (obs, trajectory) of the trajectory files (depth, tracers) | `depth` positive down as stored (no `z` with a sign convention) | proposed (report-ICONNECT2 §1.2) |
| Areas = ocean model cells whose T point lies inside the polygon | Consistent with the cell destinations and the index-space traversal; one-cell resolution; exact polygon test postponed | approved (ICONNECT2a, 3) |
| Detection along the segment between observations: numeric variables linear in time, calendar piecewise constant, areas from the cell traversal; and/or/not as intersection/union/complement of interval sets (fixed capacity 8; overflow merged and counted) | Exact for the linear path; consistent with the segments of ICONNECT1a | proposed (report-ICONNECT2 §2.3) |
| Products: `event` (release, delay) and the per-particle table by default; `map = "first"` (cell of the event) and `map = "arrival"` (first entry per cell while the condition holds) on request; `occupancy` (condition true at age a·Δdt) and `count = "entries"` as options | (a) + (c) by default and both map meanings | approved (ICONNECT2a, 2 and 5) |
| `reset = "year"` (from `year_start`) or `"month"`: first event counted again in each period; `event_period` by exact period; table slot j = period(release) + j − 1; forward runs only | Non-compensating per-winter indicators (SIMUMED4) without `{year}` templates | approved (ICONNECT2a, 4) |
| Path to the loss position followed for conditions without tracers (depth from `depth_lost`) | Tracers are not stored at the loss | proposed |
| Calendar without dependency (proleptic Gregorian, days ↔ civil date) | No new package; plain arithmetic, usable on a GPU | proposed |
| Tool fixes for the Po files: `time` not read (observation k at release + (k − 1) Δ_obs); positions and variables kept as stored (Float32); block size from `block_memory_mb`; memory of the dense counts per release bin computed at start, release bins processed in groups within `max_memory_gb` and written when complete; output written to `.part` and renamed | 274 GB Float32 files of 1827 observations (Jean Zay job 164911): the former Float64 blocks of 65 536 particles needed about 1 GB per variable, and dense 5-day maps 48 GB per member | approved (ICONNECT2a, 6) |
| `[connectivity] destination = "none"`: only the condition destinations | Po: cell maps not needed at full resolution | proposed |
| Online computation of the condition destinations | Design in report-ICONNECT2 §4 (evaluation at the output steps first) | postponed |
