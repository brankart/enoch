# Examples

Complete runs of EnOCH, from the seeding to the figures. Each directory has
its own README with the data needed, the commands and the results. Model
files are not in the repository: each example says where to link them.

| Directory | Model, machine | What it shows |
|---|---|---|
| `vortex_ensemble/` | analytic fields, laptop | The whole chain on a two-member "ensemble" (a vortex turning in both directions), two labels, tracer tagging. No data needed. |
| `nemo_med12/` | NEMO MED12, laptop | Three Gaussian clouds advected for 5 days in two members of the MED12 ensemble (curvilinear grid, z-levels with partial bottom cells); trajectory maps. |
| `croco_swio/` | CROCO SWIO, laptop | Three Gaussian clouds advected for 9 days in two members of the SWIO ensemble (s-coordinates, free surface), tracer sampling, connectivity by cells and by areas. |
| `slurm/` | any, Slurm cluster | All members (and parts of members) of an ensemble in one Slurm launch with `--distribute`. |
| `jeanzay_po/` | NEMO MED12, Jean Zay (1 V100 + CPU) | First GPU test: 10⁶ particles for 30 days, the same run on the GPU and on the CPU, compared. |
| `jeanzay_po_pilot/` | NEMO MED12, Jean Zay (V100) | Pilots of the Po study: one member with 10⁶ particles, and 8 members with 10⁵, to design the full experiment. |
| `jeanzay_po_full/` | NEMO MED12, Jean Zay (V100) | Full Po experiment: continuous releases over 1979–2017, 5-year tracking, model Kv, one GPU per member; connectivity by conditions (depth layers, deep mixing, Strait of Otranto) and yearly cell maps. |
| `adastra_tromelin/` | CROCO SWIO, Adastra (CPU) | Full Tromelin experiment: continuous releases over 2017–2019, 180-day tracking, 30 members × 64 parts in one launch; connectivity by cells and by areas (arrival time and depth); entropy diagnostics. |

The laptop examples run in minutes. The cluster examples are full
ensemble experiments. Their resources are measured in their READMEs.
