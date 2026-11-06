# File formats

## NEMO-like input files (written by `enoch vortex`)

Dimensions are listed as in `ncdump` (slowest first). In Julia arrays the
order is reversed: `uo[i, j, k, n]`.

### `<prefix>_mesh_mask.nc`

| Variable | Dimensions | Units | Content |
|---|---|---|---|
| `glamX`, `gphiX` (X = t, u, v, f) | (t, y, x) | degrees_east / degrees_north | longitude, latitude of X points |
| `e1X`, `e2X` | (t, y, x) | m | zonal, meridional scale factors |
| `e3t_0`, `e3u_0`, `e3v_0` | (t, z, y, x) | m | layer thickness |
| `gdept_0`, `gdepw_0` | (t, z, y, x) | m, positive down | depth of T and W points |
| `gdept_1d`, `gdepw_1d`, `e3t_1d` | (t, z) | m | same, 1D |
| `tmask`, `umask`, `vmask`, `fmask` | (t, z, y, x) | – | 1 ocean, 0 land |

Staggering (NEMO convention, same index for a cell and its east/north faces):
U(i, j) is half a cell east of T(i, j), V(i, j) half a cell north, F both;
W(k) is the top face of T cell k (k = 1 at the surface).

### Field files `<prefix>_grid_{U,V,W,T}[_NNNN].nc`

| File | Variable | Dimensions | Units |
|---|---|---|---|
| grid_U | `uo` eastward velocity | (time_counter, depthu, y, x) | m s-1 |
| grid_V | `vo` northward velocity | (time_counter, depthv, y, x) | m s-1 |
| grid_W | `wo` vertical velocity, positive upward | (time_counter, depthw, y, x) | m s-1 |
| grid_T | `angdist` tracer | (time_counter, deptht, y, x) | degree |

Each file also holds `nav_lon`, `nav_lat` (y, x), its depth coordinate and
`time_counter` in `seconds since <time_origin>` (calendar `standard`).
With `records_per_file > 0` the time axis is split into a numbered sequence
of files (`_0001`, `_0002`, …).

Global attributes store every parameter as `<section>.<name>` (booleans as
strings), plus `title`, `source` (code version) and `comment`.

**Compatibility note.** The layout follows NEMO / XIOS conventions as known
to the authors. Variable names and dimensions differ between NEMO versions
and output configurations; the NEMO reader (plan step 9) will make them
configurable and must be checked against real files.
