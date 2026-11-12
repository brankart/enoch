#!/bin/sh
# CROCO SWIO example (members 001, 002): run from this directory after
# creating the link `data` to the directory holding the CROCO files.
set -e
ENOCH="julia -t auto ../../bin/enoch.jl"
$ENOCH seed seed_sites.toml
$ENOCH advect advect.toml
$ENOCH connectivity connectivity.toml

PY=../../visualization/.venv/bin/python
if [ -x "$PY" ]; then
    export PYTHONPATH=../../visualization
    MASK=work/mask.nc
    $PY -c "
import xarray as xr
g = xr.open_dataset('data/croco_grid_swio2.nc')
xr.Dataset({'glamt': (('t','y','x'), g.lon_rho.values[None]), 'gphit': (('t','y','x'), g.lat_rho.values[None]),
            'tmask': (('t','z','y','x'), (g.mask_rho.values[None, None] > 0).astype('int8'))}).to_netcdf('$MASK')"
    $PY -m enoch_viz.trajectories work/output/traj_sites_m001.nc work/output/traj_sites_m002.nc \
        --grid $MASK --max-particles 600 -o work/map_sites.png
    $PY -m enoch_viz.trajectories work/output/traj_sites_m001.nc work/output/traj_sites_m002.nc \
        --grid $MASK --max-particles 600 --color temp -o work/map_temp.png
    $PY -m enoch_viz.particles work/output --grid data/croco_grid_swio2.nc -o work/particles.gif
    $PY -m enoch_viz.connectivity work/connectivity --animate delay -o work/connectivity.gif
fi
