#!/bin/sh
# MED12 example (members 001, 002): run from this directory after creating
# the link `data` to the directory holding the NEMO files (see README.md).
set -e
ENOCH="julia -t auto ../../bin/enoch.jl"
$ENOCH seed seed_sites.toml
$ENOCH advect advect.toml

PY=../../visualization/.venv/bin/python
if [ -x "$PY" ]; then
    export PYTHONPATH=../../visualization
    $PY -m enoch_viz.trajectories work/output/traj_sites_m001.nc work/output/traj_sites_m002.nc \
        --grid data/mesh_mask_MED12_v75_full.nc --max-particles 600 -o work/map_sites.png
    $PY -m enoch_viz.trajectories work/output/traj_sites_m001.nc work/output/traj_sites_m002.nc \
        --grid data/mesh_mask_MED12_v75_full.nc --max-particles 600 \
        --extent 10.5 13.5 35.8 38.2 -o work/map_sicily.png
    $PY -m enoch_viz.particles work/output --grid data/mesh_mask_MED12_v75_full.nc -o work/particles.gif
fi
