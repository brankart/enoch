#!/bin/sh
# Run the whole chain from this directory: sh run.sh
set -e
ENOCH="julia -t auto ../../bin/enoch.jl"
$ENOCH vortex vortex_member1.toml
$ENOCH vortex vortex_member2.toml
$ENOCH seed seed_A.toml
$ENOCH seed seed_B.toml
$ENOCH advect advect.toml

# Figures (needs the Python environment of visualization/README.md)
PY=../../visualization/.venv/bin/python
if [ -x "$PY" ]; then
    export PYTHONPATH=../../visualization
    GRID=work/member1/vortex_mesh_mask.nc
    $PY -m enoch_viz.trajectories work/output/traj_A_m1.nc work/output/traj_A_m2.nc \
        --grid $GRID --max-particles 300 -o work/map_A_sites.png
    $PY -m enoch_viz.trajectories work/output/traj_A_m1.nc work/output/traj_A_m2.nc \
        --grid $GRID --color angdist --max-particles 300 -o work/map_A_angdist.png
    $PY -m enoch_viz.animate work/output/traj_A_m1.nc --grid $GRID --max-particles 1000 \
        -o work/anim_A_m1.gif
fi
