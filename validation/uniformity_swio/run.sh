#!/bin/sh
# Uniformity diagnostic on SWIO (INSTRUCT10a). Run from this directory after
# creating the link `data` to the SWIO files (as in examples/croco_swio);
# outputs in output/ (about 17 GB). Set ENOCH_DIR if the repository is
# elsewhere.
set -e
ENOCH_DIR=${ENOCH_DIR:-../..}
ENOCH="julia -t auto,1 --project=$ENOCH_DIR $ENOCH_DIR/bin/enoch.jl"
ANALYSE="julia -t auto --project=$ENOCH_DIR analyse.jl"
$ENOCH seed seed.toml
$ENOCH seed seed_madagascar.toml
$ENOCH advect advect.toml                     # coast = "lost"
$ENOCH advect advect_diffusion.toml
$ENOCH advect advect_reflect.toml             # coast = "reflect" (INSTRUCT10b)
$ENOCH advect advect_diffusion_reflect.toml
$ENOCH advect advect_flux.toml                # interpolation = "cgrid_flux" (INSTRUCT10c)
$ENOCH advect advect_diffusion_flux.toml
for run in nodiff diffusion nodiff_reflect diffusion_reflect nodiff_flux diffusion_flux; do
    $ANALYSE output/$run/traj_mascarene_m001.nc 56.5 -20.8 400 150 output/report_mascarene_$run.md
    $ANALYSE output/$run/traj_madagascar_m001.nc 50.0 -18.0 400 150 output/report_madagascar_$run.md
done
