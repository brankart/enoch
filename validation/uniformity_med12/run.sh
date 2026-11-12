#!/bin/sh
# Uniformity diagnostic on MED12, central Adriatic (INSTRUCT11, Part A). Run
# from this directory after creating the link `data` to the MED12 files (as
# in examples/nemo_med12); outputs in output/. Set ENOCH_DIR if the
# repository is elsewhere.
set -e
ENOCH_DIR=${ENOCH_DIR:-../..}
ENOCH="julia -t auto --project=$ENOCH_DIR $ENOCH_DIR/bin/enoch.jl"
ANALYSE="julia -t auto --project=$ENOCH_DIR analyse.jl"
$ENOCH seed seed.toml
$ENOCH advect advect_linear.toml              # interpolation = "linear"
$ENOCH advect advect_flux.toml                # interpolation = "cgrid_flux"
for run in linear flux; do
    $ANALYSE output/$run/traj_adriatic_m001.nc 15.5 43.0 300 120 output/report_$run.md
done
# Part B: Kv from the model (voavt), and a synthetic convective Kv in the South Adriatic Pit
$ENOCH advect advect_flux_kv.toml             # Kh = 0, coast lost
$ENOCH advect advect_flux_kv_kh.toml          # Kh = 10 m²/s, coast reflected
for run in flux_kv flux_kv_kh; do
    $ANALYSE output/$run/traj_adriatic_m001.nc 15.5 43.0 300 120 output/report_$run.md
done
julia --project=$ENOCH_DIR make_convective_kv.jl
$ENOCH seed seed_pit.toml
$ENOCH advect advect_flux_convective.toml
$ANALYSE output/flux_convective/traj_pit_m001.nc 18.0 41.8 250 100 output/report_flux_convective.md
