#!/bin/bash
# EnOCH, Tromelin example: create the particle file (once, for all members).
# Submit from the run directory (holding grid/, data/, work/ and the .toml files):
#     sbatch $HOME/github/enoch/examples/adastra_tromelin/run_seed.sbatch
#SBATCH --job-name=enoch_seed
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=02:00:00
#SBATCH --output=enoch_seed.o%j
#SBATCH --error=enoch_seed.e%j
##SBATCH --account=<project>
#SBATCH --constraint=HPDA

set -e
module purge
module load julia
# export JULIA_DEPOT_PATH=$WORKDIR/julia_depot   # if packages were installed there

ENOCH_DIR=${ENOCH_DIR:-$HOME/github/enoch}
mkdir -p work
date
julia -t 1 $ENOCH_DIR/bin/enoch.jl seed seed_tromelin.toml
date
