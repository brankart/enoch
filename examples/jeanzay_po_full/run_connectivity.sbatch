#!/bin/bash
# EnOCH, full Po experiment: connectivity counts by condition
# (connectivity_full.toml) from the trajectory files of run_full.sbatch, one
# member per array task, on CPU (no GPU). Submit from this directory, after
# the advection of the members:
#     sbatch run_connectivity.sbatch                 # members 1-10
#     sbatch --array=4 run_connectivity.sbatch       # one member
# Output: connectivity/conn_po_mNNN.nc, enoch_conn.o<job>_<N>.
#
# Expected per member (estimate, report-ICONNECT2a; not measured on Jean
# Zay): reading lon, lat, depth and voavt (Float32, about 137 GB) and about
# 10^10 segments; a few tens of minutes on 40 cores. Memory: below 20 GB.
#SBATCH --job-name=enoch_conn
#SBATCH --account=egi@cpu
#SBATCH --array=1-10
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --hint=nomultithread
#SBATCH --qos=qos_cpu-t3
#SBATCH --time=04:00:00
#SBATCH --output=enoch_conn.o%A_%a
#SBATCH --error=enoch_conn.e%A_%a

set -e
MEMBER=${SLURM_ARRAY_TASK_ID:-${MEMBER:-1}}
ENOCH_DIR=${ENOCH_DIR:-$HOME/github/enoch}
export ENOCH_PROJECT=${ENOCH_PROJECT:-$ENOCH_DIR/envs/cuda}   # read by bin/enoch.jl; any environment with Enoch (no GPU used)
HERE=${SLURM_SUBMIT_DIR:-$PWD}
cd "$HERE"
if command -v module > /dev/null 2>&1; then
    module purge
    module load julia/1.12.5
    export JULIA_DEPOT_PATH=$HOME/.julia
fi
(cd "$ENOCH_DIR" && git log -1 --format="EnOCH commit %h (%cd)" 2>/dev/null) || true
date
/usr/bin/time -f "%e s elapsed, %M kB max resident" \
    julia --project="$ENOCH_PROJECT" -t "${SLURM_CPUS_PER_TASK:-4}" "$ENOCH_DIR/bin/enoch.jl" \
    connectivity connectivity_full.toml --member "$MEMBER"
date
