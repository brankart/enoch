#!/bin/bash
# EnOCH, full Po experiment: connectivity counts by condition
# (connectivity_full.toml) from the trajectory files of run_full.sbatch, one
# member per array task, on CPU (no GPU). Submit from this directory, after
# the advection of the members:
#     sbatch run_connectivity.sbatch                 # members 1-10
#     sbatch --array=4 run_connectivity.sbatch       # one member
#     CONFIG=connectivity_yearly.toml sbatch run_connectivity.sbatch   # yearly cell maps
# Output: work/connectivity/conn_po_mNNN.nc (work/connectivity_yearly/
# conn_yearly_po_mNNN.nc with connectivity_yearly.toml) (work -> SCRATCH; the job stops if the output
# directory is in HOME, unless ALLOW_HOME=1), enoch_conn.o<job>_<N>.
#
# Measured per member (job 184978, member 1, 40 cores): 1908 s for the
# whole connectivity step (reading lon, lat, depth and voavt, Float32, about
# 137 GB; 9 destinations); counts by destination cell 0.66 GB, one pass.
#SBATCH --job-name=enoch_conn
#SBATCH --account=egi@cpu
#SBATCH --array=1-10
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --hint=nomultithread
#SBATCH --qos=qos_cpu-t3
#SBATCH --time=02:00:00
#SBATCH --output=enoch_conn.o%A_%a
#SBATCH --error=enoch_conn.e%A_%a

set -e
MEMBER=${SLURM_ARRAY_TASK_ID:-${MEMBER:-1}}
CONFIG=${CONFIG:-connectivity_full.toml}      # or connectivity_yearly.toml
[ -f "$CONFIG" ] || { echo "no file $CONFIG"; exit 1; }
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
# Output: the directory of [output] in $CONFIG, not in HOME
# (small quota; job 184978 wrote there).
OUT_DIR=$(awk -F'"' '/^directory *=/ {print $2; exit}' "$CONFIG")
[ -n "$OUT_DIR" ] || { echo "no [output] directory in $CONFIG"; exit 1; }
mkdir -p "$OUT_DIR"
OUT_REAL=$(cd "$OUT_DIR" && pwd -P)
HOME_REAL=$(cd "$HOME" && pwd -P)
case "$OUT_REAL/" in
    "$HOME_REAL"/*) [ "${ALLOW_HOME:-0}" = 1 ] || { echo "output directory $OUT_REAL is in HOME: make work a link to SCRATCH (or ALLOW_HOME=1)"; exit 1; } ;;
esac
echo "configuration: $CONFIG, output directory: $OUT_REAL"
date
/usr/bin/time -f "%e s elapsed, %M kB max resident" \
    julia --project="$ENOCH_PROJECT" -t "${SLURM_CPUS_PER_TASK:-4}" "$ENOCH_DIR/bin/enoch.jl" \
    connectivity "$CONFIG" --member "$MEMBER"
date
