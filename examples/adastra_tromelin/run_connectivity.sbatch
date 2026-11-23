#!/bin/bash
# EnOCH, Tromelin example: connectivity counts of the 30 members in one
# parallel launch. The work units are the (member, label) pairs: here 30.
# Every Slurm task runs `enoch connectivity <config> --distribute` on
# SLURM_CPUS_PER_TASK threads. Layout: 30 tasks of 12 cores on 2 nodes.
# Memory: up to max_memory_gb (default 16 GB) per task for the counts by cell.
# Submit from the run directory, after run_advect.sbatch:
#     sbatch $HOME/github/enoch/examples/adastra_tromelin/run_connectivity.sbatch
#     CONFIG=connectivity_areas.toml sbatch .../run_connectivity.sbatch
#SBATCH --job-name=enoch_conn
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=15      # nodes x tasks = members x labels
#SBATCH --cpus-per-task=12        # Julia threads per task
#SBATCH --threads-per-core=1      # no hyper-threading
#SBATCH --time=02:00:00
#SBATCH --output=enoch_conn.o%j
#SBATCH --error=enoch_conn.e%j
##SBATCH --account=<project>
#SBATCH --constraint=GENOA
#SBATCH --exclusive

set -e
module purge
module load julia
# export JULIA_DEPOT_PATH=$WORKDIR/julia_depot   # if packages were installed there

ENOCH_DIR=${ENOCH_DIR:-$HOME/github/enoch}
CONFIG=${CONFIG:-connectivity_cells.toml}     # or connectivity_areas.toml
[ -f "$CONFIG" ] || { echo "no file $CONFIG"; exit 1; }

julia --project=$ENOCH_DIR -e 'using Enoch'

echo "configuration: $CONFIG"
date
mkdir -p Logs_conn
srun --ntasks=$SLURM_NTASKS --cpus-per-task=$SLURM_CPUS_PER_TASK --cpu-bind=cores \
     --output=Logs_conn/enoch_task_%t.log \
     julia -t $SLURM_CPUS_PER_TASK $ENOCH_DIR/bin/enoch.jl connectivity $CONFIG --distribute
date
