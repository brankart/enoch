#!/bin/bash
# EnOCH, Tromelin example: advection of all members in one parallel launch.
# 30 members x 64 parts = 1920 work units (member, part), one core each,
# on 10 GENOA nodes of 192 cores. Every Slurm task runs
# `enoch advect advect.toml --distribute --parts 64` and takes its own units.
# Measured (27 members on 9 nodes): 2.9 h elapsed, 146-154 core-hours per member.
# Submit from the run directory, after run_seed.sbatch:
#     sbatch $HOME/github/enoch/examples/adastra_tromelin/run_advect.sbatch
#SBATCH --job-name=enoch_advect
#SBATCH --nodes=10
#SBATCH --ntasks-per-node=192     # nodes x tasks = members x PARTS
#SBATCH --cpus-per-task=1         # one Julia thread per task
#SBATCH --threads-per-core=1      # no hyper-threading
#SBATCH --time=05:00:00
#SBATCH --output=enoch_advect.o%j
#SBATCH --error=enoch_advect.e%j
##SBATCH --account=<project>
#SBATCH --constraint=GENOA
#SBATCH --exclusive

set -e
module purge
module load julia
# export JULIA_DEPOT_PATH=$WORKDIR/julia_depot   # if packages were installed there

ENOCH_DIR=${ENOCH_DIR:-$HOME/github/enoch}
CONFIG=advect.toml
PARTS=64

# Compile the package once, before the tasks start (otherwise every task
# would wait for the same precompilation).
julia --project=$ENOCH_DIR -e 'using Enoch'

# One log per task: Logs/enoch_task_<task number, from 0>.log
date
mkdir -p Logs
srun --ntasks=$SLURM_NTASKS --cpus-per-task=$SLURM_CPUS_PER_TASK --cpu-bind=cores \
     --output=Logs/enoch_task_%t.log \
     julia --heap-size-hint=3G -t 1 $ENOCH_DIR/bin/enoch.jl advect $CONFIG --distribute --parts $PARTS
date
