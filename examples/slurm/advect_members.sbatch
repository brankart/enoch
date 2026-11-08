#!/bin/bash
# EnOCH: one parallel launch for all ensemble members (Slurm).
# Submit from the directory holding the configuration files:
#     sbatch /path/to/enoch/examples/slurm/advect_members.sbatch
# Adapt the #SBATCH lines and the variables below to the machine
# (here: Adastra, CINES, with the site Julia module).
#
# Every Slurm task runs `enoch advect <config> --distribute`: the work units
# (member, part) are shared among the tasks (task k of N takes units k,
# k + N, ...), so the same script serves any number of members and nodes.
#
#SBATCH --job-name=enoch_members
#SBATCH --nodes=1
#SBATCH --ntasks=2                # number of tasks (e.g. = number of members × PARTS)
#SBATCH --cpus-per-task=1         # cores per task (Julia threads, see THREADS below)
#SBATCH --threads-per-core=1      # no hyper-threading
#SBATCH --time=01:00:00
#SBATCH --output=enoch_members.o%j
#SBATCH --error=enoch_members.e%j
##SBATCH --account=<project>
##SBATCH --constraint=GENOA

set -e
module purge
module load julia
# export JULIA_DEPOT_PATH=$WORKDIR/julia_depot   # if packages were installed there

ENOCH_DIR=$HOME/github/enoch      # EnOCH repository
CONFIG=advect.toml                # advect configuration (members listed in [ensemble])
PARTS=1                           # parts per member (> 1: particles of a member split over tasks)

# Compile the package once, before the tasks start (otherwise every task
# would wait for the same precompilation).
julia --project=$ENOCH_DIR -e 'using Enoch'

# Julia threads: with 2 cores or more per task, one interactive thread reads
# the next records in the background ([input] prefetch) and the others
# advect the particles.
c=$SLURM_CPUS_PER_TASK
if [ "$c" -ge 2 ]; then THREADS="$((c - 1)),1"; else THREADS=1; fi

# The particle files must exist (run `enoch seed` before, once).
# One log per task: enoch_task_<task number, from 0>.log
date
srun --ntasks=$SLURM_NTASKS --cpus-per-task=$SLURM_CPUS_PER_TASK --cpu-bind=cores \
     --output=enoch_task_%t.log \
     julia -t $THREADS $ENOCH_DIR/bin/enoch.jl advect $CONFIG --distribute --parts $PARTS
date
