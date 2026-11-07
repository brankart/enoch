#!/bin/bash
# EnOCH: one process per ensemble member, one core per process (Slurm).
# Submit from the directory holding the configuration files:
#     sbatch /path/to/enoch/examples/slurm/advect_members.sbatch
# Adapt the #SBATCH lines and the variables below to the machine
# (here: Adastra, CINES, with the site Julia module).
#
#SBATCH --job-name=enoch_members
#SBATCH --nodes=1
#SBATCH --ntasks=2                # = number of members in MEMBERS
#SBATCH --cpus-per-task=1         # cores (and Julia threads) per member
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

export ENOCH_DIR=$HOME/github/enoch       # EnOCH repository
export ENOCH_CONFIG=advect.toml           # advect configuration (same for all members)
export ENOCH_MEMBERS="1 2"                # one Slurm task per member, in this order

nmembers=$(echo $ENOCH_MEMBERS | wc -w)
[ "$nmembers" -eq "$SLURM_NTASKS" ] || {
    echo "ENOCH_MEMBERS has $nmembers members but the job has $SLURM_NTASKS tasks" >&2; exit 1; }

# Compile the package once, before the tasks start (otherwise every task
# would wait for the same precompilation).
julia --project=$ENOCH_DIR -e 'using Enoch'

# The particle files must exist (run `enoch seed` before, once).
date
srun --ntasks=$SLURM_NTASKS --cpus-per-task=$SLURM_CPUS_PER_TASK --cpu-bind=cores \
     $ENOCH_DIR/examples/slurm/member_task.sh
date
