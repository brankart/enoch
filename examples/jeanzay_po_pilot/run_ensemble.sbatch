#!/bin/bash
# EnOCH, Po ensemble pilot (SIMUMED3a) on Jean Zay: members 001-008, each
# exactly as the first pilot (run_pilot.sbatch: releases over 1999, 5-year
# tracking, same physics, same analysis), with 10⁵ particles instead of 10⁶.
# Aim: a first estimate of the spread between members (and of the fixed cost
# per time step at a low particle number).
#
# A Slurm job array: one task per member, each on one V100 with 10 cores, no
# --exclusive (charged as 1 GPU each). Every task runs run_pilot.sbatch
# unchanged, with per-member directories:
#     work/mNNN/         configurations, particle file, output/traj_po_mNNN.nc (about 6 GB)
#     analysis/mNNN/     analysis of the member, gpu_memory.log
# Submit from the pilot directory (with its `data` link), as the first pilot:
#     sbatch run_ensemble.sbatch
# The data must contain the files of members 001-008 (README: input files).
# After all tasks have finished, the spread between members:
#     julia --project=$HOME/github/enoch/envs/cuda ensemble_spread.jl analysis/ensemble analysis/m0*/events.nc
#
# Expected per member (estimate from job 147056 and a local benchmark, not
# measured at 10⁵ particles): 45-60 min, i.e. 6-8 GPU-hours for the 8 members.
# The output does not shrink with the particle number: the tracers are
# sampled once per group of particles released at the same time step, with a
# fixed cost of about 50 µs per group (up to 365 groups per step here), i.e.
# about 1 s per model day whatever the number of particles.
#SBATCH --job-name=enoch_ens
#SBATCH --account=egi@v100
#SBATCH --array=1-8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=10
#SBATCH --hint=nomultithread
#SBATCH --qos=qos_gpu-t3
#SBATCH --time=02:00:00
#SBATCH --output=enoch_ens.o%A_%a
#SBATCH --error=enoch_ens.e%A_%a

set -e
HERE=${SLURM_SUBMIT_DIR:-$PWD}
export MEMBER=${SLURM_ARRAY_TASK_ID:-${MEMBER:-1}}
M3=$(printf "%03d" "$MEMBER")
export NPART=${NPART:-100000}
export WORK=${WORK:-work/m$M3}
export ANALYSIS=${ANALYSIS:-analysis/m$M3}
export GPULOG=${GPULOG:-$ANALYSIS/gpu_memory.log}
# RELEASE_START, RELEASE_DAYS, TRACK_DAYS, DEVICE, ANALYSE, ENOCH_DIR,
# ENOCH_PROJECT: as in run_pilot.sbatch (same defaults).
exec bash "$HERE/run_pilot.sbatch"
