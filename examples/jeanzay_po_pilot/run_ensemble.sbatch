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
# Expected per member (estimate from job 147056 and local benchmarks, not
# measured at 10⁵ particles): about 20 min, i.e. about 3 GPU-hours for the 8
# members. Needs EnOCH with the tracer sampling done once per output step
# (SIMUMED3b): before it, the output cost about 1 s per model day whatever the
# number of particles (45-60 min per member).
#SBATCH --job-name=enoch_ens
#SBATCH --account=egi@v100
#SBATCH --array=1-8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=10
#SBATCH --hint=nomultithread
#SBATCH --qos=qos_gpu-t3
#SBATCH --time=01:00:00
#SBATCH --output=enoch_ens.o%A_%a
#SBATCH --error=enoch_ens.e%A_%a

set -e
HERE=${SLURM_SUBMIT_DIR:-$PWD}
export MEMBER=${SLURM_ARRAY_TASK_ID:-${MEMBER:-1}}
M3=$(printf "%03d" "$MEMBER")
export NPART=${NPART:-100000}
# Per-member directories, always set here: inherited values would make all
# members share the same files. (Not WORK: Jean Zay sets $WORK to the WORK
# file system, which made all members write there in job 160530.)
export PILOT_WORK=work/m$M3
export PILOT_ANALYSIS=analysis/m$M3
export PILOT_GPULOG=$PILOT_ANALYSIS/gpu_memory.log
# RELEASE_START, RELEASE_DAYS, TRACK_DAYS, DEVICE, ANALYSE, ENOCH_DIR,
# ENOCH_PROJECT: as in run_pilot.sbatch (same defaults).
exec bash "$HERE/run_pilot.sbatch"
