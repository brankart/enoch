#!/bin/bash
# EnOCH, Po pilot (SIMUMED2) on Jean Zay, one V100 GPU: member 001, 10⁶
# particles released uniformly over one year off the Po delta, each tracked
# for 5 years (about 6 simulated years), Kv from the model, daily output with
# T, S and Kv. Then the pilot analysis (analyse_pilot.jl).
#
# Self-contained: copy this directory anywhere, add the link `data` to the
# extracted MED12 files, and submit from there:
#     data/mesh_mask_MED12_adriatic.nc
#     data/001ENS04_5d_*_grid{U,V,W,T}_.nc       (all years, or at least the run period)
#     sbatch run_pilot.sbatch
# Outputs: work/ (configurations, particle file; work/output/: trajectories,
# about 58 GB, so work/ may be a link to SCRATCH),
# analysis/ (tables, maps), gpu_memory.log.
#
# Settings (environment variables, defaults below), e.g.
#     RELEASE_START=2001-01-01 sbatch run_pilot.sbatch
# ENOCH_DIR (EnOCH repository) and ENOCH_PROJECT (Julia environment with
# CUDA, see examples/jeanzay_po/setup_cuda_env.sh) locate the code.
#
# Charged as 1 GPU (10 cores = the share of one V100, no --exclusive), for the
# elapsed time. Measured (job 147056, 10⁶ particles, 5-year tracking): 1 h 42 min
# in total (stepping 56 min, output 37 min, analysis 7 min).
#
# The ensemble pilot (8 members, 10⁵ particles each) runs this same script
# through run_ensemble.sbatch, with PILOT_WORK, PILOT_ANALYSIS and PILOT_GPULOG per member.
#SBATCH --job-name=enoch_pilot
#SBATCH --account=egi@v100
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=10
#SBATCH --hint=nomultithread
#SBATCH --qos=qos_gpu-t3
#SBATCH --time=04:00:00
#SBATCH --output=enoch_pilot.o%j
#SBATCH --error=enoch_pilot.e%j

set -e
RELEASE_START=${RELEASE_START:-1999-01-01}   # first release: first record at or after this date
RELEASE_DAYS=${RELEASE_DAYS:-365}            # release period
TRACK_DAYS=${TRACK_DAYS:-1826}               # tracking of each particle (5 years, whole days)
NPART=${NPART:-1000000}                      # particles released over the period
MEMBER=${MEMBER:-1}
DEVICE=${DEVICE:-cuda}                       # cpu for a local test
ANALYSE=${ANALYSE:-1}                        # 0: advection only
PILOT_WORK=${PILOT_WORK:-work}               # configurations, particle file, output/ (trajectories)
                                             # (not WORK: Jean Zay defines $WORK)
PILOT_ANALYSIS=${PILOT_ANALYSIS:-analysis}               # analysis results
PILOT_GPULOG=${PILOT_GPULOG:-gpu_memory.log}             # GPU memory, sampled every minute
ENOCH_DIR=${ENOCH_DIR:-$HOME/github/enoch}
export ENOCH_PROJECT=${ENOCH_PROJECT:-$ENOCH_DIR/envs/cuda}

HERE=${SLURM_SUBMIT_DIR:-$PWD}               # this directory (copied anywhere)
cd "$HERE"
if command -v module > /dev/null 2>&1; then
    module purge
    module load julia/1.12.5 cuda/12.6.3
    export JULIA_DEPOT_PATH=$HOME/.julia     # the depot used by setup_cuda_env.sh
fi
JULIA="julia --project=$ENOCH_PROJECT"
THREADS="$(( ${SLURM_CPUS_PER_TASK:-4} - 1 )),1"   # one interactive thread reads ahead
# Elapsed time and memory of a command (GNU time on Jean Zay; plain run elsewhere).
timed() {
    if /usr/bin/time -f "" true > /dev/null 2>&1; then
        /usr/bin/time -f "%e s elapsed, %M kB max resident" "$@"
    else
        "$@"
    fi
}
M3=$(printf "%03d" "$MEMBER")

command -v nvidia-smi > /dev/null 2>&1 && \
    nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv

# Times of the run, read from the u files (checks that they cover the run).
read T0 T1 DURATION TRACK < <($JULIA start_time.jl "$RELEASE_START" "$RELEASE_DAYS" "$TRACK_DAYS" \
                                     data/${M3}ENS04_5d_*_gridU_.nc)
[ -n "$TRACK" ] || { echo "start_time.jl failed (see the error file)"; exit 1; }
echo "T0 = $T0 s, T1 = $T1 s, duration = $DURATION s, tracking = $TRACK s, $NPART particles, member $M3"

echo "working directory $PILOT_WORK, analysis $PILOT_ANALYSIS"
mkdir -p "$PILOT_WORK/output" "$PILOT_ANALYSIS"
sed -e "s/@T0@/$T0/" -e "s/@T1@/$T1/" -e "s/@NPART@/$NPART/" -e "s|@WORK@|$PILOT_WORK|" \
    seed_pilot.toml > "$PILOT_WORK/seed_pilot.toml"
sed -e "s/@T0@/$T0/" -e "s/@DURATION@/$DURATION/" -e "s/@TRACK@/$TRACK/" \
    -e "s/@MEMBER@/$MEMBER/" -e "s/@DEVICE@/$DEVICE/" -e "s|@WORK@|$PILOT_WORK|" \
    advect_pilot.toml > "$PILOT_WORK/advect_pilot.toml"

date
$JULIA $ENOCH_DIR/bin/enoch.jl seed "$PILOT_WORK/seed_pilot.toml"

# GPU memory used, sampled every minute during the advection.
MONITOR=""
if [ "$DEVICE" = cuda ] && command -v nvidia-smi > /dev/null 2>&1; then
    nvidia-smi --query-gpu=timestamp,memory.used --format=csv,noheader -l 60 > "$PILOT_GPULOG" &
    MONITOR=$!
fi
date
timed julia -t $THREADS $ENOCH_DIR/bin/enoch.jl advect "$PILOT_WORK/advect_pilot.toml"
[ -n "$MONITOR" ] && kill $MONITOR
date
ls -l "$PILOT_WORK/output/traj_po_m${M3}.nc"

if [ "$ANALYSE" = 1 ]; then
    timed julia -t $THREADS --project=$ENOCH_PROJECT analyse_pilot.jl "$PILOT_WORK/output/traj_po_m${M3}.nc" \
        data/mesh_mask_MED12_adriatic.nc "$PILOT_ANALYSIS"
    [ -f "$PILOT_GPULOG" ] && echo "GPU memory used (max): $(awk -F', ' '{print $2}' "$PILOT_GPULOG" | sort -n | tail -1)"
    date
fi
