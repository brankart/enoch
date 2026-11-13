#!/bin/bash
# EnOCH, full Po experiment (SIMUMED4a) on Jean Zay: one member per array
# task, one V100 GPU each. Particles released uniformly off the Po delta at
# 10 000 per 30 days, from the first record of the files until 3 years
# before their last record (about 38.5 years, 4.7·10⁶ particles per member),
# each tracked for 5 years with daily output of positions, T, S and Kv, until
# the end of the files. Same physics and seeding as the pilots
# (examples/jeanzay_po_pilot). No analysis in this job: the trajectory files
# are analysed afterwards (on CPU).
#
# Self-contained: copy this directory anywhere, add the links `data` (the
# extracted MED12 files) and `work` (to SCRATCH: about 270 GB per member),
# and submit from there:
#     data/mesh_mask_MED12_adriatic.nc
#     data/NNNENS04_5d_*_grid{U,V,W,T}_.nc     (all years of each member)
#     sbatch run_full.sbatch                   # members 1-10
#     sbatch --array=11-30 run_full.sbatch     # other members, when ready
# Before anything is run, full_times.jl checks that the U, V, W and T files
# of the member have the same regular records over the whole run (no
# missing file), and the job checks the free space for the output.
#
# Outputs, per member N (three digits):
#     work/mNNN/seed_full.toml, advect_full.toml, particles_po.nc, gpu_memory.log
#     work/mNNN/output/traj_po_mNNN.nc        (about 270 GB)
#     enoch_full.o<job>_<N>, enoch_full.e<job>_<N>
#
# Settings (environment variables, defaults below), e.g.
#     RATE=5000 sbatch --array=1 run_full.sbatch
# ENOCH_DIR (EnOCH repository) and ENOCH_PROJECT (Julia environment with
# CUDA, see examples/jeanzay_po/setup_cuda_env.sh) locate the code. Use EnOCH
# from commit 891d327 on (tracer sampling once per output step).
#
# Expected per member (estimate from jobs 147056 and 160977, not measured at
# this size): about 5 h, so qos_gpu-t3 (20 h) with a 12 h limit. EnOCH cannot
# resume an advection: a failed member is rerun from the start.
# Charged as 1 GPU (10 cores, no --exclusive) for the elapsed time of each task.
#SBATCH --job-name=enoch_full
#SBATCH --account=egi@v100
#SBATCH --array=1-10
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=10
#SBATCH --hint=nomultithread
#SBATCH --qos=qos_gpu-t3
#SBATCH --time=12:00:00
#SBATCH --output=enoch_full.o%A_%a
#SBATCH --error=enoch_full.e%A_%a

set -e
MEMBER=${SLURM_ARRAY_TASK_ID:-${MEMBER:-1}}
RELEASE_START=${RELEASE_START:-first}        # first release: first record (or first record at or after YYYY-MM-DD)
TAIL_DAYS=${TAIL_DAYS:-1096}                 # no release in the last 3 years of the files
TRACK_DAYS=${TRACK_DAYS:-1826}               # tracking of each particle (5 years, whole days)
RATE=${RATE:-10000}                          # particles per 30 days
DEVICE=${DEVICE:-cuda}                       # cpu for a local test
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
timed() {
    if /usr/bin/time -f "" true > /dev/null 2>&1; then
        /usr/bin/time -f "%e s elapsed, %M kB max resident" "$@"
    else
        "$@"
    fi
}
M3=$(printf "%03d" "$MEMBER")
RUN=work/m$M3                                # per member, always (not $WORK: Jean Zay defines it)

command -v nvidia-smi > /dev/null 2>&1 && \
    nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv
(cd "$ENOCH_DIR" && git log -1 --format="EnOCH commit %h (%cd)" 2>/dev/null) || true

# Times of the run and number of particles, from the files of the member
# (checks the four grids over the whole run).
read T0 T1 DURATION TRACK NPART < <($JULIA full_times.jl data "$M3" "$RELEASE_START" \
                                          "$TAIL_DAYS" "$TRACK_DAYS" "$RATE")
[ -n "$NPART" ] || { echo "full_times.jl failed (see the error file)"; exit 1; }
echo "member $M3: T0 = $T0 s, T1 = $T1 s, duration = $DURATION s, tracking = $TRACK s, $NPART particles"

mkdir -p "$RUN/output"
# Output: not in HOME (small quota), and enough free space for the whole file.
OUT_REAL=$(cd "$RUN/output" && pwd -P)
HOME_REAL=$(cd "$HOME" && pwd -P)
case "$OUT_REAL/" in
    "$HOME_REAL"/*) [ "${ALLOW_HOME:-0}" = 1 ] || { echo "output directory $OUT_REAL is in HOME: make work a link to SCRATCH (or ALLOW_HOME=1)"; exit 1; } ;;
esac
NEED_GB=$(( NPART * (TRACK_DAYS + 1) * 32 / 1000000000 + 1 ))   # time (8 B) + 6 float32 per observation
FREE_GB=$(df -Pk "$OUT_REAL" | awk 'NR == 2 {print int($4 / 1000000)}')
echo "output $OUT_REAL: about $NEED_GB GB needed, $FREE_GB GB free on the file system (the quota may be lower)"
[ "$FREE_GB" -ge "$NEED_GB" ] || { echo "not enough free space for the trajectory file"; exit 1; }

sed -e "s/@T0@/$T0/" -e "s/@T1@/$T1/" -e "s/@NPART@/$NPART/" -e "s|@WORK@|$RUN|" \
    seed_full.toml > "$RUN/seed_full.toml"
sed -e "s/@T0@/$T0/" -e "s/@DURATION@/$DURATION/" -e "s/@TRACK@/$TRACK/" \
    -e "s/@MEMBER@/$MEMBER/" -e "s/@DEVICE@/$DEVICE/" -e "s|@WORK@|$RUN|" \
    advect_full.toml > "$RUN/advect_full.toml"

date
timed $JULIA $ENOCH_DIR/bin/enoch.jl seed "$RUN/seed_full.toml"

# GPU memory used, sampled every 10 minutes during the advection.
MONITOR=""
if [ "$DEVICE" = cuda ] && command -v nvidia-smi > /dev/null 2>&1; then
    nvidia-smi --query-gpu=timestamp,memory.used --format=csv,noheader -l 600 > "$RUN/gpu_memory.log" &
    MONITOR=$!
fi
date
timed julia -t $THREADS $ENOCH_DIR/bin/enoch.jl advect "$RUN/advect_full.toml"
[ -n "$MONITOR" ] && kill $MONITOR
date
ls -l "$RUN/output/traj_po_m${M3}.nc"
if [ -f "$RUN/gpu_memory.log" ]; then
    echo "GPU memory used (max): $(awk -F', ' '{print $2}' "$RUN/gpu_memory.log" | sort -n | tail -1)"
fi
