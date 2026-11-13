#!/bin/bash
# EnOCH, first test on Jean Zay (one V100 GPU): Po release, NEMO MED12
# Adriatic extraction, member 001, 30 days, cgrid_flux + Kv from the model.
# The same advection runs twice: on the CPU cores of the task (reference) and
# on the GPU; compare_po.jl then compares the two trajectory files.
#
# Submit from the run directory, which holds `data/` (extracted files):
#     data/mesh_mask_MED12_adriatic.nc
#     data/001ENS04_5d_*_grid{U,V,W}_.nc
#     sbatch $HOME/github/enoch/examples/jeanzay_po/run_po_test.sbatch
# Before the first submission, install the GPU environment (setup_cuda_env.sh).
#
# Slurm options for the V100 partition: to check with the IDRIS documentation
# (account suffix @v100, one GPU = 10 cores of a 4-GPU node, dev QoS ≤ 2 h).
#SBATCH --job-name=enoch_po
#SBATCH --account=egi@v100
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=10
#SBATCH --hint=nomultithread
#SBATCH --qos=qos_gpu-dev
##SBATCH -C v100-32g
#SBATCH --time=00:30:00
#SBATCH --output=enoch_po.o%j
#SBATCH --error=enoch_po.e%j

set -e
module purge
module load julia/1.12.5 cuda/12.6.3            # same CUDA module as setup_cuda_env.sh
export JULIA_DEPOT_PATH=$HOME/.julia            # the depot used by setup_cuda_env.sh

ENOCH_DIR=$HOME/github/enoch
EXAMPLE=$ENOCH_DIR/examples/jeanzay_po
export ENOCH_PROJECT=$ENOCH_DIR/envs/cuda       # EnOCH + CUDA, KernelAbstractions, Adapt
JULIA="julia --project=$ENOCH_PROJECT"
# One interactive thread reads the next records in the background.
THREADS="$((SLURM_CPUS_PER_TASK - 1)),1"

nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv
$JULIA -e 'using CUDA; CUDA.versioninfo()'

# Start time = first record (centre of the first 5-day mean) of member 001.
mkdir -p work
U1=$(ls data/001ENS04_5d_*_gridU_.nc | head -1)
T0=$($JULIA -e 'using NCDatasets; NCDataset(ds -> print(ds["time_counter"].var[1]), ARGS[1])' "$U1")
echo "first record of $U1: $T0 s"
sed "s/@T0@/$T0/" $EXAMPLE/seed_po.toml > work/seed_po.toml
for device in cpu cuda; do
    sed -e "s/@T0@/$T0/" -e "s/@DEVICE@/$device/g" $EXAMPLE/advect_po.toml > work/advect_po_$device.toml
done

date
$JULIA $ENOCH_DIR/bin/enoch.jl seed work/seed_po.toml
# GPU first: a failure of the CUDA kernels shows up within minutes.
for device in cuda cpu; do
    date
    /usr/bin/time -f "%e s elapsed, %M kB max resident" \
        julia -t $THREADS $ENOCH_DIR/bin/enoch.jl advect work/advect_po_$device.toml
done
date
$JULIA $EXAMPLE/compare_po.jl work/cpu/traj_po_m001.nc work/cuda/traj_po_m001.nc
ls -l work/*/traj_po_m001.nc
