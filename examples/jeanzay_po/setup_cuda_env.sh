#!/bin/bash
# Installs the GPU environment envs/cuda of EnOCH (EnOCH + CUDA,
# KernelAbstractions, Adapt), once, on a Jean Zay login node (it needs
# internet access to download the packages and the CUDA runtime).
#     sh $HOME/github/enoch/examples/jeanzay_po/setup_cuda_env.sh
set -e
module purge
module load julia/1.12.5
export JULIA_DEPOT_PATH=$WORK/julia_depot      # $HOME is small on Jean Zay
ENOCH_DIR=$HOME/github/enoch
cd $ENOCH_DIR
julia --project=envs/cuda -e 'using Pkg; Pkg.develop(path="."); Pkg.add(["CUDA", "KernelAbstractions", "Adapt", "NCDatasets"])'
# V100 = compute capability 7.0, no longer supported by CUDA 13: keep a CUDA
# 12 runtime (written to envs/cuda/LocalPreferences.toml).
julia --project=envs/cuda -e 'using CUDA; CUDA.set_runtime_version!(v"12.6")'
julia --project=envs/cuda -e 'using Pkg; Pkg.precompile(); using Enoch, CUDA, KernelAbstractions, Adapt'
# Check of the kernels on the CPU backend (no GPU needed): see README.md.
