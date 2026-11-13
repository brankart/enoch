#!/bin/bash
# Installs the GPU environment envs/cuda of EnOCH (EnOCH + CUDA,
# KernelAbstractions, Adapt, NCDatasets), once, on a Jean Zay login node
# (internet access needed for the packages only).
#     sh $HOME/github/enoch/examples/jeanzay_po/setup_cuda_env.sh
# CUDA.jl uses the CUDA toolkit of the module (not a downloaded copy, ≈ 2-3 GB):
# the Julia depot then fits in $HOME (≈ 1 GB, to check with du -sh $HOME/.julia).
# V100 = compute capability 7.0, dropped by CUDA 13: keep a 12.x module, the
# same here and in run_po_test.sbatch.
set -e
module purge
module load julia/1.12.5 cuda/12.6.3
export JULIA_DEPOT_PATH=$HOME/.julia
ENOCH_DIR=$HOME/github/enoch
cd $ENOCH_DIR
# No precompilation before the CUDA preference is set (it would be done twice).
export JULIA_PKG_PRECOMPILE_AUTO=0
julia --project=envs/cuda -e 'using Pkg; Pkg.develop(path="."); Pkg.add(["CUDA", "KernelAbstractions", "Adapt", "NCDatasets"])'
# Use the toolkit of the module (written to envs/cuda/LocalPreferences.toml).
julia --project=envs/cuda -e 'using CUDA; CUDA.set_runtime_version!(local_toolkit = true)'
julia --project=envs/cuda -e 'using Pkg; Pkg.precompile(); using Enoch, CUDA, KernelAbstractions, Adapt'
julia -e 'using Pkg; Pkg.gc()'
du -sh $HOME/.julia
