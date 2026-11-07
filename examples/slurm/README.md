# Example: one process per ensemble member with Slurm

`advect_members.sbatch` starts one task per member with `srun`. Each task
runs `enoch advect <config> --member M` with `julia -t <cpus-per-task>`
(`member_task.sh`) and writes its log to `log_member_<M>.txt`; the
trajectory files of each member are separate (see
[docs/src/running.md](../../docs/src/running.md)).

1. Seed once (`julia bin/enoch.jl seed seed.toml`).
2. Edit the `#SBATCH` lines (account, partition or constraint, time) and
   `ENOCH_DIR`, `ENOCH_CONFIG`, `ENOCH_MEMBERS`; `--ntasks` must equal the
   number of members.
3. Submit from the directory of the configuration:
   `sbatch /path/to/enoch/examples/slurm/advect_members.sbatch`.

Several cores per member: increase `--cpus-per-task`; each member then
runs with that many Julia threads (useful only with many particles per
member, see "Threads" in docs/src/running.md). Memory: each task holds the
velocity window of its member (about 3.3 GB for the CROCO SWIO example);
check that `--ntasks` per node × this fits in the node memory, or spread
the tasks over more nodes (`--nodes`, `--ntasks-per-node`).
