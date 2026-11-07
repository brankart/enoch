#!/bin/bash
# Run by each Slurm task of advect_members.sbatch: advect the member at
# position SLURM_PROCID (0-based) of ENOCH_MEMBERS, with as many Julia
# threads as cores reserved for the task. Log: log_member_<M>.txt.
set -e
read -r -a members <<< "$ENOCH_MEMBERS"
m=${members[$SLURM_PROCID]}
[ -n "$m" ] || { echo "no member for task $SLURM_PROCID" >&2; exit 1; }
exec julia -t "${SLURM_CPUS_PER_TASK:-1}" "$ENOCH_DIR/bin/enoch.jl" \
     advect "$ENOCH_CONFIG" --member "$m" > "log_member_${m}.txt" 2>&1
