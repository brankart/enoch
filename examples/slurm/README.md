# Example: all ensemble members in one Slurm launch

`advect_members.sbatch` starts N Slurm tasks with one `srun`; every task
runs the same command

    julia -t <threads> bin/enoch.jl advect advect.toml --distribute [--parts P]

and EnOCH shares the work among the tasks:

- **Work units:** the pairs (member, part), member-major: m1 p1, …, m1 pP,
  m2 p1, … The members are those of `[ensemble] members` (or `--member M`).
  With `--parts P` the particles of every member are split into P
  contiguous parts (default 1).
- **Distribution:** task k of N (k from `SLURM_PROCID` + 1, N from
  `SLURM_NTASKS`) runs units k, k + N, k + 2N, … in order (round robin).
  A task with no unit prints so and exits normally.
- **Results:** they do not depend on the number of tasks. Every unit writes
  its own trajectory file per label: `traj_<label>_m<member>.nc`, or
  `traj_<label>_m<member>_p<k>of<P>.nc` with parts (the visualization joins
  parts).
- **Outside Slurm:** `--task K/N` gives the task explicitly instead of
  `--distribute`.
- **Logs:** one file per task, `enoch_task_<task number from 0>.log`. The
  first line lists the units of the task.

## Usage

1. Seed once (`julia bin/enoch.jl seed seed.toml`).
2. Edit the `#SBATCH` lines (account, partition or constraint, time,
   `--nodes`, `--ntasks`, `--cpus-per-task`) and `ENOCH_DIR`, `CONFIG`,
   `PARTS`.
3. Submit from the directory of the configuration:
   `sbatch /path/to/enoch/examples/slurm/advect_members.sbatch`.

## Choosing tasks, parts and cores

- **Balanced runs:** make the number of units, members × `PARTS`, a
  multiple of `--ntasks`. Otherwise some tasks run one unit more than the
  others.
- **One task per member:** `--ntasks` = number of members, `PARTS=1`.
- **More cores than members:** either raise `--cpus-per-task` (threads of
  one process share one copy of the velocity fields) or use `PARTS > 1`
  (each part is a separate process that reads the fields again). Threads
  use less memory and less file reading; parts can span several nodes.
- **Several nodes:** raise `--nodes` (and `--ntasks`); Slurm places the
  tasks and every task finds its units from its rank. No MPI is needed.
- **Memory:** each task holds the velocity window of its member (about
  3.3 GB for the CROCO SWIO example, half with `[input] storage =
  "float32"`). Check that the tasks per node × this fits in the node memory.
- **Background reading:** with 2 cores or more per task, the script
  starts Julia with `-t c-1,1`: one interactive thread reads the next
  records while the others advect the particles (`[input] prefetch`,
  default true; see "Background reading" in docs/src/running.md).
- **Threads:** see "Choosing the number of threads" in
  [docs/src/running.md](../../docs/src/running.md). Never use more threads
  than `--cpus-per-task`.
