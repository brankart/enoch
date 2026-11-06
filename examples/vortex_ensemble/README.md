# Example: two-member vortex "ensemble"

Runs the whole chain on analytic fields: two members (the same Gaussian
vortex rotating counterclockwise and clockwise), two labels (Gaussian clouds
`A`, explicit points `B`), 20 days of RK4 advection, outputs every 6 hours,
particles tagged with the tracer `angdist` (angular distance to the vortex
centre, conserved along exact trajectories).

```sh
cd examples/vortex_ensemble
sh run.sh
```

Everything is written in `work/` (ignored by Git; delete it to rerun),
including figures (`map_A_sites.png`, `map_A_angdist.png`, `anim_A_m1.gif`)
when the Python environment of `visualization/` exists:
velocity files `work/member{1,2}/`, particle files `work/particles_{A,B}.nc`,
trajectories `work/output/traj_{A,B}_m{1,2}.nc` (CF trajectory layout).
Members can also be run separately, e.g.
`julia -t auto ../../bin/enoch.jl advect advect.toml --member 2`.
