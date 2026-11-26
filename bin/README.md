# Command-line program

`enoch.jl` is the EnOCH command-line program:

```sh
julia bin/enoch.jl help              # list of commands
julia bin/enoch.jl params seed       # commented parameter template (advect, connectivity, entropy, seed, vortex, vortex_check)
julia bin/enoch.jl seed seed.toml    # then: advect, connectivity, entropy
```

It uses the environment of this repository, unless `ENOCH_PROJECT` names
another one, e.g. an environment with the GPU packages
(`docs/src/gpu.md`). Run Julia with `-t N` for N threads.
