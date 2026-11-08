#!/usr/bin/env julia
#
# EnOCH command line tool.
#   julia bin/enoch.jl help
# The project environment of this repository is used, unless ENOCH_PROJECT
# names another one (e.g. an environment with the GPU packages, see
# docs/src/gpu.md).

Base.set_active_project(get(ENV, "ENOCH_PROJECT", joinpath(@__DIR__, "..", "Project.toml")))

using Enoch

exit(Enoch.main(ARGS))
