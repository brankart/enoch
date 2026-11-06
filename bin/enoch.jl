#!/usr/bin/env julia
#
# EnOCH command line tool.
#   julia bin/enoch.jl help
# The project environment of this repository is always used.

Base.set_active_project(joinpath(@__DIR__, "..", "Project.toml"))

using Enoch

exit(Enoch.main(ARGS))
