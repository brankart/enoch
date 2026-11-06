#!/bin/sh
# Run the whole chain from this directory: sh run.sh
set -e
ENOCH="julia -t auto ../../bin/enoch.jl"
$ENOCH vortex vortex_member1.toml
$ENOCH vortex vortex_member2.toml
$ENOCH seed seed_A.toml
$ENOCH seed seed_B.toml
$ENOCH advect advect.toml
