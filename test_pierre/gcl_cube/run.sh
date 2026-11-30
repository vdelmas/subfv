#!/bin/bash
# GCL test on the unit cube made of a single hexahedron.
# Usage: bash run.sh   (n_steps and n_write are set in input_data.f)
set -e
cd "$(dirname "$0")"
BIN=../../build/subfvpierre

gmsh -3 cube_gcl.geo -o cube_gcl.msh > gmsh.log
mpirun -np 1 $BIN input_data.f | tee log.txt
