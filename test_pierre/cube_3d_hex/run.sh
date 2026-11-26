#!/bin/bash
# Usage: bash run.sh [n] ; NPROCS=4 bash run.sh 20 to run on 4 MPI ranks
set -e
cd "$(dirname "$0")"
N=${1:-10}
NPROC=${NPROCS:-1}
BIN=../../build/subfvpierre

gmsh -3 cube_hex.geo -setnumber n $N -o cube_hex.msh > gmsh.log
if [ "$NPROC" -gt 1 ]; then
  subfv-gmsh cube_hex.msh -part $NPROC -part_split -part_ghosts -format msh4 -o cube_hex.msh > part.log
fi
mpirun -np $NPROC $BIN input_data.f | tee log.txt
