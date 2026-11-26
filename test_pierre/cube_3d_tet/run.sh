#!/bin/bash
# Usage: bash run.sh [ls] ; NPROCS=4 bash run.sh 0.05 to run on 4 MPI ranks
set -e
cd "$(dirname "$0")"
LS=${1:-0.1}
NPROC=${NPROCS:-1}
BIN=../../build/subfvpierre

gmsh -3 cube_tet.geo -setnumber ls $LS -o cube_tet.msh > gmsh.log
if [ "$NPROC" -gt 1 ]; then
  subfv-gmsh cube_tet.msh -part $NPROC -part_split -part_ghosts -format msh4 -o cube_tet.msh > part.log
fi
mpirun -np $NPROC $BIN input_data.f | tee log.txt
