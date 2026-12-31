#!/bin/bash
# python de SALOME (scipy) hors session
B=/home/delmasv/SALOME-9.15.0/BINARIES-CO7
export LD_LIBRARY_PATH=$B/Python/lib:$B/system_dep:$B/openblas/lib:$B/lapack/lib:${LD_LIBRARY_PATH:-}
exec $B/Python/bin/python3.9 "$@"
