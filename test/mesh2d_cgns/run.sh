#!/bin/bash
# Native 2D CGNS: read + ParMETIS + ghosts + 2D geometry checks on 1 and NPROC ranks,
# then the global sums (area, bathymetry, boundary lengths per tag) must agree.
set -e
CASE=$1
NPROC=${NPROCS:-3}
OUT=outputs/$CASE
mkdir -p $OUT
cd $OUT
case $CASE in
  island_tri)  gmsh -2 ../../island.geo -format cgns -o mesh.cgns > gmsh.log ;;
  island_quad) gmsh -2 ../../island.geo -setnumber quad 1 -format cgns -o mesh.cgns > gmsh.log ;;
  bathy_tri)   gmsh -2 ../../bathy.geo -format cgns -o mesh.cgns > gmsh.log ;;
esac
BCS="wall inlet outlet island"
for n in 1 $NPROC; do
  mpirun ${MPIRUN_FLAGS} -np $n ../../../../build/subfvmesh2dtest mesh.cgns mesh2d_np$n $BCS > log_np$n.txt
  grep -q "\[mesh2d\] OK" log_np$n.txt || { cat log_np$n.txt; echo "FAILED on $n rank(s)"; exit 1; }
done
python3 - log_np1.txt log_np$NPROC.txt <<'PY'
import re, sys
def sums(f):
    d = {}
    for l in open(f):
        m = re.match(r"\s+(total area|int z_b dA \(cells\)|owned cells)\s+(\S+)", l)
        if m: d[m.group(1)] = float(m.group(2))
        m = re.match(r"\s+boundary tag\s+(\d+).*edges\s+(\d+)\s+length\s+(\S+)", l)
        if m: d["tag" + m.group(1)] = (int(m.group(2)), float(m.group(3)))
    return d
a, b = sums(sys.argv[1]), sums(sys.argv[2])
assert a.keys() == b.keys() and len(a) > 3, (a, b)
for k in a:
    x, y = a[k], b[k]
    if isinstance(x, tuple):
        assert x[0] == y[0] and abs(x[1] - y[1]) <= 1e-12 * max(abs(x[1]), 1.0), (k, x, y)
    else:
        assert abs(x - y) <= 1e-12 * max(abs(x), 1.0), (k, x, y)
print("1 vs N ranks: identical sums", a)
PY
echo "PASSED"
