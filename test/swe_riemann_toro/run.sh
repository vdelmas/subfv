#!/bin/bash
# Toro (2001) 1D Riemann tests 1-5, plus 6-7 (bore over a 1e-4 / 1e-3 layer): subfvswe vs exact.
# usage: run.sh TEST(1..7) MESH(quad|tri) [TOL]
set -e
T=$1; MESH=$2; TOL=${3:-1}
NPROC=${NPROCS:-4}
#        x0  hL   uL    hR   uR   tmax
case $T in
  1) P="10  1.0  2.5   0.1  0.0  7.0" ;;
  2) P="25  1.0 -5.0   1.0  5.0  2.5" ;;
  3) P="20  1.0  0.0   0.0  0.0  4.0" ;;
  4) P="30  0.0  0.0   1.0  0.0  4.0" ;;
  5) P="25  0.1 -3.0   0.1  3.0  5.0" ;;
  6) P="20  1.0  0.0   1e-4 0.0  4.0" ;;
  7) P="20  1.0  0.0   1e-3 0.0  4.0" ;;
esac
set -- $P
X0=$1; HL=$2; UL=$3; HR=$4; UR=$5; TMAX=$6
OUT=outputs/test${T}_$MESH
# O2=1: second order (SSP-RK2, CFL 0.45)
if [ "${O2:-0}" = 1 ]; then SO=.true.; CFL=0.45; OUT=${OUT}_o2; else SO=.false.; CFL=0.9; fi
mkdir -p $OUT && cd $OUT
rm -f swe_final_*.dat *swe_*.vtu swe_*.pvtu
Q=$([ "$MESH" = quad ] && echo 1 || echo 0)
gmsh -2 ../../channel.geo -setnumber quad $Q -format cgns -o channel.cgns > gmsh.log
cat > input_data.f <<EOI
&INPUT_PARAM
  meshfile='channel.cgns'
  n_bc=3, bc_name='left','right','wall', bc_type='transmissive','transmissive','wall'
  g=9.8, tmax=$TMAX, n_output=4
  init='riemann_x', x0=$X0, h_l=$HL, u_l=$UL, h_r=$HR, u_r=$UR
  prefix='swe', second_order=$SO, cfl=$CFL
  /
EOI
mpirun ${MPIRUN_FLAGS} -np $NPROC ../../../../build/subfvswe > log.txt
grep "\[swe\]" log.txt
# positivity by construction: no negative depth, ever (no wet/dry threshold)
grep -q "negative depths 0$" log.txt || { echo "FAILED: negative depths"; exit 1; }
python3 ../../exact_swe.py $HL $UL $HR $UR $X0 $TMAX 9.8 swe profile | tee err.txt
python3 -c "import sys; e=float(open('err.txt').read().split('=')[1].split()[0]); sys.exit(0 if e < $TOL else 1)"
echo "PASSED"
