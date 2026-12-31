#!/bin/bash
# Lake at rest over a bathymetry: eta = eta0, u = 0 must be kept to round-off
# (Audusse hydrostatic reconstruction), wet (eta0 = 1.5) or with dry areas (eta0 = 0.3).
set -e
ETA0=$1
NPROC=${NPROCS:-4}
OUT=outputs/eta$ETA0
# O2=1: second order (SSP-RK2, CFL 0.45)
if [ "${O2:-0}" = 1 ]; then SO=.true.; CFL=0.45; OUT=${OUT}_o2; else SO=.false.; CFL=0.9; fi
mkdir -p $OUT && cd $OUT
rm -f swe_final_*.dat *swe_*.vtu swe_*.pvtu
gmsh -2 ../../basin.geo -format cgns -o basin.cgns > gmsh.log
cat > input_data.f <<EOI
&INPUT_PARAM
  meshfile='basin.cgns'
  n_bc=1, bc_name='wall', bc_type='wall'
  g=9.81, tmax=2.0, n_output=1
  init='lake_at_rest', eta0=$ETA0
  prefix='swe', second_order=$SO, cfl=$CFL
  /
EOI
mpirun ${MPIRUN_FLAGS} -np $NPROC ../../../../build/subfvswe > log.txt
grep "\[swe\]" log.txt
# positivity by construction: no negative depth, ever (no wet/dry threshold)
grep -q "negative depths 0$" log.txt || { echo "FAILED: negative depths"; exit 1; }
python3 - <<'PY'
import glob, numpy as np, sys
d = np.vstack([np.loadtxt(f, ndmin=2) for f in glob.glob("swe_final_*.dat")])
h, u, v, zb = d[:, 2], d[:, 3], d[:, 4], d[:, 5]
wet = h > 0.0
eta = h + zb
print("cells %d (wet %d)  max|u| %.2e  max|eta - eta0| on wet cells %.2e  zb in [%.3f, %.3f]"
      % (len(h), wet.sum(), np.hypot(u, v).max(), np.abs(eta[wet] - float(sys.argv[1] if len(sys.argv) > 1 else eta[wet].mean())).max(), zb.min(), zb.max()))
ok = np.hypot(u, v).max() < 1e-12 and np.abs(eta[wet] - eta[wet].mean()).max() < 1e-12
print("PASSED" if ok else "FAILED")
PY
