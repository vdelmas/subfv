#!/bin/bash
# 5 boucles d adaptation aniso, Euler gaz parfait, double ellipsoide local 12 rangs (tailles ARD x 0,077 ; copie de prex_local/adapt_pg)
D=/run/media/delmasv/scratch/Codes/subfv/dellip_local/adapt_pg; DE=/run/media/delmasv/scratch/Codes/subfv/ard_local_ns/adapt_eq; T=/run/media/delmasv/scratch/Codes/subfv/subfv/test/ard
B=/run/media/delmasv/scratch/Codes/subfv/ard_local_ns/bin/subfvns_eos_prism_830fa41
PY=/run/media/delmasv/scratch/Codes/subfv/proj_wobl_wbl/venv/bin/python3
SG=/run/media/delmasv/scratch/Codes/subfv/subfv/tools/subfv-gmsh/subfv-gmsh
NITER=${NITER:-1000}; NCOMP=${NCOMP:-4000}; START=${START:-7}; END=${END:-10}; SKIPSTART=${SKIPSTART:-1}; H_CHOC=${H_CHOC:-0.02}; P_NORM=${P_NORM:-1}; VARS=${VARS:-tempv}; H_WALL=${H_WALL:-0.1}; WALLMMG=${WALLMMG:-"0.015 0.1 0.01"}
ulimit -s unlimited; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t00=$(date +%s)
for it in $(seq $START $END); do
  cd $D/it$it || exit 1; t0=$(date +%s)
  if [ $it -eq $START ] && [ $SKIPSTART -eq 1 ]; then echo "it$it : calcul deja fait, reutilise"; t1=$t0; else
  rm -f de_tet_*.msh *output* *coeffs* log.txt residual.dat
  sed "s/NITER_X/$NITER/" $D/input.template > input_data.f; md5sum $B > bin.md5
  $SG de_tet.msh -part 12 -part_split -part_ghosts -format msh4 -o de_tet.msh > part.log 2>&1
  mpirun --bind-to none -np 12 -x OPENBLAS_NUM_THREADS -x OMP_NUM_THREADS $B input_data.f > log.txt 2>&1; rc=$?
  t1=$(date +%s); nt=$(grep -a -A1 '\$Elements' de_tet.msh | tail -1 | awk '{print $NF}')
  echo "it$it : rc=$rc elements=$nt calcul $((t1-t0)) s ; nan=$(grep -aci nan log.txt) omega=$(grep -ac '\[omega\]' log.txt) res $(head -1 residual.dat | awk '{printf "%.3g",$3}') -> $(tail -1 residual.dat | awk '{printf "%.3g",$3}')"
  [ $rc -ne 0 ] && { tail -5 log.txt; exit 1; }
  fi
  [ $it -eq $END ] && break
  VL=(x tempv tempv logrho,logp logrho,logp logrho,logp); PL=(x 1 1 2 2 2); VARS=${VL[$((it+1))]}; P_NORM=${PL[$((it+1))]}
  NL=(0 5000 10000 40000 80000 80000); HL=(0 0.00154 0.00115 0.00054 0.00038 0.00038); NCOMP=${NL[$((it+1))]}; H_CHOC=${HL[$((it+1))]}
  WL=(0 0.0077 0.0038 0.0027 0.0027 0.0027); ML=(0 "0.00115 0.0077 0.00077" "0.00058 0.0038 0.00038" "0.00041 0.0027 0.00027" "0.00041 0.0027 0.00027" "0.00041 0.0027 0.00027"); H_WALL=${WL[$((it+1))]}; WALLMMG=${ML[$((it+1))]}
  N=$D/it$((it+1)); mkdir -p $N
  $PY $DE/export_mach.py output_-1.pvtu sol.npz > export.log 2>&1 || { cat export.log; exit 1; }
  (cd $N && P_NORM=$P_NORM VARS=$VARS H_CHOC=$H_CHOC H_WALL=$H_WALL $PY $D/make_metric_log_de.py $D/it$it/sol.npz in $NCOMP > metric.log 2>&1 && printf "Parameters\n3\n1 Triangle 0.004 0.05 0.015\n2 Triangle $WALLMMG\n3 Triangle 0.004 0.05 0.015\n" > in.mmg3d \
     && mmg3d_O3 in.mesh -sol in.sol -out out.mesh > mmg.log 2>&1 && $PY /run/media/delmasv/scratch/Codes/subfv/dellip/mesh_to_msh.py out.mesh de_tet.msh > convert.log 2>&1) || { echo "adaptation it$((it+1)) echouee"; tail -5 $N/*.log; exit 1; }
  echo "   -> it$((it+1)) : $(grep -a 'NUMBER OF TETRAHEDRA' $N/mmg.log | tail -1 | awk '{print $NF}') tetras, maillage $(( $(date +%s) - t1 )) s ; $(tail -1 $N/metric.log)"
done
echo "total $(( $(date +%s) - t00 )) s"
