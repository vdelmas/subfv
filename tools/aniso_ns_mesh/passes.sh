#!/bin/bash
# passes mmg3d -nosurf avec la metrique it5 interpolee lineairement ; usage : passes.sh <premiere passe> <derniere>
D=/run/media/delmasv/scratch/Codes/subfv/ard_local_ns; cd $D/ns_it5bl/${DIR:-mesh_lin}; PY=$D/../proj_wobl_wbl/venv/bin/python
SRC=$D/adapt_eq2/it5; [ -f pass0.mesh ] || cp $D/../ard_skinad/bl/base.mesh pass0.mesh
for k in $(seq $1 $2); do
  $PY metric_interp_lin.py $SRC/in.mesh $SRC/in.sol pass$((k-1)).mesh in$k > interp$k.log 2>&1 || { echo "interp $k echoue"; exit 1; }
  printf "Parameters\n1\n1 Triangle 0.05 3.0 0.2\n" > in$k.mmg3d
  mmg3d_O3 in$k.mesh -sol in$k.sol ${MMGOPT:--hgrad 1.3} -out pass$k.mesh > mmg$k.log 2>&1 || { echo "mmg $k echoue"; tail -5 mmg$k.log; exit 1; }
  echo "$(date +%T) passe $k : $(cat interp$k.log) ; tets $(/usr/bin/grep -a -A1 '^Tetrahedra' pass$k.mesh | tail -1)" >> events.log
done
