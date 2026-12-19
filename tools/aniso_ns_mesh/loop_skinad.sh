# usage : loop.sh <it debut> <it fin>   (NCOMP, NITER en variables)
# aniso peau fixe : npz it-1 -> make_metric (T) -> mmg3d -nosurf -> msh -> Euler multi_point_iso sur Curta
set -u
A=/run/media/delmasv/scratch/Codes/subfv/subfv/test/ard; D0=/run/media/delmasv/scratch/Codes/subfv/ard_skinad
C=vdelmas@curta.mcia.fr; P=/scratch/vdelmas/ard_skinad
for IT in $(seq $1 $2); do
  PR=$((IT-1)); D=$D0/it$IT; mkdir -p $D; cd $D
  scp -q $C:$P/runs/it$PR/sol_it$PR.npz sol.npz 2>/dev/null || { echo "it$IT: npz manquant"; exit 1; }
  env VARS=T AMAX=100 H_CHOC=${H_ANI:-0.02} python3 $A/make_metric.py sol.npz in ${NCOMP:-20000} > metric.log 2>&1 && \
  ~/.local/bin/mmg3d_O3 in.mesh -sol in.sol -out out.mesh -hgrad 1.3 -nosurf -v 5 > mmg.log 2>&1 && \
  python3 $A/mesh_to_msh.py out.mesh ard_tet.msh > convert.log 2>&1 || { echo "it$IT: build echoue"; tail -3 metric.log mmg.log convert.log; exit 1; }
  rm -f in.mesh in.sol out.sol sol.npz ard_tet.msh.*.msh
  echo "== it$IT $(date +%H:%M)"; head -2 metric.log | cut -c1-140; head -2 convert.log | cut -c1-140
  ssh $C mkdir -p $P/maillage/it$IT 2>/dev/null; scp -q ard_tet.msh $C:$P/maillage/it$IT/ 2>/dev/null
  [ "$(md5sum ard_tet.msh|cut -d' ' -f1)" = "$(ssh $C md5sum $P/maillage/it$IT/ard_tet.msh 2>/dev/null|cut -d' ' -f1)" ] || { echo "md5 different"; exit 1; }
  J=$(ssh $C "cd $P && sbatch --export=ALL,IT=$IT,NITER=${NITER:-2500} -J skin_it$IT run_iter.sbatch" 2>/dev/null | awk '{print $NF}')
  echo "job $J"
  while ssh $C squeue -h -j $J 2>/dev/null | grep -q .; do sleep 60; done
  ssh $C "sacct -j $J -X -n -o State,Elapsed; cd $P/runs/it$IT; awk '\$1%500==0{printf \"%s %.3g;\",\$1,\$3}' residual.dat; echo; echo nan=\$(grep -aci nan log.txt); cat export.log; ls sol_*.npz" 2>/dev/null
  ssh $C "test -f $P/runs/it$IT/sol_it$IT.npz" 2>/dev/null || { echo "it$IT: pas de solution"; exit 1; }
done
echo "BOUCLE DONE"
