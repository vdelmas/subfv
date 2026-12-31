# etape finale : couche de prismes fixe + tetras adaptes a la metrique de it$1 (2 passes mmg3d -nosurf), puis NS sur Curta
set -u
IT=$1; A=/run/media/delmasv/scratch/Codes/subfv/subfv/test/ard; D0=/run/media/delmasv/scratch/Codes/subfv/ard_skinad; S=$D0/spy.sh
C=vdelmas@curta.mcia.fr; P=/scratch/vdelmas/ard_skinad; D=$D0/final; mkdir -p $D; cd $D
scp -q $C:$P/runs/it$IT/sol_it$IT.npz sol.npz || { echo "npz manquant"; exit 1; }
env VARS=T AMAX=100 H_CHOC=${H_ANI:-0.02} python3 $A/make_metric.py sol.npz src ${NCOMP:-30000} > metric.log 2>&1 || { cat metric.log; exit 1; }
cp $D0/bl/base.mesh pass0.mesh
for k in 1 2; do
  $S $D0/bl/metric_interp.py src.mesh src.sol pass$((k-1)).mesh in$k > interp$k.log 2>&1 && \
  ~/.local/bin/mmg3d_O3 in$k.mesh -sol in$k.sol -out pass$k.mesh -hgrad 1.3 -nosurf -v 5 > mmg$k.log 2>&1 || { echo "passe $k echouee"; tail -3 interp$k.log mmg$k.log; exit 1; }
  echo "passe $k : $(head -1 interp$k.log) ; $(grep -a 'NUMBER OF TETRAHEDRA' mmg$k.log | tail -1)"
done
$S $D0/bl/merge_layer.py $D0/bl/bl_layer.npz pass2.mesh ard_v2.msh > merge.log 2>&1 || { cat merge.log; exit 1; }
cat merge.log
~/gmsh-4.15.2-Linux64/bin/gmsh -0 ard_v2.msh -format msh41 -o ard_tet.msh > /dev/null 2>&1 || { echo "gmsh msh41 echoue"; exit 1; }
rm -f in?.mesh in?.sol pass0.mesh pass1.mesh pass1.sol pass2.sol src.mesh src.sol sol.npz
ssh $C mkdir -p $P/maillage/final $P/runs/NS_final
scp -q ard_tet.msh $C:$P/maillage/final/
[ "$(md5sum ard_tet.msh|cut -d' ' -f1)" = "$(ssh $C md5sum $P/maillage/final/ard_tet.msh|cut -d' ' -f1)" ] || { echo "md5 different"; exit 1; }
ssh $C "cd $P/runs/NS_final && sbatch -J ns_skinad --export=ALL,R=$P/runs/NS_final,SRC=$P/runs/it$IT,MSH=$P/maillage/final/ard_tet.msh,CFL=1e5,NIT=${NIT:-20000},B=$P/bin/subfvns_1f5b638,OB=1,INP=/scratch/vdelmas/ard/inputs/ARD_NS_multi_point_iso.f /scratch/vdelmas/ard/ns_from.sbatch"
