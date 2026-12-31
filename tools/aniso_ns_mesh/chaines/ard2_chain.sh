#!/bin/bash
# ARD NS : couche de prismes 2x plus epaisse (1e-6, raison 1,198, 52 couches, 6,07 cm, fenetre aux aretes 0,12), meme chaine que ns_it5bl_pg/build.sh
set -u
B=/run/media/delmasv/scratch/Codes/subfv; D=$B/ard_local_ns/ns_it5bl_pg_x2; SRC=$B/ard_local_ns/adapt_pg/it5; cd $D
PYQ=$B/skin_quad/venv/bin/python; PY=$B/proj_wobl_wbl/venv/bin/python; G=~/gmsh-4.15.2-Linux64/bin/gmsh; ev(){ echo "$(date +%H:%M:%S) $*" >> $D/events.log; }
python3 top_surf.py blx2.npz $B/subfv/test/ard/maillage/ani_mp/it4/out.mesh top_surf.msh > top.log 2>&1 || { ev "top_surf echoue"; exit 1; }
$G -3 -nt 4 vol_top.geo -format mesh -o base.mesh > gbase.log 2>&1 || { ev "base echoue"; exit 1; }; ev "base : $(grep -a -A1 '^Tetrahedra' base.mesh | tail -1) tetras"
$PYQ carve.py $SRC/out.mesh base.mesh 0.05 carved.mesh > carve.log 2>&1 || { ev "carve echoue"; exit 1; }
ev "carve : $(grep -a 'assemblage' carve.log | tail -1)"; cp carved.mesh pass0.mesh
for k in 1 2 3; do
  $PY metric_interp_lin.py $SRC/in.mesh $SRC/in.sol pass$((k-1)).mesh in$k > interp$k.log 2>&1 || { ev "interp $k echoue"; exit 1; }
  printf "Parameters\n1\n1 Triangle 0.05 3.0 0.2\n" > in$k.mmg3d
  mmg3d_O3 in$k.mesh -sol in$k.sol -hgrad 1.3 -hgradreq -1 -out pass$k.mesh > mmg$k.log 2>&1 || { ev "mmg $k echoue"; exit 1; }
  ev "passe $k : $(cat interp$k.log | tail -1) ; tets $(grep -a -A1 '^Tetrahedra' pass$k.mesh | tail -1)"
done
ev "$(python3 $B/subfv/tools/aniso_ns_mesh/stretch.py pass3.mesh)"
$B/ard_skinad/spy.sh $B/ard_skinad/bl/merge_layer.py blx2.npz pass3.mesh ard_v2.msh > merge.log 2>&1 || { ev "merge echoue"; exit 1; }
ev "merge : $(tail -2 merge.log | tr '\n' ' ')"
$G -0 ard_v2.msh -format msh41 -o ard_tet.msh > gmsh.log 2>&1 || { ev "msh41 echoue"; exit 1; }
ev "qualite : $($PYQ - ard_tet.msh 2>&1 <<'PE' | grep -v frozen | tr '\n' ' '
import sys, gmsh
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.open(sys.argv[1])
print("groupes", [gmsh.model.getPhysicalName(d, t) for d, t in gmsh.model.getPhysicalGroups()])
for t, nm in ((6, "prisme"), (4, "tetra")):
    el, _ = gmsh.model.mesh.getElementsByType(t)
    if len(el): q = gmsh.model.mesh.getElementQualities(el, "minDetJac"); print("%s %d : minDetJac<=0 : %d" % (nm, len(el), (q <= 0).sum()))
PE
)"
python3 $B/maillages_ns/scripts/subfv_subvol_check.py ard_tet.msh > subvol.log 2>&1; ev "volumes de coin : $(tail -3 subvol.log | tr '\n' ' ')"
$G -0 ard_tet.msh -format cgns -o ard_tet.cgns > cgns.log 2>&1 && ev "cgns : $(ls -la ard_tet.cgns | awk '{print $5}') octets, md5 $(md5sum ard_tet.cgns | cut -c1-8)" || { ev "cgns echoue"; exit 1; }
ev FIN_CHAINE
