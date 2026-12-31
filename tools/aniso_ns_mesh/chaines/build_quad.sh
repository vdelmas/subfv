#!/bin/bash
# maillage NS hybride peau quad : couche (bl.npz) + pyramides + tetras adaptes a la metrique d une it5 Euler, mmg3d -nosurf -hgradreq -1
# usage : build_quad.sh <dossier cas> <prefixe msh> <it5 Euler (in.mesh/in.sol)> <boite etirement xmin xmax ymax zmin zmax>   (vol.msh et pyr.npz deja dans le dossier)
set -u
B=/run/media/delmasv/scratch/Codes/subfv; S=$B/maillages_ns/scripts; C=$1; X=$2; SRC=$3; shift 3; BOX="$*"
cd $C; PYQ=$B/skin_quad/venv/bin/python; PY=$B/proj_wobl_wbl/venv/bin/python; ev(){ echo "$(date +%H:%M:%S) $*" >> $C/events.log; }
$PYQ $S/vol_build.py base vol.msh pass0.mesh > base.log 2>&1 || { ev "base echoue"; exit 1; }
ev "base : $(grep -a -A1 '^Tetrahedra' pass0.mesh | tail -1) tetras"
for k in 1 2 3; do
  $PY $S/metric_interp_lin.py $SRC/in.mesh $SRC/in.sol pass$((k-1)).mesh in$k > interp$k.log 2>&1 || { ev "interp $k echoue"; exit 1; }
  mmg3d_O3 in$k.mesh -sol in$k.sol -hgrad 1.3 -hgradreq -1 -nosurf -out pass$k.mesh > mmg$k.log 2>&1 || { ev "mmg $k echoue"; tail -3 mmg$k.log >> events.log; exit 1; }
  ev "passe $k : $(tail -1 interp$k.log) ; tets $(grep -a -A1 '^Tetrahedra' pass$k.mesh | tail -1)"
done
ev "etirement it5 : $(python3 $B/subfv/tools/aniso_ns_mesh/stretch.py $SRC/out.mesh $BOX)"
ev "etirement pass3 : $(python3 $B/subfv/tools/aniso_ns_mesh/stretch.py pass3.mesh $BOX)"
$PYQ $S/vol_build.py merge bl.npz pyr.npz pass3.mesh v2.msh > merge.log 2>&1 || { ev "merge echoue"; tail -3 merge.log >> events.log; exit 1; }
ev "merge : $(grep -v frozen merge.log | tail -2 | tr '\n' ' ')"
~/gmsh-4.15.2-Linux64/bin/gmsh -0 v2.msh -format msh41 -o ${X}.msh > gmsh.log 2>&1 || { ev "gmsh echoue"; exit 1; }
$PYQ - ${X}.msh > qual.log 2>&1 <<'PE'
import sys, gmsh
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.open(sys.argv[1])
print("groupes", [gmsh.model.getPhysicalName(d, t) for d, t in gmsh.model.getPhysicalGroups()])
for t, nm in ((5, "hexa"), (6, "prisme"), (7, "pyramide"), (4, "tetra")):
    el, _ = gmsh.model.mesh.getElementsByType(t)
    if len(el): q = gmsh.model.mesh.getElementQualities(el, "minDetJac"); print("%s %d : minDetJac <= 0 : %d" % (nm, len(el), (q <= 0).sum()))
PE
ev "qualite : $(grep -v frozen qual.log | tr '\n' ' ')"
mkdir -p part12 && cp ${X}.msh part12/ && (cd part12 && $B/subfv/tools/subfv-gmsh/subfv-gmsh ${X}.msh -part 12 -part_split -part_ghosts -format msh4 -o ${X}.msh > part.log 2>&1) || { ev "partition echouee"; exit 1; }
ev "FIN : $(ls part12/${X}_*.msh | wc -l) partitions"
rm -f in?.mesh in?.sol pass0.mesh pass1.mesh pass2.mesh pass?.sol
