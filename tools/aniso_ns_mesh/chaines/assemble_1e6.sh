#!/bin/bash
# maillages NS 1re maille 1e-6 (DE 7.7e-8) : couches redecoupees + tetras aniso deja construits (pass3 des maillages 2e-6), controle, partitions 12 et 32
set -u
B=/run/media/delmasv/scratch/Codes/subfv; M=$B/maillages_ns; R=$M/1e-6; PYQ=$B/skin_quad/venv/bin/python; SG=$B/subfv/tools/subfv-gmsh/subfv-gmsh; G=~/gmsh-4.15.2-Linux64/bin/gmsh
ev(){ echo "$(date +%H:%M:%S) $*" >> $R/events.log; }
qual(){ $PYQ - $1 2>&1 <<'PE' | grep -v frozen | tr '\n' ' '
import sys, gmsh
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.open(sys.argv[1])
print("groupes", [gmsh.model.getPhysicalName(d, t) for d, t in gmsh.model.getPhysicalGroups()])
for t, nm in ((5, "hexa"), (6, "prisme"), (7, "pyramide"), (4, "tetra")):
    el, _ = gmsh.model.mesh.getElementsByType(t)
    if len(el): q = gmsh.model.mesh.getElementQualities(el, "minDetJac"); print("%s %d : minDetJac<=0 : %d" % (nm, len(el), (q <= 0).sum()))
PE
}
part(){ for np in 12 32; do mkdir -p part$np; (cd part$np && cp ../$1.msh . && $SG $1.msh -part $np -part_split -part_ghosts -format msh4 -o $1.msh > part.log 2>&1); done; ev "$2 partitions : $(ls part12/$1_*.msh | wc -l) et $(ls part32/$1_*.msh | wc -l)"; }
cd $R/ARD && $B/ard_skinad/spy.sh $B/ard_skinad/bl/merge_layer.py bl1e6.npz $B/ard_local_ns/ns_it5bl_pg/pass3.mesh ard_v2.msh > merge.log 2>&1 && $G -0 ard_v2.msh -format msh41 -o ard_tet.msh > gmsh.log 2>&1 && ev "ARD merge : $(tail -1 merge.log)" && ev "ARD qualite : $(qual ard_tet.msh)" && part ard_tet ARD || ev "ARD echoue"
cd $R/PREX && cp $M/PREX/pyr.npz . && $PYQ $M/scripts/vol_build.py merge bl.npz pyr.npz $M/PREX/pass3.mesh v2.msh > merge.log 2>&1 && $G -0 v2.msh -format msh41 -o prex_tet.msh > gmsh.log 2>&1 && ev "PREX merge : $(grep -v frozen merge.log | tail -1)" && ev "PREX qualite : $(qual prex_tet.msh)" && part prex_tet PREX || ev "PREX echoue"
cd $R/DE && cp $M/DE/pyr.npz . && OPEN_X=0.0571 $PYQ $M/scripts/vol_build.py merge bl.npz pyr.npz $M/DE/pass3.mesh v2.msh > merge.log 2>&1 && $G -0 v2.msh -format msh41 -o de_tet.msh > gmsh.log 2>&1 && ev "DE merge : $(grep -v frozen merge.log | tail -1)" && ev "DE qualite : $(qual de_tet.msh)" && part de_tet DE || ev "DE echoue"
ev FIN
