#!/bin/bash
# suite : couche 1e-6 x47 deja faite (bl_relayer.py BLEND=2 : 2 premieres mailles d origine raccordees a la normale de peau) -> mmg -> fusion -> cgns -> controle
set -u
B=/run/media/delmasv/scratch/Codes/subfv; N=$B/maillages_ns/1e-6_h1/PREX; G=~/gmsh-4.15.2-Linux64/bin/gmsh
ev(){ echo "$(date +%H:%M:%S) $*" >> $N/events.log; }
ev "suite avec le volume optimise par gmsh (0 tetra de qualite <= 0, 33 sous 1e-3)"
$B/maillages_ns/scripts/build_quad.sh $N prex_tet $B/prex_local/adapt_pg/it5 -0.4 0.2 0.3 -1.0 -0.2 > $N/build.out 2>&1 || { ev "build_quad echoue"; exit 1; }
cd $N && $G -0 prex_tet.msh -format cgns -o prex_tet.cgns > cgns.log 2>&1 && ev "cgns : $(ls -la prex_tet.cgns | awk '{print $5}') octets, md5 $(md5sum prex_tet.cgns | cut -c1-8)" || { ev "cgns echoue"; exit 1; }
nice python3 $B/maillages_ns/scripts/subfv_subvol_check.py prex_tet.msh subvol_bad.txt > subvol.log 2>&1; ev "volumes de coin : $(tr '\n' ' ' < subvol.log | cut -c1-500)"
ev FIN_CHAINE
