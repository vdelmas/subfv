#!/bin/bash
# PRE-X peau 0,5 mm aux aretes arriere + charnieres 1 mm (gradient 0,05), couche 38 x 1e-5 normales lissees (~5 cm) -> volume -> couche 1e-6 x47 -> mmg -> cgns -> controle
set -u
B=/run/media/delmasv/scratch/Codes/subfv; Q=$B/quadskin_ns; P=$Q/prexH1L; N=$B/maillages_ns/1e-6_h1/PREX; PY=$B/skin_quad/venv/bin/python; G=~/gmsh-4.15.2-Linux64/bin/gmsh
mkdir -p $P; ev(){ echo "$(date +%H:%M:%S) $*" >> $N/events.log; }
ev DEBUT
cd $Q && SLOPE=1 MODE=lisse nice $PY bl_gen_cad.py $B/skin_quad/prex_q8r05h1.msh $B/subfv/test/prex/PREX_salome.brep 0.001 1e-5 1.2 38 $P/bl.npz > $P/bl_gen.log 2>&1 || { ev "couche echouee"; exit 1; }
ev "couche : $(grep -v frozen $P/bl_gen.log | grep 'epaisseur :' | tail -1)"
nice $PY vol_build.py surf $P/bl.npz $B/subfv/test/prex_aniso/maillage/PREX_aniso_wbl/it3/prex_tet.msh $P/surf.msh $P/pyr.npz $P/bl2.npz > $P/surf.log 2>&1 || { ev "surf echoue : $(tail -2 $P/surf.log | tr '\n' ' ')"; exit 1; }
ev "dessus : $(grep -v frozen $P/surf.log | grep 'dessus :' | tail -1)"
cd $P && sed "s|DefineConstant\[ SURF = \"top_surf.msh\" \];|DefineConstant[ SURF = \"$P/surf.msh\" ];|" $Q/prexCADS1/vt.geo > vt.geo && nice timeout 10800 $G vt.geo -3 -nt 1 -o vol.msh > gmsh_t1.log 2>&1 || { ev "volume gmsh echoue : $(grep -a -i error gmsh_t1.log | tail -2 | tr '\n' ' ')"; exit 1; }
ev "volume : $(grep -a 'nodes.*elements' gmsh_t1.log | tail -1)"
nice $PY $Q/bl_relayer.py $P/bl2.npz $N/bl.npz 46 1e-6 > $N/relayer.log 2>&1 || { ev "relayer echoue : $(tail -2 $N/relayer.log | tr '\n' ' ')"; exit 1; }
ev "couche 1e-6 : $(grep -v frozen $N/relayer.log | tail -2 | tr '\n' ' ')"
cp $P/vol.msh $P/pyr.npz $N/
$B/maillages_ns/scripts/build_quad.sh $N prex_tet $B/prex_local/adapt_pg/it5 -0.4 0.2 0.3 -1.0 -0.2 > $N/build.out 2>&1 || { ev "build_quad echoue"; exit 1; }
cd $N && $G -0 prex_tet.msh -format cgns -o prex_tet.cgns > cgns.log 2>&1 && ev "cgns : $(ls -la prex_tet.cgns | awk '{print $5}') octets, md5 $(md5sum prex_tet.cgns | cut -c1-8)" || { ev "cgns echoue"; exit 1; }
nice python3 $B/maillages_ns/scripts/subfv_subvol_check.py prex_tet.msh subvol_bad.txt > subvol.log 2>&1; ev "volumes de coin : $(grep -c 'sous-vol<=0      0' subvol.log)/4 types sans volume de coin <= 0 ; $(tr '\n' ' ' < subvol.log | cut -c1-400)"
ev FIN_CHAINE
