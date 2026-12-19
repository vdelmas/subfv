# usage : build_ns.sh <sol.npz Euler> <NCOMP> : metrique (meme reglage que la boucle Euler) -> 2 passes metric_interp + mmg3d -nosurf sur vol.msh -> fusion couche + sortie -> ns/de_tet.msh
set -u
D=/run/media/delmasv/scratch/Codes/subfv/dellip; cd $D/ns; PY=$D/../skin_quad/venv/bin/python; MI=$D/../ard_skinad/bl/metric_interp.py; VB=$D/../quadskin_ns/vol_build.py
export OPEN_X=0.0571
env VARS=T AMAX=100 H_CHOC=${H_ANI:-1.5e-3} $PY $D/make_metric.py $1 src $2 > metric.log 2>&1 || { echo "metrique echouee"; tail -3 metric.log; exit 1; }
head -2 metric.log | cut -c1-160
$PY $VB base vol.msh pass0.mesh 2>&1 | grep -v frozen || exit 1
for k in 1 2; do
  $PY $MI src.mesh src.sol pass$((k-1)).mesh in$k > interp$k.log 2>&1 && \
  ~/.local/bin/mmg3d_O3 in$k.mesh -sol in$k.sol -out pass$k.mesh -hgrad 1.3 -nosurf -v 5 > mmg$k.log 2>&1 || { echo "passe $k echouee"; tail -3 interp$k.log mmg$k.log; exit 1; }
  echo "passe $k : $(head -1 interp$k.log | grep -v frozen) ; $(grep -a 'NUMBER OF TETRAHEDRA' mmg$k.log | tail -1)"
done
$PY $VB merge bl2.npz pyr.npz pass2.mesh v2.msh 2>&1 | grep -v frozen || exit 1
~/gmsh-4.15.2-Linux64/bin/gmsh -0 v2.msh -format msh41 -o de_tet.msh > /dev/null 2>&1 || { echo "gmsh msh41 echoue"; exit 1; }
$PY - de_tet.msh <<'PE' 2>&1 | grep -v frozen
import sys, gmsh, numpy as np
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.open(sys.argv[1])
print("groupes", [(d, t, gmsh.model.getPhysicalName(d, t)) for d, t in gmsh.model.getPhysicalGroups()])
for t, nm in ((5, "hexa"), (6, "prisme"), (7, "pyramide"), (4, "tetra")):
    el, _ = gmsh.model.mesh.getElementsByType(t)
    if len(el): q = gmsh.model.mesh.getElementQualities(el, "minDetJac"); print("%s %d : minDetJac <= 0 : %d" % (nm, len(el), (q <= 0).sum()))
PE
rm -f in?.mesh in?.sol pass0.mesh pass1.mesh pass1.sol pass2.sol
