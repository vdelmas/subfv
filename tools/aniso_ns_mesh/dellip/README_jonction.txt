Peau du double ellipsoide raffinee a la jonction canopee/fuselage (19/12), a la maniere du maillage de juin.
Commande (depuis dellip/) :
  NT=1 JT=2e-6:1.2:5e-4:5e-4:1.3 ../skin_quad/venv/bin/python -u domain_skin_j.py body.brep 0.26 1e-4 0.3 1.5e-3 50 0.02 jonction/jt
  (NT=1 obligatoire : segfault gmsh a 4 threads avec le transfini)
JT = h0 : raison canopee : h_max canopee : pas le long de la jonction : raison fuselage (indicative, ajustee par arete)
- canopee avant (faces 12/19) et arriere (2/9) : transfini ; perpendiculairement a la jonction (et a l arete arriere 6/23) :
  2 um, raison 1,2 jusqu a 0,475 mm (31 etages), puis pas <= 0,5 mm ; 193 noeuds le long de la jonction (0,5 mm)
- fuselage (13/18, 3/8) : 1re rangee le long de la jonction et de l arete arriere coupee en 17 tranches depuis 2 um
  (raison 1,22-1,34 selon l arete) ; eventails et triangles de sortie touches redecoupes
- 89 560 quads + 8 triangles de paroi (actuel : 57 879) ; aucun quad retourne, angles 35-146 deg ; allongement max 254
Parametres de la peau actuelle retrouves : domain_skin.py body.brep 0.26 1e-4 0.3 1.5e-3 50 0.02
