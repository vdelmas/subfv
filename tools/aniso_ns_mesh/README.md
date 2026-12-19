# Maillages NS hybrides adaptés anisotropes : ARD2, PRE-X2, double ellipsoïde

Point d'entrée pour régénérer les maillages NS utilisés sur Curta (`/scratch/vdelmas/ns_final/<cas>/mesh/`).
Rassemblé le 20/12/2026. Les scripts sont des **copies** des originaux (non modifiés, chemins d'origine dans le tableau en fin de fichier).
L'ancienne chaîne ARD (prismes 2e-6, 04/12), dont la peau de l'ARD2 dérive, est décrite dans `README_ard_v1.md`.
Chemins relatifs à `B=/run/media/delmasv/scratch/Codes/subfv`.

| cas (Curta) | maillage | mailles | md5 du .cgns | construit par |
|---|---|---|---|---|
| ARD2 | `ard_local_ns/ns_it5bl_pg_x2/ard_tet.cgns` | 4 870 803 (2 943 928 prismes, 1 926 875 tétras) | 349b3f2f | `chaines/ard2_chain.sh` |
| PREX2 | `maillages_ns/1e-6_h1/PREX/prex_tet.cgns` | 20 056 966 (7,71 M hexas, 8,81 M prismes, 164 041 pyramides, 3,37 M tétras) | 3f558f9e | `chaines/prex2_chain*.sh` + étapes à la main (voir PRE-X2) |
| DE | `maillages_ns/1e-6/DE/de_tet.cgns` | 4 805 697 (2,49 M hexas, 258 prismes, 57 879 pyramides, 2,26 M tétras) | c7d1c9f6 | `chaines/build_quad.sh` + `chaines/assemble_1e6.sh` |

## Chaîne générale
1. **Boucle Euler anisotrope** (`boucle_euler/`) : 6 maillages it0..it5, calcul Euler 12 rangs, `export_mach.py`, métrique
   `make_metric_log*.py`, `mmg3d_O3`. L'it5 fournit la métrique (`it5/in.mesh` + `in.sol`) et les tétras de référence (`it5/out.mesh`).
2. **Peau** : triangles (ARD, `README_ard_v1.md`) ou quads (`peau_quad/skin_quad.py` pour PRE-X, `dellip/domain_skin*.py` pour le DE).
3. **Couche limite** : prismes extrudés (`bl_extrude.py`, ARD) ou hexas/prismes sur peau quad (`peau_quad/bl_gen.py`, `bl_gen_cad.py`).
4. **Dessus de couche + pyramides + sphère** : `top_surf.py` (ARD) ou `peau_quad/vol_build.py surf` (quads).
5. **Volume tétra** entre le dessus et la sphère : gmsh (`vol_top.geo`, `peau_quad/vol_quad.geo`, `vt_prex.geo`, `dellip/vol_quad_de.geo`) ; ARD : évidement de l'it5 (`carve.py`).
6. **Redécoupage de la couche** à la 1re maille voulue, dernière couche gardée : `peau_quad/bl_relayer.py` (`bl_relayer_v1112.py` pour le DE, `bl_relayer_ard.py` pour l'ARD v1).
7. **3 passes** `metric_interp_lin.py` (métrique de l'it5 reportée) + `mmg3d_O3 -hgrad 1.3 -hgradreq -1 [-nosurf]`.
8. **Fusion** couche + pyramides + tétras (`vol_build.py merge` ou `merge_layer.py`), `gmsh -0 -format msh41`, contrôle `minDetJac`,
   partitions `subfv-gmsh -part N -part_split -part_ghosts -format msh4` (pour WSL), `gmsh -0 x.msh -format cgns -o x.cgns` (Curta).
9. **Contrôle des volumes de coin subfv** : `chaines/subfv_subvol_check.py x.msh` (0 attendu partout) **avant** tout calcul.

Outils : gmsh `~/gmsh-4.15.2-Linux64/bin/gmsh` ; Python gmsh `$B/skin_quad/venv/bin/python` ; Python scipy de `metric_interp_lin.py`
`$B/proj_wobl_wbl/venv/bin/python` ; `mmg3d_O3` ; `$B/subfv/tools/subfv-gmsh/subfv-gmsh` ; Python SALOME (`spy.sh`) pour `merge_layer.py`.

## ARD2 (prismes 1e-6, 52 couches, 6,07 cm)
```bash
D=$B/ard_local_ns/ns_it5bl_pg_x2   # dossier de travail
# peau : $B/ard_skinad/bl/skinG_proj.mesh (README_ard_v1.md, etape 1)
python3 bl_extrude.py $B/ard_skinad/bl/skinG_proj.mesh 1e-6 1.198 52 0.12 blx2.npz   # 1re maille, raison, couches, fenetre de raccord des normales aux aretes (0,06 -> 22 prismes retournes au coin arriere)
chaines/ard2_chain.sh   # top_surf (sphere de subfv/test/ard/maillage/ani_mp/it4/out.mesh) -> vol_top.geo -> carve it5 (0.05)
                        # -> 3 passes metric_interp_lin + mmg3d -hgrad 1.3 -hgradreq -1 (in.mmg3d : 1 Triangle 0.05 3.0 0.2)
                        # -> merge_layer.py (spy.sh) -> msh41 -> minDetJac -> subvol -> cgns
```
Attendu : 0 jacobien <= 0, 0 volume de coin <= 0, étirement médian au choc 3,8 (boîte par défaut de `stretch.py`).

## PRE-X2 (charnières 1 mm, couche ~5 cm, 1e-6 x 47)
Peau (`skin_quad/`, cwd = `$B/skin_quad`) :
```bash
H_REAR=3.8:5e-4 H_HINGE=3.5:1e-3:0.05 venv/bin/python skin_quad.py prex 2e-3 0.3 0.05 50 8 prex_q8r05h1   # arêtes arrière 0,5 mm, charnières 1 mm gradient 0,05
```
Chaîne effectivement suivie (journal `maillages_ns/1e-6_h1/PREX/events.log`) :
```bash
# 1) couche 38 x 1e-5 sur normales CAO (prexH1L) : chaines/prex2_chain.sh -> vol_build surf ECHEC (etoiles invalides)
SLOPE=1 MODE=lisse $PY bl_gen_cad.py $B/skin_quad/prex_q8r05h1.msh $B/subfv/test/prex/PREX_salome.brep 0.001 1e-5 1.2 38 prexH1L/bl.npz
# 2) relance THIN_FROM (quads touchant une colonne amincie -> triangles), cwd = quadskin_ns ; IT3 = $B/subfv/test/prex_aniso/maillage/PREX_aniso_wbl/it3/prex_tet.msh (sphere)
THIN_FROM=prexH1L/bl.npz $PY bl_gen_cad.py $B/skin_quad/prex_q8r05h1.msh $B/subfv/test/prex/PREX_salome.brep 0.001 1e-5 1.2 38 prexH1LT/bl.npz   # log : "mode lisse" ; SLOPE de ce passage non retrouvé
$PY vol_build.py surf prexH1LT/bl.npz $IT3 prexH1LT/surf.msh prexH1LT/pyr.npz prexH1LT/bl2.npz       # 164 041 pyramides, 0 etoile
# 3) volume gmsh vt_prex.geo (Delaunay, AngleToleranceFacetOverlap 0.001) avec Mesh.Optimize = 0 (chaines/prex2_chain3.sh), puis optimisation a part :
$PY chaines/opt_vol.py vol_noopt.msh vol_opt.msh && cp vol_opt.msh vol.msh     # sans elle, mmg passe 1 echoue
# 4) couche 1e-6 x46 sous la derniere couche, raccord a la normale de peau sur 2 mailles :
BLEND=2 $PY peau_quad/bl_relayer.py prexH1LT/bl2.npz maillages_ns/1e-6_h1/PREX/bl.npz 46 1e-6
# 5) chaines/prex2_chain4.sh : build_quad.sh $N prex_tet $B/prex_local/adapt_pg/it5 -0.4 0.2 0.3 -1.0 -0.2 -> cgns -> subvol
```
Attendu : 8 prismes de 1re couche à minDetJac gmsh = -1e-15 (plats, acceptés par subfv), 0 volume de coin <= 0, étirement 6,4.

## DE (hexas 7,7e-8 x 43, sortie plane x = 0,0571)
```bash
cd $B/dellip; V=$B/skin_quad/venv/bin/python
$V domain_skin.py body.brep 0.26 1e-4 0.3 1.5e-3 50 0.02 dom   # R, h_arete, gradient, h_loin, n_courbure, h_sphere ; parametres RECONSTRUITS
                                                              # (sphere 10 822 triangles exacte ; ~57 850 quads au lieu de 57 879 : gmsh multithread non deterministe)
# dom_quad.msh -> dom_wall.msh (paroi seule, msh 2.2) :
$V -c "import gmsh;gmsh.initialize();gmsh.open('dom_quad.msh');gmsh.model.removePhysicalGroups([(2,1),(2,3)]);gmsh.option.setNumber('Mesh.SaveAll',0);gmsh.option.setNumber('Mesh.MshFileVersion',2.2);gmsh.write('dom_wall.msh')"
cd ns; export OPEN_X=0.0571
$V peau_quad/bl_gen.py ../dom_wall.msh 4e-7 1.2 34 3e-3 bl.npz              # 34 couches, 0,98 mm
$V peau_quad/vol_build.py surf bl.npz ../it0/de_tet.msh surf.msh pyr.npz bl2.npz
gmsh -3 -nt 4 dellip/vol_quad_de.geo -setstring SURF $PWD/surf.msh -o vol.msh
# version 1,54e-7 x 39 (tetras) : maillages_ns/DE
$V peau_quad/bl_relayer_v1112.py bl2.npz $M/DE/bl.npz 38 1.54e-7 ; cp vol.msh pyr.npz $M/DE/
OPEN_X=0.0571 chaines/build_quad.sh $M/DE de_tet $B/dellip_local/adapt_pg/it5 -0.175 -0.12 0.02 -0.03 0.03
# version 7,7e-8 x 43 (calculee) : memes tetras (pass3), couche redecoupee
$V peau_quad/bl_relayer_v1112.py bl2.npz $M/1e-6/DE/bl.npz 42 7.7e-8      # verifie le 20/12 : identique bit a bit au bl.npz utilise
chaines/assemble_1e6.sh   # (partie DE) vol_build merge avec OPEN_X -> msh41 -> minDetJac -> partitions 12 et 32
gmsh -0 de_tet.msh -format cgns -o de_tet.cgns
```
`$M = $B/maillages_ns`. Boucle Euler amont : `boucle_euler/loop_de_pg.sh` (tailles ARD x 0,077) ; it0 :
`gmsh -3 -nt 8 vol.geo -setstring SURF surf.msh -setnumber HW 0.003 -setnumber GRAD 0.3` (`dellip/vol.geo`) ; la commande
`dellip/surf_euler.py` qui a produit `it0/surf.msh` (peau -> triangles + sphère) : arguments non retrouvés.

## DE, peau raffinée à la jonction (19/12, volume pas encore construit)
`dellip/README_jonction.txt` : `NT=1 JT=2e-6:1.2:5e-4:5e-4:1.3 $V domain_skin_j.py body.brep 0.26 1e-4 0.3 1.5e-3 50 0.02 jonction/jt`
(89 560 quads + 8 triangles). Suite prévue : même chaîne que le DE ci-dessus.

## Pièges connus
- `mmg3d` avec surface figée (`-nosurf` ou triangles requis) : **toujours `-hgradreq -1`**, sinon l'anisotropie disparaît (étirement 13 -> 3).
- `domain_skin_j.py` : **NT=1** (gmsh segfault à 4 threads avec le transfini).
- gmsh HXT plante sur un pli quasi plat du dessus de couche : Delaunay + `Mesh.AngleToleranceFacetOverlap = 0.001` (`vt_prex.geo`).
- Volume gmsh non optimisé -> `mmg3d` passe 1 échoue ; optimisé dans le .geo -> gmsh échoue : `opt_vol.py` à part (PRE-X2).
- `vol_build.py surf` « étoile invalide » : relancer `bl_gen*.py` avec `THIN_FROM=<bl.npz précédent>`.
- `minDetJac > 0` ne suffit pas : subfv refuse les volumes de coin <= 0 (« MESH GEOMETRY IS NOT OK ») -> `subfv_subvol_check.py` ;
  `bl_relayer.py` (version actuelle) corrige la dernière couche et échoue s'il en reste.
- Partitions `.msh` : **msh4** obligatoire en multi-rang (msh2 passe en séquentiel, échoue en parallèle). Sur Curta, lire le `.cgns`.
- La chaîne DE exige `OPEN_X=0.0571` exporté pour `bl_gen.py`, `vol_build.py` et `build_quad.sh`.

## Chemins codés en dur à adapter
`chaines/*.sh` (B, M, N, P, Q, PY, PYQ, G, SG, appels `$B/maillages_ns/scripts/...` et `$B/subfv/tools/aniso_ns_mesh/stretch.py`),
`boucle_euler/loop_*.sh` (D, B binaire `ard_local_ns/bin/subfvns_eos_prism_830fa41`, PY, `adapt_eq/export_mach.py`),
`spy.sh` (installation SALOME), `passes.sh` (README_ard_v1), `skin_quad.py` (`../dellip/body.brep`, `../subfv/test/prex/PREX_salome.brep` relatifs à `skin_quad/`),
`dellip/vol.geo` (`it0/surf.msh` par défaut).

## Origine des copies
| copie | original |
|---|---|
| `chaines/ard2_chain.sh` | `ard_local_ns/ns_it5bl_pg_x2/chain.sh` |
| `chaines/prex2_chain{,2,3,4}.sh`, `chaines/opt_vol.py` | `maillages_ns/1e-6_h1/PREX/` |
| `chaines/build_quad.sh`, `assemble_1e6.sh`, `subfv_subvol_check.py` | `maillages_ns/scripts/` |
| `chaines/de_build_ns_v0512.sh` | `dellip/build_ns.sh` (ancienne chaîne DE, 2 passes `metric_interp` ; historique) |
| `peau_quad/skin_quad.py` | `skin_quad/skin_quad.py` |
| `peau_quad/bl_gen.py`, `bl_gen_cad.py`, `bl_relayer.py`, `vol_quad.geo` | `quadskin_ns/` (`bl_relayer.py` du 15/12 : volumes de coin + BLEND) |
| `peau_quad/bl_relayer_v1112.py` | `maillages_ns/scripts/bl_relayer.py` (11/12 ; utilisé pour le DE ; diffère de la version actuelle même avec BLEND=1) |
| `peau_quad/vol_build.py` | `maillages_ns/scripts/vol_build.py` (= `quadskin_ns/vol_build.py` + diagnostic des étoiles invalides) |
| `peau_quad/bl_relayer_ard.py` | `maillages_ns/scripts/bl_relayer_ard.py` (ARD v1 1e-6, 48 couches) |
| `peau_quad/vt_prex.geo` | `quadskin_ns/prexCADS1/vt.geo` (`vol_quad.geo` + AngleToleranceFacetOverlap) |
| `dellip/domain_skin.py`, `domain_skin_j.py`, `body.brep`, `vol.geo`, `mesh_to_msh.py`, `surf_euler.py` | `dellip/` |
| `dellip/vol_quad_de.geo` | `dellip/vol_quad.geo` (sortie plane, HW 1,5e-3) |
| `boucle_euler/loop_ard_pg.sh`, `input_ard.template` | `ard_local_ns/adapt_pg/` |
| `boucle_euler/loop_prex_pg.sh`, `make_metric_log_prex.py`, `input_prex.template` | `prex_local/adapt_pg/` |
| `boucle_euler/loop_de_pg.sh`, `make_metric_log_de.py`, `input_de.template` | `dellip_local/adapt_pg/` |
| racine : `bl_extrude.py`, `top_surf.py`, `vol_top.geo`, `carve.py`, `metric_interp_lin.py`, `merge_layer.py`, `make_metric_log.py`, `export_mach.py`, `mesh_to_msh.py`, `stretch.py` | identiques (vérifié au `cmp`) aux versions de `ard_local_ns/ns_it5bl_pg_x2/`, `ard_skinad/bl/`, `ard_local_ns/adapt_eq/`, `maillages_ns/scripts/` |
