# Chaîne de génération du maillage NS hybride ARD (prismes + tétraèdres anisotropes)

Maillage produit : `ard_local_ns/ns_it5bl/mesh_B/ard_tet_{1..12}.msh` (4 501 422 mailles : 2 491 016 prismes, 2 010 406 tétraèdres).
Chemins relatifs à `/run/media/delmasv/scratch/Codes/subfv/`.

## Commandes, dans l'ordre

```bash
# --- 1. Peau (ard_skinad/bl, 04/12) ---
gmsh -2 -nt 4 subfv/test/ard/ard_sphere_tet.geo -clcurv 60 -save_all -format mesh -o cad2d_all.mesh
python3 extract_skin.py cad2d_all.mesh skin_cad2.mesh
python3 ard_local_ns/skin/aniso_metric.py skin_cad2.mesh skinG_in.sol 6e-4 1.2 0.02 0.08 15 1.0
python3 curv_cap.py skin_cad2.mesh skinG_in.sol skinG.sol 2e-4
cp skin_cad2.mesh skinG_src.mesh
mmgs_O3 -in skinG_src.mesh -sol skinG.sol -out skinG.mesh -ar 15 -hgrad -1 -hausd 0.001 -hmin 5e-5
python3 project_skin.py skinG.mesh skinG_proj.mesh

# --- 2. Couche de prismes 2e-6 (44 couches, raison 1,199, 2,95 cm) ---
python3 bl_extrude.py skinG_proj.mesh 2e-6 1.198963998784 44 0.06 bl2e6.npz      # -> ns_it5bl/mesh/bl2e6.npz

# --- 2b. Fond base.mesh (dessus de couche ref 2 + sphere ref 1), utilise seulement pour son dessus de couche ---
python3 top_surf.py bl_layer.npz subfv/test/ard/maillage/ani_mp/it4/out.mesh top_surf.msh
gmsh -3 -nt 4 vol_top.geo -format mesh -o base.mesh       # dessus identique pour les couches 1e-5 et 2e-6

# --- 3. Evidement d'it5 + remplissage gmsh (ns_it5bl/mesh_carve) ---
skin_quad/venv/bin/python carve.py adapt_eq2/it5/out.mesh ard_skinad/bl/base.mesh 0.05 carved.mesh
cp carved.mesh ../mesh_B/pass0.mesh

# --- 4. 3 passes mmg3d, metrique it5, dessus de couche requis, -hgradreq -1 (ns_it5bl/mesh_B) ---
DIR=mesh_B MMGOPT="-hgrad 1.3 -hgradreq -1" ./passes.sh 1 3

# --- 5. Controle de l'etirement au choc (mediane attendue ~13-14 ; mesh_B : 13,9, p90 25,0) ---
python3 stretch.py pass3.mesh
pvpython mesh2vtu.py pass3.mesh tets.vtu ; pvbatch sl.py tets.vtu y0.vtu

# --- 6. Assemblage couche + tetras, format, partition ---
ard_skinad/spy.sh ard_skinad/bl/merge_layer.py bl2e6.npz pass3.mesh ard_v2.msh
gmsh -0 ard_v2.msh -format msh41 -o ard_tet.msh
subfv-gmsh ard_tet.msh -part 12 -part_split -part_ghosts -format msh4 -o ard_tet.msh
```

Point clé : dans `mmg3d`, toute surface figée (`-nosurf` ou triangles requis) doit s'accompagner de `-hgradreq -1`,
sinon la gradation depuis les entités requises efface l'anisotropie (étirement au choc 13 -> 3).

## Amont : boucle d'adaptation Euler gaz réel qui produit it5 et sa métrique (ard_local_ns/adapt_eq2)

```bash
# a chaque iteration : calcul Euler 12 rangs, puis
python3 export_mach.py output_-1.pvtu sol.npz                       # solution -> npz (+ Mach de la loi d'etat)
P_NORM=.. VARS=.. H_CHOC=.. H_WALL=.. python3 make_metric_log.py sol.npz in NCOMP   # -> in.mesh / in.sol
mmg3d_O3 in.mesh -sol in.sol -out out.mesh                           # in.mmg3d : tailles locales sphere (ref 1) et paroi (ref 2)
python3 mesh_to_msh.py out.mesh ard_tet.msh                          # groupes physiques subfvns, msh 4.1
```
Réglages par itération (VARS, P_NORM, NCOMP, H_CHOC, H_WALL, tailles de paroi) : voir `loop_eq2.sh` ; gabarit d'entrée `input.template`.
L'it5 utilisée par la chaîne NS = `adapt_eq2/it5/out.mesh` (tétras) et `adapt_eq2/it5/in.mesh` + `in.sol` (métrique).

## Autres scripts d'adaptation anisotrope du dossier
- `make_metric.py` : version de base de la métrique (utilisée par `loop_skinad.sh` et `final_skinad.sh`) ; `make_metric_log.py` en dérive (interpolation en log, variables multiples).
- `loop_skinad.sh` / `final_skinad.sh` : boucle aniso à peau fixe sur Curta et étape finale NS de la campagne « peau anisotrope » (ard_skinad). ATTENTION : `final_skinad.sh` fait les passes `mmg3d -nosurf` SANS `-hgradreq -1`, donc perd l'anisotropie ; garder comme historique.
- `metric_interp.py` : report de métrique au sommet le plus proche (ancienne version de `metric_interp_lin.py`, utilisée pour le premier maillage NS sans anisotropie).
- `build_surf.py` : peau + sphère en msh discret (variante de `top_surf.py`).
- `mesh_y0.py` : coupe y=0 du maillage, prismes/tétras, pour contrôler l'anisotropie à l'œil.
- `export_solution.py` : export de base dont dérive `export_mach.py`.

## Contenu du dossier

Copies des scripts tels qu'utilisés (originaux dans `ard_skinad/bl/`, `ard_local_ns/skin/`, `ard_local_ns/ns_it5bl/`),
plus `stretch.py` (mesure de l'étirement, auparavant faite à la main).
Chemins codés en dur à adapter : `passes.sh` (D, SRC, venv python), `spy.sh` (installation SALOME).

## Scripts

### 1a. Géométrie CAO (gmsh)

Fichier : `subfv/test/ard/ard_sphere_tet.geo`

```
// ARD (profil du script Salome ARD2_nobl_study.py) dans une sphere R = 8 m, tetraedres purs.
// Nez en x = 0, axe vers -x, incidence 20 deg (rotation autour de y) ; ecoulement selon -x.
// A priori : gmsh -3 ard_sphere_tet.geo -o maillage/it0/ard_tet.msh
// Adapte   : gmsh -3 ard_sphere_tet.geo -setstring POS <fichier .pos> -o ...
DefineConstant[ POS = "" ];
DefineConstant[ HW = 0.02 ];    // a priori : taille a la paroi (m)
DefineConstant[ GRAD = 0.15 ];  // a priori : croissance avec la distance
SetFactory("OpenCASCADE");

// profil (x, r) dans le plan y = 0
Point(1) = {0, 0, 0};
Point(2) = {3.36, 0, 0};                                        // centre de la calotte
Point(3) = {0.2679219484395623, 0, 1.31478261437327};
Point(4) = {0.3967585316076586, 0, 1.26};                       // centre de l epaule (R 0.14)
Point(5) = {0.4730079955760281, 0, 1.377413880118733};
Point(6) = {1.580192278067245, 0, 0.6584};
Point(7) = {1.580192278067245, 0, 0.507584};
Point(8) = {1.925426669462999, 0, 0.434202164794676};
Point(9) = {2.040192278067245, 0, 0.3596725071291451};
Point(10) = {2.040192278067245, 0, 0};
Circle(1) = {1, 2, 3};
Circle(2) = {3, 4, 5};
Line(3) = {5, 6};
Line(4) = {6, 7};
Line(5) = {7, 8};
Line(6) = {8, 9};
Line(7) = {9, 10};
Line(8) = {10, 1};
Curve Loop(1) = {1:8};
Plane Surface(1) = {1};
body() = Extrude{ {1, 0, 0}, {0, 0, 0}, 2*Pi }{ Surface{1}; };
Recursive Delete{ Surface{1}; }
Rotate{ {0, 0, 1}, {0, 0, 0}, Pi }{ Volume{body(1)}; }
Rotate{ {0, 1, 0}, {0, 0, 0}, 20*Pi/180 }{ Volume{body(1)}; }

R = 8;
Sphere(1000) = {-0.96, 0, 0.35, R};
BooleanDifference{ Volume{1000}; Delete; }{ Volume{body(1)}; Delete; }

all_s() = Surface{:};
wall_s() = Surface In BoundingBox{-3, -2, -2, 1, 2, 2.5};
side_s() = all_s();
side_s() -= wall_s();
Physical Volume("fluid") = {Volume{:}};
Physical Surface("side_surf") = {side_s()};
Physical Surface("wall_surf") = {wall_s()};

If (StrLen(POS) == 0)
  Field[1] = Distance;
  Field[1].SurfacesList = {wall_s()};
  Field[1].Sampling = 40;
  Field[2] = MathEval;
  Field[2].F = Sprintf("%g + %g*F1", HW, GRAD);
Else
  Merge StrCat(POS);
  Field[2] = PostView;
  Field[2].ViewIndex = 0;
EndIf
Background Field = 2;

Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromCurvature = 24;   // epaule R 0.14 : >= 24 elements par tour
Mesh.MeshSizeMax = 3.0;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 10;   // HXT
Mesh.Optimize = 1;
Mesh.MshFileVersion = 4.1;
```

### 1b. extract_skin.py — peau + arêtes CAO requises

Fichier : `ard_skinad/bl/extract_skin.py`

```python
#!/usr/bin/env python3
"""Peau ARD depuis un .mesh gmsh (save_all) : triangles + aretes CAO de paroi (coutures comprises),
ecrites en RequiredEdges/Ridges + RequiredVertices aux extremites, pour que mmgs les conserve.
Usage : python3 extract_skin.py cad2d_all.mesh skin.mesh"""
import sys, numpy as np
t=open(sys.argv[1]).read().split(); i=t.index('Vertices'); n=int(t[i+1]); V=np.array(t[i+2:i+2+4*n],float).reshape(n,4)[:,:3]
j=t.index('Edges'); m=int(t[j+1]); E=np.array(t[j+2:j+2+3*m],int).reshape(m,3)[:,:2]
k=t.index('Triangles'); mt=int(t[k+1]); T=np.array(t[k+2:k+2+4*mt],int).reshape(mt,4)[:,:3]
O=np.array([-0.96,0,0.35])
T=T[np.linalg.norm(V[T-1].mean(1)-O,axis=1)<3]; E=E[np.linalg.norm(V[E-1].mean(1)-O,axis=1)<3]
u=np.unique(T); g=np.zeros(n+1,int); g[u]=np.arange(1,len(u)+1); T=g[T]; E=g[E]; assert (E>0).all()
deg=np.bincount(E.ravel(),minlength=len(u)+1); cor=np.where((deg>0)&(deg!=2))[0]
a=np.deg2rad(20.0); R=np.array([[np.cos(a),0,np.sin(a)],[0,1,0],[-np.sin(a),0,np.cos(a)]])@np.diag([-1.,-1.,1.])
L=V[u-1]@R; pole=np.where(np.hypot(L[:,1],L[:,2])<1e-9)[0]+1; print('poles',pole,L[pole-1,0]); cor=np.unique(np.r_[cor,pole])
with open(sys.argv[2],'w') as f:
    f.write('MeshVersionFormatted 2\nDimension 3\nVertices\n%d\n'%len(u)); np.savetxt(f,np.c_[V[u-1],np.zeros(len(u))],fmt='%.17g %.17g %.17g %d')
    f.write('Triangles\n%d\n'%len(T)); np.savetxt(f,np.c_[T,np.zeros(len(T))],fmt='%d')
    f.write('Edges\n%d\n'%len(E)); np.savetxt(f,np.c_[E,np.ones(len(E))],fmt='%d')
    f.write('Ridges\n%d\n'%len(E)); np.savetxt(f,np.arange(1,len(E)+1),fmt='%d')
    th=np.arctan2(L[:,2],L[:,1]); dth=np.abs(np.angle(np.exp(1j*(th[E[:,0]-1]-th[E[:,1]-1])))); seam=np.where(dth<1e-6)[0]+1
    print('aretes de couture requises :',len(seam))
    f.write('RequiredEdges\n%d\n'%len(seam)); np.savetxt(f,seam,fmt='%d')
    f.write('Corners\n%d\n'%len(cor)); np.savetxt(f,cor,fmt='%d')
    f.write('RequiredVertices\n%d\n'%len(cor)); np.savetxt(f,cor,fmt='%d')
    f.write('End\n')
print('peau : %d noeuds %d triangles %d aretes CAO %d coins'%(len(u),len(T),len(E),len(cor)))
```

### 1c. aniso_metric.py — métrique anisotrope de peau

Fichier : `ard_local_ns/skin/aniso_metric.py`

```python
# aniso_metric.py <in.mesh> <out.sol> h0 r h_along h_far ang lmax : metrique anisotrope autour des aretes vives
import sys, numpy as np
fin, fout = sys.argv[1], sys.argv[2]
h0, r, hal, hfar, ang, lmax = map(float, sys.argv[3:9])
L = open(fin).read().split()
def block(kw, ncol):
    i = L.index(kw); n = int(L[i+1]); a = np.array(L[i+2:i+2+n*ncol], float).reshape(n, ncol); return a
X = block('Vertices', 4)[:, :3]
T = block('Triangles', 4)[:, :3].astype(int) - 1
nv = len(X)
P = X[T]; fn = np.cross(P[:,1]-P[:,0], P[:,2]-P[:,0]); fa = np.linalg.norm(fn, axis=1); fn /= fa[:, None]
# aretes et leurs deux triangles
E = np.sort(np.concatenate([T[:,[0,1]], T[:,[1,2]], T[:,[2,0]]]), axis=1)
tid = np.tile(np.arange(len(T)), 3)
o = np.lexsort((E[:,1], E[:,0])); E = E[o]; tid = tid[o]
same = np.all(E[1:] == E[:-1], axis=1)
i = np.where(same)[0]
c = np.abs(np.sum(fn[tid[i]]*fn[tid[i+1]], axis=1))
ridge = E[i][np.degrees(np.arccos(np.clip(c, -1, 1))) > ang]
# seules les aretes vives CAO, maillees fin au depart (segments < lmax), pas les cretes de courbure
ridge = ridge[np.linalg.norm(X[ridge[:,1]]-X[ridge[:,0]], axis=1) < lmax]
print("aretes de crete : %d segments" % len(ridge))
A = X[ridge[:,0]]; B = X[ridge[:,1]]; AB = B-A; L2 = np.sum(AB*AB, axis=1)
# normale aux sommets
vn = np.zeros((nv, 3))
for k in range(3): np.add.at(vn, T[:,k], fn*fa[:,None])
nrm = np.linalg.norm(vn, axis=1); orphan = nrm < 1e-30; vn[~orphan] /= nrm[~orphan, None]
d = np.full(nv, 1e9); tang = np.zeros((nv, 3))
for s in range(0, nv, 2000):
    Q = X[s:s+2000]
    t = np.clip(np.einsum('ijk,jk->ij', Q[:,None,:]-A[None], AB)/L2[None], 0, 1)
    D = np.linalg.norm(Q[:,None,:]-(A[None]+t[...,None]*AB[None]), axis=2)
    j = D.argmin(1); d[s:s+2000] = D[np.arange(len(Q)), j]; tang[s:s+2000] = AB[j]/np.sqrt(L2[j])[:,None]
hb = np.minimum(hfar, h0 + (r-1)*d)              # perpendiculaire a l'arete
ht = np.minimum(hfar, np.maximum(hal, hb))       # le long de l'arete
b = np.cross(vn, tang); nb = np.linalg.norm(b, axis=1)
bad = (nb < 1e-6) | orphan; b[~bad] /= nb[~bad, None]
iso = d > (hfar-h0)/(r-1)
with open(fout, 'w') as f:
    f.write("MeshVersionFormatted 2\n\nDimension 3\n\nSolAtVertices\n%d\n1 3\n" % nv)
    for k in range(nv):
        if iso[k] or bad[k]:
            h = ht[k] if not iso[k] else hfar; m = np.eye(3)/h**2
        else:
            t_ = tang[k]; b_ = b[k]; n_ = vn[k]
            m = np.outer(t_, t_)/ht[k]**2 + np.outer(b_, b_)/hb[k]**2 + np.outer(n_, n_)/ht[k]**2
        f.write("%.10g %.10g %.10g %.10g %.10g %.10g\n" % (m[0,0], m[0,1], m[1,1], m[0,2], m[1,2], m[2,2]))
    f.write("\nEnd\n")
print("sommets %d ; dans la zone anisotrope : %d ; d min %.2e" % (nv, (~iso).sum(), d.min()))
```

### 1d. curv_cap.py — plafond de taille par la courbure

Fichier : `ard_skinad/bl/curv_cap.py`

```python
#!/usr/bin/env python3
"""Intersecte une metrique de peau ARD (.sol tenseur aux sommets de la peau) avec la metrique de courbure
du profil exact : h_m = sqrt(8 R_m e) (meridien), h_a = sqrt(8 R_a e) (azimutal), e = ecart corde-surface.
Usage : python3 curv_cap.py peau.mesh in.sol out.sol e"""
import sys, numpy as np
P = np.array([[0,0],[3.36,0],[0.2679219484395623,1.31478261437327],[0.3967585316076586,1.26],
 [0.4730079955760281,1.377413880118733],[1.580192278067245,0.6584],[1.580192278067245,0.507584],
 [1.925426669462999,0.434202164794676],[2.040192278067245,0.3596725071291451],[2.040192278067245,0]])
curves = [('arc',1,0,2),('arc',3,2,4),('seg',4,5),('seg',5,6),('seg',6,7),('seg',7,8),('seg',8,9)]
a = np.deg2rad(20.0)
R = np.array([[np.cos(a),0,np.sin(a)],[0,1,0],[-np.sin(a),0,np.cos(a)]]) @ np.diag([-1.0,-1.0,1.0])
e = float(sys.argv[4]); HBIG = 1e3
t = open(sys.argv[1]).read().split(); i = t.index('Vertices'); n = int(t[i+1])
V = np.array(t[i+2:i+2+4*n], float).reshape(n,4)[:,:3]
L = V @ R; x, r = L[:,0], np.hypot(L[:,1], L[:,2]); th = np.arctan2(L[:,2], L[:,1]); q = np.c_[x, r]
best = np.full(n, np.inf); tm = np.zeros((n,2)); Rm = np.zeros(n); nr = np.zeros(n)
for c in curves:
    if c[0] == 'seg':
        A, B = P[c[1]], P[c[2]]; d = B - A; s = np.clip(((q-A)@d)/(d@d), 0, 1); pr = A + s[:,None]*d
        tg = np.tile(d/np.linalg.norm(d), (n,1)); rm = np.full(n, np.inf)
    else:
        C, A, B = P[c[1]], P[c[2]], P[c[3]]; rad = np.linalg.norm(A-C); u = q - C
        nu = u/np.linalg.norm(u, axis=1)[:,None]; pr = C + rad*nu; tg = np.c_[-nu[:,1], nu[:,0]]; rm = np.full(n, rad)
        a0, a1 = np.arctan2(*(A-C)[::-1]), np.arctan2(*(B-C)[::-1]); ang = np.arctan2(u[:,1], u[:,0])
        out = (ang < min(a0,a1) - 1e-9) | (ang > max(a0,a1) + 1e-9)
        ee = np.where(np.linalg.norm(q-A,axis=1)[:,None] < np.linalg.norm(q-B,axis=1)[:,None], A, B); pr[out] = ee[out]
    dd = np.linalg.norm(q-pr, axis=1); m = dd < best - 1e-12
    best[m] = dd[m]; tm[m] = tg[m]; Rm[m] = rm[m]
    nr[m] = np.abs(tg[m,0])  # composante radiale de la normale du profil = |dx| du vecteur tangent unitaire
Ra = np.where(nr > 1e-9, np.maximum(r, 1e-9)/np.maximum(nr, 1e-9), np.inf)
Ra[r < 1e-6] = 3.36
hm = np.minimum(np.sqrt(8*Rm*e), HBIG); ha = np.minimum(np.sqrt(8*Ra*e), HBIG)
c, s = np.cos(th), np.sin(th)
tmw = np.c_[tm[:,0], tm[:,1]*c, tm[:,1]*s] @ R.T
taw = np.c_[np.zeros(n), -s, c] @ R.T
nw = np.cross(tmw, taw)
Mc = (tmw[:,:,None]*tmw[:,None,:])/hm[:,None,None]**2 + (taw[:,:,None]*taw[:,None,:])/ha[:,None,None]**2 \
   + (nw[:,:,None]*nw[:,None,:])/HBIG**2
print("h_m min/med %.3g %.3g ; h_a min/med %.3g %.3g" % (hm.min(), np.median(hm), ha.min(), np.median(ha)))
t = open(sys.argv[2]).read().split(); k = t.index('SolAtVertices'); assert int(t[k+1]) == n and t[k+3] == '3'
S = np.array(t[k+4:k+4+6*n], float).reshape(n,6)  # m11 m12 m22 m13 m23 m33
M = np.zeros((n,3,3)); M[:,0,0],M[:,0,1],M[:,1,1],M[:,0,2],M[:,1,2],M[:,2,2] = S.T
M[:,1,0], M[:,2,0], M[:,2,1] = M[:,0,1], M[:,0,2], M[:,1,2]
def inter(M1, M2):  # reduction simultanee
    w, Q = np.linalg.eigh(M1); Mh = Q*np.sqrt(w)[:,None,:] @ np.transpose(Q,(0,2,1)); Mih = Q/np.sqrt(w)[:,None,:] @ np.transpose(Q,(0,2,1))
    A = Mih @ M2 @ Mih; w2, Q2 = np.linalg.eigh(A); A = Q2*np.maximum(w2,1)[:,None,:] @ np.transpose(Q2,(0,2,1))
    return Mh @ A @ Mh
Mi = inter(M, Mc)
ch = np.linalg.eigvalsh(Mi)[:,0] > np.linalg.eigvalsh(M)[:,0]*1.0001
print("sommets resserres par la courbure : %d / %d" % ((np.abs(Mi-M).max(axis=(1,2)) > 1e-9*np.abs(M).max(axis=(1,2))).sum(), n))
with open(sys.argv[3], 'w') as f:
    f.write("MeshVersionFormatted 2\nDimension 3\nSolAtVertices\n%d\n1 3\n" % n)
    np.savetxt(f, np.c_[Mi[:,0,0],Mi[:,0,1],Mi[:,1,1],Mi[:,0,2],Mi[:,1,2],Mi[:,2,2]], fmt="%.10g")
    f.write("End\n")
```

### 1e. project_skin.py — reprojection sur le profil exact

Fichier : `ard_skinad/bl/project_skin.py`

```python
#!/usr/bin/env python3
"""Reprojette les noeuds d une peau ARD (medit) sur le profil axisymetrique exact (ard_sphere_tet.geo).
Usage : python3 project_skin.py in.mesh out.mesh"""
import sys, numpy as np
P = np.array([[0,0],[3.36,0],[0.2679219484395623,1.31478261437327],[0.3967585316076586,1.26],
 [0.4730079955760281,1.377413880118733],[1.580192278067245,0.6584],[1.580192278067245,0.507584],
 [1.925426669462999,0.434202164794676],[2.040192278067245,0.3596725071291451],[2.040192278067245,0]])
curves = [('arc',1,0,2),('arc',3,2,4),('seg',4,5),('seg',5,6),('seg',6,7),('seg',7,8),('seg',8,9)]
a = np.deg2rad(20.0)
Ry = np.array([[np.cos(a),0,np.sin(a)],[0,1,0],[-np.sin(a),0,np.cos(a)]])  # rotation +20 deg autour de y
Rz = np.diag([-1.0,-1.0,1.0])
R = Ry @ Rz  # profil -> monde
t = open(sys.argv[1]).read().split(); i = t.index('Vertices'); n = int(t[i+1])
V = np.array(t[i+2:i+2+4*n], float).reshape(n,4)[:,:3]
L = V @ R  # monde -> profil (R orthogonale : x_prof = R^T x)
x, r = L[:,0], np.hypot(L[:,1], L[:,2]); th = np.arctan2(L[:,2], L[:,1])
q = np.c_[x, r]
best = np.full(n, np.inf); proj = np.zeros((n,2)); cid = np.zeros(n, int)
for k, c in enumerate(curves):
    if c[0] == 'seg':
        A, B = P[c[1]], P[c[2]]; d = B - A
        s = np.clip(((q - A) @ d)/(d @ d), 0, 1); pr = A + s[:,None]*d
    else:
        C, A, B = P[c[1]], P[c[2]], P[c[3]]; rad = np.linalg.norm(A - C)
        u = q - C; pr = C + rad*u/np.linalg.norm(u, axis=1)[:,None]
        a0, a1 = np.arctan2(*(A-C)[::-1]), np.arctan2(*(B-C)[::-1]); ang = np.arctan2(u[:,1], u[:,0])
        lo, hi = min(a0,a1), max(a0,a1); out = (ang < lo) | (ang > hi)
        e = np.where(np.linalg.norm(q-A,axis=1)[:,None] < np.linalg.norm(q-B,axis=1)[:,None], A, B)
        pr[out] = e[out]
    dd = np.linalg.norm(q - pr, axis=1); m = dd < best
    best[m] = dd[m]; proj[m] = pr[m]; cid[m] = k
print("deplacement : max %.2e p99 %.2e med %.2e" % (best.max(), np.percentile(best,99), np.median(best)))
for k in range(len(curves)): print(" courbe %d : %d noeuds, max %.2e" % (k, (cid==k).sum(), best[cid==k].max() if (cid==k).any() else 0))
if 'Edges' in t:  # noeuds des aretes CAO : recales exactement sur le coin de profil le plus proche
    j = t.index('Edges'); me = int(t[j+1]); en = np.unique(np.array(t[j+2:j+2+3*me], int).reshape(me,3)[:,:2]) - 1
    Cn = P[[2,4,5,6,7,8]]; dc = np.linalg.norm(q[en][:,None,:] - Cn[None], axis=2); kk = dc.argmin(1); ok = dc.min(1) < 1e-3
    proj[en[ok]] = Cn[kk[ok]]; print("noeuds d arete recales sur un coin : %d (ecart max %.2e) ; restants %d" % (ok.sum(), dc.min(1)[ok].max(), (~ok).sum()))
Lp = np.c_[proj[:,0], proj[:,1]*np.cos(th), proj[:,1]*np.sin(th)]
Vn = Lp @ R.T
txt = open(sys.argv[1]).read().split('\n')
# reecrit les sommets dans l ordre
out = []; k = 0; it = iter(txt); done = False
for line in it:
    out.append(line)
    if line.strip() == 'Vertices' and not done:
        out.append(next(it))
        for j in range(n):
            ref = next(it).split()[-1]
            out.append('%.17g %.17g %.17g %s' % (*Vn[j], ref))
        done = True
open(sys.argv[2], 'w').write('\n'.join(out))
if len(sys.argv) > 3:
    for thr in (1e-5, 1e-4, 1e-3):
        print("depl > %.0e : %d noeuds" % (thr, (best > thr).sum()))
    big = best > 1e-4
    h, e = np.histogram(proj[big,0], bins=20)
    for c, x0 in zip(h, e): 
        if c: print("  x_prof %.3f : %d" % (x0, c))
```

### 2. bl_extrude.py — couche de prismes

Fichier : `ard_skinad/bl/bl_extrude.py`

```python
#!/usr/bin/env python3
"""Couche de prismes ARD par extrusion de la peau le long de la normale EXACTE du profil axisymetrique.
Aux aretes vives P6..P9 la normale est melangee lineairement vers la bissectrice sur une fenetre W (abscisse curviligne).
Usage : python3 bl_extrude.py peau.mesh h1 raison n W sortie.npz"""
import sys, numpy as np
P = np.array([[0,0],[3.36,0],[0.2679219484395623,1.31478261437327],[0.3967585316076586,1.26],
 [0.4730079955760281,1.377413880118733],[1.580192278067245,0.6584],[1.580192278067245,0.507584],
 [1.925426669462999,0.434202164794676],[2.040192278067245,0.3596725071291451],[2.040192278067245,0]])
curves = [('arc',1,0,2),('arc',3,2,4),('seg',4,5),('seg',5,6),('seg',6,7),('seg',7,8),('seg',8,9)]
a = np.deg2rad(20.0)
R = np.array([[np.cos(a),0,np.sin(a)],[0,1,0],[-np.sin(a),0,np.cos(a)]]) @ np.diag([-1.0,-1.0,1.0])
fn, h1, ra, nl, W, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
t = open(fn).read().split(); i = t.index('Vertices'); n = int(t[i+1])
V = np.array(t[i+2:i+2+4*n], float).reshape(n,4)[:,:3]
j = t.index('Triangles'); m = int(t[j+1]); T = np.array(t[j+2:j+2+4*m], int).reshape(m,4)[:,:3] - 1
L = V @ R; x, r = L[:,0], np.hypot(L[:,1], L[:,2]); th = np.arctan2(L[:,2], L[:,1]); q = np.c_[x, r]

def nseg(A, B):  # normale sortante (profil parcouru dans le sens horaire : normale a gauche)
    d = (B - A)/np.linalg.norm(B - A); return np.array([-d[1], d[0]])
best = np.full(n, np.inf); cid = np.zeros(n, int); N2 = np.zeros((n,2)); S = np.zeros(n)  # abscisse sur la courbe
for k, c in enumerate(curves):
    if c[0] == 'seg':
        A, B = P[c[1]], P[c[2]]; d = B - A; s = np.clip(((q-A)@d)/(d@d), 0, 1); pr = A + s[:,None]*d
        nn = np.tile(nseg(A, B), (n,1)); ss = s*np.linalg.norm(d)
    else:
        C, A, B = P[c[1]], P[c[2]], P[c[3]]; rad = np.linalg.norm(A-C); u = q - C
        nn = u/np.linalg.norm(u, axis=1)[:,None]; pr = C + rad*nn; ss = np.zeros(n)
    dd = np.linalg.norm(q-pr, axis=1); mk = dd < best - 1e-12
    best[mk] = dd[mk]; cid[mk] = k; N2[mk] = nn[mk]; S[mk] = ss[mk]
print("ecart des noeuds au profil : max %.2e" % best.max())
# aretes vives : coin -> (courbe avant, courbe apres)
corners = {5: (2, 3), 6: (3, 4), 7: (4, 5), 8: (5, 6)}
segn = {k: nseg(P[curves[k][1]], P[curves[k][2]]) for k in (2,3,4,5,6)}
for pc, (ka, kb) in corners.items():
    bis = segn[ka] + segn[kb]; bis /= np.linalg.norm(bis)
    ang = np.degrees(np.arccos(np.clip(segn[ka] @ segn[kb], -1, 1)))
    cross = segn[ka][0]*segn[kb][1] - segn[ka][1]*segn[kb][0]
    print("coin P%d : angle des normales %.1f deg, %s" % (pc+1, ang, "convexe" if cross < 0 else "concave"))
    on = np.linalg.norm(q - P[pc], axis=1) < 1e-9
    N2[on] = bis
    for k in (ka, kb):
        sel = (cid == k) & ~on
        dist = np.linalg.norm(q[sel] - P[pc], axis=1)  # segments : distance = abscisse au coin
        w = np.clip(1 - dist/W, 0, 1)
        nn = (1-w)[:,None]*N2[sel] + w[:,None]*bis; N2[sel] = nn/np.linalg.norm(nn, axis=1)[:,None]
c, s = np.cos(th), np.sin(th)
N3 = np.c_[N2[:,0], N2[:,1]*c, N2[:,1]*s] @ R.T
H = np.r_[0, h1*np.cumsum(ra**np.arange(nl))]
print("couche : %d couches, 1re %.2e, derniere %.2e, epaisseur %.4f" % (nl, h1, h1*ra**(nl-1), H[-1]))
X = (V[None] + H[:,None,None]*N3[None]).reshape(-1,3)   # noeud (k, i) -> k*n + i
# orientation : normale du triangle de peau vers le fluide
e = V[T]; nt = np.cross(e[:,1]-e[:,0], e[:,2]-e[:,0]); flip = (nt*N3[T].mean(1)).sum(1) < 0
T[flip] = T[flip][:, [0,2,1]]
Pr = np.concatenate([np.c_[T + k*n, T + (k+1)*n] for k in range(nl)])
# validite : 6 tetras d angle de chaque prisme
Y = X[Pr]
def vol(a,b,c,d): return np.einsum('ij,ij->i', np.cross(Y[:,b]-Y[:,a], Y[:,c]-Y[:,a]), Y[:,d]-Y[:,a])/6
vs = np.c_[vol(0,1,2,3), vol(1,2,0,4), vol(2,0,1,5), vol(3,5,4,0), vol(4,3,5,1), vol(5,4,3,2)]
bad = (vs <= 0).any(1)
print("prismes %d ; prismes avec un tetra d angle <= 0 : %d (couches %s)" % (len(Pr), bad.sum(), np.unique(np.arange(len(Pr))[bad]//m)[:10]))
np.savez(out, X=X, Pr=Pr, Tw=T, Ttop=T + nl*n, n=n, nl=nl)
```

### 2b. top_surf.py — surface dessus de couche + sphère

Fichier : `ard_skinad/bl/top_surf.py`

```python
#!/usr/bin/env python3
"""Surface haute de la couche (ref 2) + sphere (ref 1 d un out.mesh mmg) -> msh2 discret pour vol.geo.
Usage : python3 top_surf.py bl_layer.npz sphere_src.mesh out.msh"""
import sys, numpy as np
d = np.load(sys.argv[1]); X = d['X']; Tt = d['Ttop']
u = np.unique(Tt); g = -np.ones(len(X), int); g[u] = np.arange(len(u)); Tt = g[Tt]; Vt = X[u]
t = open(sys.argv[2]).read().split(); i = t.index('Vertices'); n = int(t[i+1]); Vo = np.array(t[i+2:i+2+4*n], float).reshape(n,4)[:,:3]
j = t.index('Triangles'); m = int(t[j+1]); To = np.array(t[j+2:j+2+4*m], int).reshape(m,4); To = To[To[:,3]==1,:3]-1
u = np.unique(To); g = -np.ones(n, int); g[u] = np.arange(len(u)); To = g[To] + len(Vt); V = np.r_[Vt, Vo[u]]
with open(sys.argv[3],'w') as f:
    f.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n2\n2 1 "side_surf"\n2 2 "wall_surf"\n$EndPhysicalNames\n')
    f.write('$Nodes\n%d\n'%len(V)); np.savetxt(f,np.c_[np.arange(1,len(V)+1),V],fmt='%d %.17g %.17g %.17g'); f.write('$EndNodes\n')
    f.write('$Elements\n%d\n'%(len(Tt)+len(To))); k=0
    for T,r in ((Tt,2),(To,1)):
        np.savetxt(f,np.c_[np.arange(k+1,k+len(T)+1),np.full(len(T),2),np.full(len(T),2),np.full(len(T),r),np.full(len(T),r),T+1],fmt='%d'); k+=len(T)
    f.write('$EndElements\n')
print('surface haute %d triangles, sphere %d' % (len(Tt), len(To)))
```

### 2b'. vol_top.geo — fond tétraédrique entre dessus de couche et sphère

Fichier : `ard_skinad/bl/vol_top.geo`

```
// volume tetra entre la peau (surface 2, fixe) et la sphere (surface 1) d un msh discret
DefineConstant[ SURF = "top_surf.msh" ];
DefineConstant[ HW = 0.02 ];
DefineConstant[ GRAD = 0.15 ];
Merge StrCat(SURF);
Surface Loop(1) = {1, 2};
Volume(1) = {1};
Physical Volume("fluid") = {1};
Field[1] = Distance;
Field[1].SurfacesList = {2};
Field[2] = MathEval;
Field[2].F = Sprintf("%g + %g*F1", HW, GRAD);
Background Field = 2;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeMax = 3.0;
Mesh.Algorithm3D = 10;
Mesh.Optimize = 1;
Mesh.MshFileVersion = 4.1;
```

### 3. carve.py — évidement d'it5 et remplissage gmsh

Fichier : `ard_local_ns/ns_it5bl/mesh_carve/carve.py`

```python
#!/usr/bin/env python3
"""Evide le maillage it5 pres de la paroi et remplit la cavite jusqu au dessus de couche (gmsh).
Usage : carve.py it5_out.mesh base.mesh d_c out.mesh   (out : ref 1 sphere it5, ref 2 dessus de couche requis)"""
import sys, numpy as np, collections
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
def rd(fn):
    L = open(fn).read().split('\n'); out = {}
    for k, l in enumerate(L):
        s = l.strip()
        if s in ('Vertices', 'Triangles', 'Tetrahedra'):
            n = int(L[k + 1]); w = {'Vertices': 4, 'Triangles': 4, 'Tetrahedra': 5}[s]
            out[s] = np.array(' '.join(L[k + 2:k + 2 + n]).split(), float).reshape(n, w)
    return out
E = rd(sys.argv[1]); B = rd(sys.argv[2]); dc = float(sys.argv[3])
V = E['Vertices'][:, :3]; T = E['Tetrahedra'][:, :4].astype(int) - 1; TR = E['Triangles']
far = TR[TR[:, 3] == 1][:, :3].astype(int) - 1
BV = B['Vertices'][:, :3]; BT = B['Triangles']; top = BT[BT[:, 3] == 2][:, :3].astype(int) - 1
print('it5 : %d sommets %d tetras ; sphere %d tri ; dessus de couche %d tri' % (len(V), len(T), len(far), len(top)))
# distance aux sommets ET centres des triangles du dessus de couche
P = np.r_[BV[np.unique(top)], BV[top].mean(1)]; dist, _ = cKDTree(P).query(V)
rm = dist < dc
FAC = [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]
def faces_of(Tk):
    F = np.concatenate([Tk[:, f] for f in FAC]); own = np.tile(np.arange(len(Tk)), 4); opp = np.concatenate([Tk[:, 3 - i] for i in range(4)])
    return F, own, opp
farkey = set(map(tuple, np.sort(far, 1)))
keep = ~rm[T].any(1)
for it in range(30):
    K = T[keep]; F, own, opp = faces_of(K); Fs = np.sort(F, 1)
    u, inv, cnt = np.unique(Fs, axis=0, return_inverse=True, return_counts=True); inv = inv.ravel()
    # composantes connexes des tetras gardes (adjacence par face), on garde la plus grande
    pair = np.where(cnt[inv] == 2)[0]; o = np.argsort(inv[pair]); pp = pair[o].reshape(-1, 2)
    g = coo_matrix((np.ones(len(pp)), (own[pp[:, 0]], own[pp[:, 1]])), shape=(len(K), len(K)))
    nc, lab = connected_components(g, directed=False); big = np.bincount(lab).argmax()
    bnd = np.where(cnt[inv] == 1)[0]; isfar = np.array([tuple(r) in farkey for r in Fs[bnd]])
    cav = bnd[~isfar]; tri = F[cav]
    # orientation : normale sortante du tetra garde (vers la cavite)
    nrm = np.cross(V[tri[:, 1]] - V[tri[:, 0]], V[tri[:, 2]] - V[tri[:, 0]]); flip = np.einsum('ij,ij->i', nrm, V[opp[cav]] - V[tri[:, 0]]) > 0
    tri[flip] = tri[flip][:, [0, 2, 1]]
    # aretes non manifold et sommets en eventail multiple
    ed = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), 1); ue, ce = np.unique(ed, axis=0, return_counts=True)
    bad = set(ue[ce != 2].ravel().tolist())
    vt = collections.defaultdict(list)
    for t in tri:
        for a in t: vt[a].append(t)
    for a, ts in vt.items():
        if a in bad: continue
        nb = collections.defaultdict(set)
        for t in ts:
            o2 = [b for b in t if b != a]; nb[o2[0]].add(o2[1]); nb[o2[1]].add(o2[0])
        seen = set(); st = [next(iter(nb))]
        while st:
            x = st.pop()
            if x in seen: continue
            seen.add(x); st += list(nb[x])
        if len(seen) != len(nb): bad.add(a)
    small = (lab != big).sum()
    print('iter %d : %d tetras gardes, %d composantes (%d tetras hors principale), %d tri de cavite, %d sommets defectueux' % (it, len(K), nc, small, len(tri), len(bad)))
    if not bad and nc == 1: break
    idx = np.where(keep)[0]; drop = idx[lab != big]
    if bad:
        bb = np.zeros(len(V), bool); bb[list(bad)] = True; drop = np.r_[drop, idx[bb[K].any(1)]]
    keep[drop] = False
else:
    sys.exit('surface de cavite non manifold apres 30 iterations')
np.savez('carved.npz', V=V, K=T[keep], far=far, cav=tri, BV=BV, top=top)
# remplissage de la cavite : deux coquilles discretes, gmsh
import gmsh
gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 1); gmsh.model.add('cav')
def disc(tag, pts, tris):
    u, inv = np.unique(tris.ravel(), return_inverse=True)
    gmsh.model.addDiscreteEntity(2, tag)
    gmsh.model.mesh.addNodes(2, tag, (u + 1 + tag * 10**7).tolist(), pts[u].ravel().tolist())
    gmsh.model.mesh.addElementsByType(tag, 2, [], (u[inv.reshape(-1, 3)] + 1 + tag * 10**7).ravel().tolist())
disc(1, V, tri); disc(2, BV, top)
l1 = gmsh.model.geo.addSurfaceLoop([1]); l2 = gmsh.model.geo.addSurfaceLoop([2]); gmsh.model.geo.addVolume([l1, l2], 1); gmsh.model.geo.synchronize()
gmsh.option.setNumber('Mesh.Algorithm3D', 1); gmsh.option.setNumber('Mesh.Optimize', 1)
gmsh.model.mesh.generate(3)
et, en = gmsh.model.mesh.getElementsByType(4, 1); nt, nc_, _ = gmsh.model.mesh.getNodes(-1, -1, True, False)
print('cavite : %d tetras gmsh' % len(et))
_, bn = gmsh.model.mesh.getElementsByType(2, -1); print('triangles de bord apres maillage 3D : %d (attendu %d)' % (len(bn) // 3, len(tri) + len(top)))
en4 = en.reshape(-1, 4); Fc = np.sort(np.concatenate([en4[:, f] for f in [[0,1,2],[0,1,3],[0,2,3],[1,2,3]]]), 1)
uf, cf = np.unique(Fc, axis=0, return_counts=True); bset = set(map(tuple, np.sort(bn.reshape(-1, 3), 1)))
fb = uf[cf == 1]; print('faces exterieures des tetras de cavite : %d, dont hors des deux coquilles : %d' % (len(fb), sum(tuple(r) not in bset for r in fb)))
X = dict(zip(nt.tolist(), nc_.reshape(-1, 3))); en = en.reshape(-1, 4)
gmsh.finalize()
# assemblage : les noeuds des coquilles gmsh sont retrouves par leurs coordonnees (gmsh renumerote)
used = np.unique(np.r_[T[keep].ravel(), far.ravel(), tri.ravel()]); tu = np.unique(top); n0 = len(used)
re = np.full(len(V), -1); re[used] = np.arange(n0); rb = np.full(len(BV), -1); rb[tu] = n0 + np.arange(len(tu))
tags = np.unique(en); G = np.array([X[t] for t in tags.tolist()])
dA, jA = cKDTree(V[np.unique(tri)]).query(G); dB, jB = cKDTree(BV[tu]).query(G)
gid = np.full(len(tags), -1); a = dA < 1e-12; b = (dB < 1e-12) & ~a
gid[a] = re[np.unique(tri)[jA[a]]]; gid[b] = rb[tu[jB[b]]]
inner = gid < 0; gid[inner] = n0 + len(tu) + np.arange(inner.sum())
print('noeuds gmsh : %d sur la cavite it5, %d sur le dessus de couche, %d internes' % (a.sum(), b.sum(), inner.sum()))
assert a.sum() == len(np.unique(tri)) and b.sum() == len(tu)
VV = np.r_[V[used], BV[tu], G[inner]]
pos = np.searchsorted(tags, en); TT = np.r_[re[T[keep]], gid[pos]]
Xc = VV[TT]; vol = np.linalg.det(Xc[:, 1:] - Xc[:, :1]); TT[vol < 0] = TT[vol < 0][:, [0, 2, 1, 3]]
print('assemblage : %d sommets %d tetras, volume min %.3e, volumes <=0 : %d' % (len(VV), len(TT), np.abs(vol).min(), (np.abs(vol) < 1e-18).sum()))
TRI = np.r_[np.c_[re[far] + 1, np.ones(len(far), int)], np.c_[rb[top] + 1, 2 * np.ones(len(top), int)]]
with open(sys.argv[4], 'w') as f:
    f.write("MeshVersionFormatted 2\nDimension 3\nVertices\n%d\n" % len(VV)); np.savetxt(f, np.c_[VV, np.zeros(len(VV))], fmt="%.17g %.17g %.17g %d")
    f.write("Triangles\n%d\n" % len(TRI)); np.savetxt(f, TRI, fmt="%d")
    f.write("Tetrahedra\n%d\n" % len(TT)); np.savetxt(f, np.c_[TT + 1, np.zeros(len(TT), int)], fmt="%d"); f.write("End\n")
print('ecrit', sys.argv[4])
```

### 4a. passes.sh — boucle des passes mmg3d

Fichier : `ard_local_ns/ns_it5bl/mesh_B/passes.sh`

```bash
#!/bin/bash
# passes mmg3d -nosurf avec la metrique it5 interpolee lineairement ; usage : passes.sh <premiere passe> <derniere>
D=/run/media/delmasv/scratch/Codes/subfv/ard_local_ns; cd $D/ns_it5bl/${DIR:-mesh_lin}; PY=$D/../proj_wobl_wbl/venv/bin/python
SRC=$D/adapt_eq2/it5; [ -f pass0.mesh ] || cp $D/../ard_skinad/bl/base.mesh pass0.mesh
for k in $(seq $1 $2); do
  $PY metric_interp_lin.py $SRC/in.mesh $SRC/in.sol pass$((k-1)).mesh in$k > interp$k.log 2>&1 || { echo "interp $k echoue"; exit 1; }
  printf "Parameters\n1\n1 Triangle 0.05 3.0 0.2\n" > in$k.mmg3d
  mmg3d_O3 in$k.mesh -sol in$k.sol ${MMGOPT:--hgrad 1.3} -out pass$k.mesh > mmg$k.log 2>&1 || { echo "mmg $k echoue"; tail -5 mmg$k.log; exit 1; }
  echo "$(date +%T) passe $k : $(cat interp$k.log) ; tets $(/usr/bin/grep -a -A1 '^Tetrahedra' pass$k.mesh | tail -1)" >> events.log
done
```

### 4b. metric_interp_lin.py — métrique it5 interpolée (log-euclidien)

Fichier : `ard_local_ns/ns_it5bl/mesh_B/metric_interp_lin.py`

```python
#!/usr/bin/env python3
"""Metrique source reportee sur un maillage cible par interpolation lineaire log-euclidienne dans le tetra source.
Usage : metric_interp_lin.py src.mesh src.sol cible.mesh out_base -> out_base.mesh/.sol"""
import sys, numpy as np
from scipy.spatial import cKDTree
def rdm(fn, keys):
    t = open(fn).read().split(); out = {}
    for k, w in keys:
        i = t.index(k); n = int(t[i+1]); out[k] = np.array(t[i+2:i+2+w*n], float).reshape(n, w)
    return out
Sm = rdm(sys.argv[1], [('Vertices',4),('Tetrahedra',5)]); S = Sm['Vertices'][:,:3]; ST = Sm['Tetrahedra'][:,:4].astype(int) - 1
t = open(sys.argv[2]).read().split(); k = t.index('SolAtVertices'); n = int(t[k+1]); M6 = np.array(t[k+4:k+4+6*n], float).reshape(n,6)
def full(a): return np.stack([np.stack([a[:,0],a[:,1],a[:,3]],-1), np.stack([a[:,1],a[:,2],a[:,4]],-1), np.stack([a[:,3],a[:,4],a[:,5]],-1)], 1)
w, Q = np.linalg.eigh(full(M6)); Lsrc = np.einsum('nij,nj,nkj->nik', Q, np.log(w), Q)   # log de la metrique source
Tm = rdm(sys.argv[3], [('Vertices',4),('Triangles',4),('Tetrahedra',5)]); V = Tm['Vertices'][:,:3]
X = S[ST]; cen = X.mean(1); A = np.linalg.inv(np.transpose(X[:,1:] - X[:,:1], (0,2,1)))
_, cand = cKDTree(cen).query(V, k=24)
has = np.zeros(len(V), bool); tt = np.zeros(len(V), int); bb = np.zeros((len(V), 4))
for c0 in range(0, len(V), 50000):
    sl = slice(c0, c0 + 50000); cd = cand[sl]
    lam = np.einsum('pkij,pkj->pki', A[cd], V[sl][:,None,:] - X[cd][:,:,0]); bar = np.concatenate([1 - lam.sum(-1, keepdims=True), lam], -1)
    ok = bar.min(-1) >= -1e-8; pk = np.argmax(ok, 1); r = np.arange(len(pk))
    has[sl] = ok.any(1); tt[sl] = cd[r, pk]; bb[sl] = bar[r, pk]
miss = np.where(~has)[0]
if len(miss):                                                                          # 2e recherche, plus large, pour les tetras etires
    _, cd = cKDTree(cen).query(V[miss], k=400)
    for c0 in range(0, len(miss), 2000):
        mm = miss[c0:c0 + 2000]; c2 = cd[c0:c0 + 2000]
        lam = np.einsum('pkij,pkj->pki', A[c2], V[mm][:,None,:] - X[c2][:,:,0]); bar = np.concatenate([1 - lam.sum(-1, keepdims=True), lam], -1)
        ok = bar.min(-1) >= -1e-8; pk = np.argmax(ok, 1); r = np.arange(len(pk))
        has[mm] = ok.any(1); tt[mm] = c2[r, pk]; bb[mm] = bar[r, pk]
bb = np.clip(bb, 0, None); bb /= bb.sum(1, keepdims=True)
L = np.einsum('pk,pkij->pij', bb, Lsrc[ST[tt]])
if (~has).any():
    _, jn = cKDTree(S).query(V[~has]); L[~has] = Lsrc[jn]                                  # hors du domaine source : sommet le plus proche
w, Q = np.linalg.eigh(L); M = np.einsum('nij,nj,nkj->nik', Q, np.exp(w), Q)
print("cible %d sommets ; localises %d ; repli plus proche sommet %d" % (len(V), has.sum(), (~has).sum()))
C = Tm['Tetrahedra'][:,:4].astype(int); Xc = V[C-1]; vol = np.linalg.det(Xc[:,1:]-Xc[:,:1]); neg = vol < 0; C[neg] = C[neg][:,[0,2,1,3]]
with open(sys.argv[4] + '.mesh','w') as f:
    f.write("MeshVersionFormatted 2\nDimension 3\nVertices\n%d\n" % len(V)); np.savetxt(f, np.c_[V, np.zeros(len(V))], fmt="%.17g %.17g %.17g %d")
    f.write("Triangles\n%d\n" % len(Tm['Triangles'])); np.savetxt(f, Tm['Triangles'].astype(int), fmt="%d")
    f.write("Tetrahedra\n%d\n" % len(C)); np.savetxt(f, np.c_[C, np.zeros(len(C))], fmt="%d")
    rq = np.where(Tm['Triangles'][:,3].astype(int) == 2)[0] + 1                                 # dessus de couche fige (interface conforme)
    f.write("RequiredTriangles\n%d\n" % len(rq)); np.savetxt(f, rq, fmt="%d"); f.write("End\n")
with open(sys.argv[4] + '.sol','w') as f:
    f.write("MeshVersionFormatted 2\nDimension 3\nSolAtVertices\n%d\n1 3\n" % len(V))
    np.savetxt(f, np.c_[M[:,0,0], M[:,0,1], M[:,1,1], M[:,0,2], M[:,1,2], M[:,2,2]], fmt="%.10g"); f.write("End\n")
```

### 5a. mesh2vtu.py — .mesh vers VTU pour contrôle

Fichier : `ard_local_ns/ns_it5bl/mesh_B/mesh2vtu.py`

```python
# tetras d un .mesh -> vtu avec ctype=4 ; usage : pvpython mesh2vtu.py in.mesh out.vtu
import sys, numpy as np, vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
L = open(sys.argv[1]).read().split('\n'); idx = {l.strip(): k for k, l in enumerate(L) if l.strip() in ('Vertices', 'Tetrahedra')}
k = idx['Vertices']; n = int(L[k + 1]); V = np.array(' '.join(L[k + 2:k + 2 + n]).split(), float).reshape(n, 4)[:, :3]
k = idx['Tetrahedra']; n = int(L[k + 1]); T = np.array(' '.join(L[k + 2:k + 2 + n]).split(), np.int64).reshape(n, 5)[:, :4] - 1
g = vtk.vtkUnstructuredGrid(); p = vtk.vtkPoints(); p.SetData(numpy_to_vtk(V, deep=1)); g.SetPoints(p)
ca = vtk.vtkCellArray(); ca.SetCells(n, numpy_to_vtkIdTypeArray(np.c_[np.full(n, 4), T].ravel(), deep=1)); g.SetCells(vtk.VTK_TETRA, ca)
a = numpy_to_vtk(np.full(n, 4, np.int32), deep=1); a.SetName('ctype'); g.GetCellData().AddArray(a)
w = vtk.vtkXMLUnstructuredGridWriter(); w.SetFileName(sys.argv[2]); w.SetInputData(g); w.Write(); print('ok', n)
```

### 5b. sl.py — coupe y=0

Fichier : `ard_local_ns/ns_it5bl/mesh_B/sl.py`

```python
import sys
from paraview.simple import *
r = XMLUnstructuredGridReader(FileName=[sys.argv[1]]); s = Slice(Input=r); s.SliceType.Origin = [0, 0, 0]; s.SliceType.Normal = [0, 1, 0]; s.Triangulatetheslice = 0
c = Clip(Input=s); c.ClipType = 'Box'; c.ClipType.Position = [-1.5, -1, -0.5]; c.ClipType.Length = [3.0, 2, 3.0]; c.Invert = 1; c.Crinkleclip = 0
SaveData(sys.argv[2], proxy=c)
```

### 6a. merge_layer.py — recollage prismes + tétraèdres

Fichier : `ard_skinad/bl/merge_layer.py`

```python
#!/usr/bin/env python3
"""Recolle la couche de prismes (bl_layer.npz) et les tetras mmg3d -nosurf (out.mesh : ref 2 = dessus de couche, ref 1 = sphere).
Usage (python avec scipy) : merge_layer.py bl_layer.npz out.mesh ard_tet_v2.msh"""
import sys, numpy as np
from scipy.spatial import cKDTree
d = np.load(sys.argv[1]); X = d['X']; Pr = d['Pr']; Tw = d['Tw']; Tt = d['Ttop']
t = open(sys.argv[2]).read().split(); o = {}
for k, w in (('Vertices',4),('Triangles',4),('Tetrahedra',5)):
    i = t.index(k); n = int(t[i+1]); o[k] = np.array(t[i+2:i+2+w*n], float).reshape(n, w)
Vm = o['Vertices'][:,:3]; Tm = o['Triangles'][:,:3].astype(int)-1; tr = o['Triangles'][:,3].astype(int); Em = o['Tetrahedra'][:,:4].astype(int)-1
top = np.unique(Tt); im = np.unique(Tm[tr==2])
dist, j = cKDTree(X[top]).query(Vm[im])
print("interface : %d noeuds couche, %d noeuds mmg ; ecart max %.2e" % (len(top), len(im), dist.max()))
assert len(im) == len(top) and dist.max() < 1e-8 and len(np.unique(j)) == len(j), "interface non conforme"
nm = np.full(len(Vm), -1); nm[im] = top[j]; rest = np.setdiff1d(np.arange(len(Vm)), im); nm[rest] = len(X) + np.arange(len(rest))
XX = np.r_[X, Vm[rest]]
ftop = {tuple(sorted(f)) for f in Tt}; miss = sum(tuple(sorted(f)) not in ftop for f in nm[Tm[tr==2]])
print("triangles d interface sans face de prisme : %d / %d" % (miss, (tr==2).sum())); assert miss == 0
E = nm[Em]; Ts = nm[Tm[tr==1]]; Y = XX[E]; v = np.linalg.det(Y[:,1:]-Y[:,:1]); E[v<0] = E[v<0][:,[0,2,1,3]]
print("noeuds %d : tetras %d (volumes nuls %d), prismes %d, paroi %d, sphere %d" % (len(XX), len(E), (v==0).sum(), len(Pr), len(Tw), len(Ts)))
with open(sys.argv[3], "w") as f:
    f.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n3\n2 1 "side_surf"\n2 2 "wall_surf"\n3 3 "fluid"\n$EndPhysicalNames\n')
    f.write("$Nodes\n%d\n" % len(XX)); np.savetxt(f, np.c_[np.arange(1, len(XX)+1), XX], fmt="%d %.17g %.17g %.17g")
    blocks = [(Ts,2,1), (Tw,2,2), (Pr,6,3), (E,4,3)]
    f.write("$EndNodes\n$Elements\n%d\n" % sum(len(b[0]) for b in blocks)); k = 1
    for c, ty, ph in blocks:
        ids = np.arange(k, k+len(c)); k += len(c)
        np.savetxt(f, np.c_[ids, np.full(len(c),ty), np.full(len(c),2), np.full(len(c),ph), np.full(len(c),ph), c+1], fmt="%d")
    f.write("$EndElements\n")
print("ecrit", sys.argv[3])
```

### 6b. spy.sh — python de SALOME (scipy)

Fichier : `ard_skinad/spy.sh`

```bash
#!/bin/bash
# python de SALOME (scipy) hors session
B=/home/delmasv/SALOME-9.15.0/BINARIES-CO7
export LD_LIBRARY_PATH=$B/Python/lib:$B/system_dep:$B/openblas/lib:$B/lapack/lib:${LD_LIBRARY_PATH:-}
exec $B/Python/bin/python3.9 "$@"
```
