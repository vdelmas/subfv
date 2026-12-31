#!/usr/bin/env python3
"""Domaine double ellipsoide : demi-sphere (x <= X_OUT) moins le corps, sortie = plan du culot.
Peau quad (h_arete + g*d pres des aretes vives paroi/paroi, courbure, h_loin), sphere a h_sph, couronne de sortie h_loin + 0.15*d.
Ecrit <out>_quad.msh (quads paroi) et <out>.msh (tout triangles, une surface discrete par groupe) : side_surf=1, wall_surf=2, outflow_surf=3.
Usage : venv/bin/python domain_skin.py body.brep R h_arete g h_loin n_courbure h_sph out"""
import sys, math, numpy as np, gmsh
fb, R, he, g, hf, nc, hs, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7]), sys.argv[8]
X_OUT, ANG = 0.0571, 15.0
import os; ALGO_W = int(os.environ.get("ALGO_W", "6"))  # algorithme 2D des faces ellipsoidales
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.option.setNumber("General.NumThreads", 4)
body = gmsh.model.occ.importShapes(fb); bv = [e for e in body if e[0] == 3]
sph = gmsh.model.occ.addSphere(X_OUT, 0, 0, R); box = gmsh.model.occ.addBox(X_OUT, -2*R, -2*R, 4*R, 4*R, 4*R)
hemi, _ = gmsh.model.occ.cut([(3, sph)], [(3, box)])
dom, _ = gmsh.model.occ.cut(hemi, bv); gmsh.model.occ.synchronize()
W, O, S = [], [], []
for d, t in gmsh.model.getEntities(2):
    b = gmsh.model.getBoundingBox(2, t)
    if b[0] > X_OUT - 1e-6: O.append(t)
    elif max(abs(v) for v in b) > 0.9*R: S.append(t)
    else: W.append(t)
print("faces : paroi %d, sphere %s, sortie %s" % (len(W), S, O))
sharp = []
for c in [t for d, t in gmsh.model.getEntities(1)]:
    up, _ = gmsh.model.getAdjacencies(1, c)
    if len(up) != 2 or not all(s in W for s in up): continue
    lo, hi = gmsh.model.getParametrizationBounds(1, c); amax = 0
    for t in np.linspace(lo[0], hi[0], 7)[1:-1]:
        x = gmsh.model.getValue(1, c, [t]); ns = []
        for s in up:
            _, uv = gmsh.model.getClosestPoint(2, s, x); n = np.array(gmsh.model.getNormal(s, uv)); ns.append(n/np.linalg.norm(n))
        amax = max(amax, math.degrees(math.acos(min(1, abs(ns[0] @ ns[1])))))
    if amax > ANG: sharp.append(c)
base = [t for d, t in gmsh.model.getBoundary([(2, s) for s in O], oriented=False) if abs(gmsh.model.getBoundingBox(1, t)[4]) < 0.5*R]
print("aretes vives paroi/paroi : %d ; contour du culot : %d courbes" % (len(sharp), len(base)))
f = gmsh.model.mesh.field
f.add("Distance", 1); f.setNumbers(1, "CurvesList", sharp); f.setNumber(1, "Sampling", 400)
f.add("Threshold", 2); f.setNumber(2, "InField", 1); f.setNumber(2, "SizeMin", he); f.setNumber(2, "SizeMax", hs)
f.setNumber(2, "DistMin", 0); f.setNumber(2, "DistMax", (hs - he)/g)
f.add("Distance", 3); f.setNumbers(3, "CurvesList", base); f.setNumber(3, "Sampling", 400)
f.add("MathEval", 4); f.setString(4, "F", "%g + 0.15*F3" % hf)
f.add("Restrict", 5); f.setNumber(5, "InField", 4); f.setNumbers(5, "SurfacesList", O + S); f.setNumbers(5, "CurvesList", base)
WC = sorted({t for d, t in gmsh.model.getBoundary([(2, s) for s in W], combined=False, oriented=False)})
f.add("MathEval", 7); f.setString(7, "F", "%g" % hf)
f.add("Restrict", 6); f.setNumber(6, "InField", 7); f.setNumbers(6, "SurfacesList", W); f.setNumbers(6, "CurvesList", WC)
f.add("Min", 99); f.setNumbers(99, "FieldsList", [2, 5, 6]); f.setAsBackgroundMesh(99)
for k, v in (("Mesh.MeshSizeFromPoints", 0), ("Mesh.MeshSizeExtendFromBoundary", 0), ("Mesh.MeshSizeFromCurvature", nc),
             ("Mesh.MeshSizeMax", hs), ("Mesh.MeshSizeMin", he), ("Mesh.Algorithm", 6)):
    gmsh.option.setNumber(k, v)
# paroi : quads (Frontal-Delaunay for Quads sur les ellipsoides, Frontal-Delaunay + recombinaison sur l arriere-corps)
for s in W:
    b = gmsh.model.getBoundingBox(2, s)
    gmsh.model.mesh.setAlgorithm(2, s, ALGO_W if b[0] < -1e-6 else 6); gmsh.model.mesh.setRecombine(2, s)
gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 1)
gmsh.model.mesh.generate(2)
for nm, L in (("side_surf", S), ("wall_surf", W), ("outflow_surf", O)):
    gmsh.model.addPhysicalGroup(2, L, {"side_surf": 1, "wall_surf": 2, "outflow_surf": 3}[nm], nm)
nq = nt = 0
for s in W:
    ty, tg, _ = gmsh.model.mesh.getElements(2, s)
    for t, e in zip(ty, tg): nq += len(e) if t == 3 else 0; nt += len(e) if t == 2 else 0
q = np.concatenate([gmsh.model.mesh.getElementQualities(np.concatenate(gmsh.model.mesh.getElements(2, s)[1]), "minSICN") for s in W])
print("paroi : quads %d, triangles %d ; SICN min %.3f, < 0.1 : %d, < 0.3 : %d" % (nq, nt, q.min(), (q < 0.1).sum(), (q < 0.3).sum()))
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2); gmsh.write(out + "_quad.msh"); gmsh.write(out + "_quad.vtk")
# version triangles (petite diagonale) pour les maillages Euler
tags, X, _ = gmsh.model.mesh.getNodes(); X = X.reshape(-1, 3); gi = {t: i for i, t in enumerate(tags)}
F = {}
for nm, r, L in (("side_surf", 1, S), ("wall_surf", 2, W), ("outflow_surf", 3, O)):
    T = []
    for s in L:
        ty, _, en = gmsh.model.mesh.getElements(2, s)
        for t, e in zip(ty, en):
            e = np.vectorize(gi.get)(e)
            if t == 2: T.append(e.reshape(-1, 3))
            if t == 3:
                qd = e.reshape(-1, 4); a = np.linalg.norm(X[qd[:, 0]]-X[qd[:, 2]], axis=1) <= np.linalg.norm(X[qd[:, 1]]-X[qd[:, 3]], axis=1)
                T += [np.where(a[:, None], qd[:, [0, 1, 2]], qd[:, [0, 1, 3]]), np.where(a[:, None], qd[:, [0, 2, 3]], qd[:, [1, 2, 3]])]
    F[r] = np.concatenate(T)
gmsh.finalize()
A = np.concatenate(list(F.values())); e = np.sort(np.r_[A[:, [0, 1]], A[:, [1, 2]], A[:, [2, 0]]], 1); _, c = np.unique(e, axis=0, return_counts=True)
print("surface fermee : aretes non partagees par 2 : %d ; triangles sphere %d, paroi %d, sortie %d" % ((c != 2).sum(), len(F[1]), len(F[2]), len(F[3])))
u = np.unique(A); m = -np.ones(len(X), int); m[u] = np.arange(len(u))
with open(out + ".msh", "w") as fo:
    fo.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n3\n2 1 "side_surf"\n2 2 "wall_surf"\n2 3 "outflow_surf"\n$EndPhysicalNames\n')
    fo.write("$Nodes\n%d\n" % len(u)); np.savetxt(fo, np.c_[np.arange(1, len(u)+1), X[u]], fmt="%d %.17g %.17g %.17g"); fo.write("$EndNodes\n")
    fo.write("$Elements\n%d\n" % len(A)); k = 0
    for r in (1, 2, 3):
        T = m[F[r]]; n = len(T); np.savetxt(fo, np.c_[np.arange(k+1, k+n+1), np.full(n, 2), np.full(n, 2), np.full(n, r), np.full(n, r), T+1], fmt="%d"); k += n
    fo.write("$EndElements\n")
