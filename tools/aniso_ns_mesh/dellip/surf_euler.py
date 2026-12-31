#!/usr/bin/env python3
"""Peau quad (msh) -> triangles (petite diagonale) + sphere exterieure -> surf.msh (side_surf=1, wall_surf=2) pour vol.geo.
Usage : venv/bin/python surf_euler.py de_skin.msh xc R h_sphere surf.msh"""
import sys, numpy as np, gmsh
fn, xc, R, hs, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.open(fn)
tags, X, _ = gmsh.model.mesh.getNodes(); X = X.reshape(-1, 3); g = {t: i for i, t in enumerate(tags)}
T = []
for d, s in gmsh.model.getEntities(2):
    ty, et, en = gmsh.model.mesh.getElements(2, s)
    for t, e in zip(ty, en):
        e = np.vectorize(g.get)(e)
        if t == 2: T.append(e.reshape(-1, 3))
        if t == 3:
            q = e.reshape(-1, 4); d02 = np.linalg.norm(X[q[:, 0]]-X[q[:, 2]], axis=1); d13 = np.linalg.norm(X[q[:, 1]]-X[q[:, 3]], axis=1)
            a = d02 <= d13
            T += [np.where(a[:, None], q[:, [0, 1, 2]], q[:, [0, 1, 3]]), np.where(a[:, None], q[:, [0, 2, 3]], q[:, [1, 2, 3]])]
T = np.concatenate(T); gmsh.finalize()
u = np.unique(T); m = -np.ones(len(X), int); m[u] = np.arange(len(u)); X = X[u]; T = m[T]
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.occ.addSphere(xc, 0, 0, R); gmsh.model.occ.synchronize()
gmsh.option.setNumber("Mesh.MeshSizeMin", hs); gmsh.option.setNumber("Mesh.MeshSizeMax", hs); gmsh.model.mesh.generate(2)
tg, Y, _ = gmsh.model.mesh.getNodes(); Y = Y.reshape(-1, 3); h = {t: i for i, t in enumerate(tg)}
S = np.vectorize(h.get)(np.concatenate([gmsh.model.mesh.getElements(2, s)[2][0] for d, s in gmsh.model.getEntities(2)]).reshape(-1, 3))
gmsh.finalize()
for nm, A in (("peau", T), ("sphere", S)):
    e = np.sort(np.r_[A[:, [0, 1]], A[:, [1, 2]], A[:, [2, 0]]], 1); _, c = np.unique(e, axis=0, return_counts=True)
    print(nm, len(A), "triangles, aretes non partagees par 2 :", (c != 2).sum())
P = np.r_[X, Y]; S = S + len(X)
with open(out, "w") as f:
    f.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n2\n2 1 "side_surf"\n2 2 "wall_surf"\n$EndPhysicalNames\n')
    f.write("$Nodes\n%d\n" % len(P)); np.savetxt(f, np.c_[np.arange(1, len(P)+1), P], fmt="%d %.17g %.17g %.17g"); f.write("$EndNodes\n")
    f.write("$Elements\n%d\n" % (len(T)+len(S))); k = 0
    for A, r in ((T, 2), (S, 1)):
        n = len(A); np.savetxt(f, np.c_[np.arange(k+1, k+n+1), np.full(n, 2), np.full(n, 2), np.full(n, r), np.full(n, r), A+1], fmt="%d"); k += n
    f.write("$EndElements\n")
