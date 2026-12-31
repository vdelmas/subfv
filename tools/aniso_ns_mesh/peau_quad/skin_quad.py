#!/usr/bin/env python3
"""Peau quad-dominante ARD / PRE-X : taille h_arete + g*d pres des aretes vives (diedre > ANG), courbure (n elements par tour), h_loin.
Usage : venv/bin/python skin_quad.py <ard|prex|dellip> h_arete g h_loin n_courbure algo(8|11) sortie"""
import sys, math, numpy as np, gmsh
case, he, g, hf, nc, algo, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
ANG = 15.0
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 1); gmsh.option.setNumber("General.NumThreads", 4)
if case == "ard":
    gmsh.open("ard_body.geo")
elif case == "dellip":
    gmsh.open("../dellip/body.brep")
else:
    gmsh.option.setNumber("Geometry.OCCScaling", 0.001); gmsh.merge("../subfv/test/prex/PREX_salome.brep")
gmsh.model.occ.synchronize() if case == "prex" else None
S = [t for d, t in gmsh.model.getEntities(2)]; C = [t for d, t in gmsh.model.getEntities(1)]
sharp = []; ang_of = {}
for c in C:
    up, _ = gmsh.model.getAdjacencies(1, c)
    if len(up) != 2: continue
    lo, hi = gmsh.model.getParametrizationBounds(1, c); amax = 0
    for t in np.linspace(lo[0], hi[0], 7)[1:-1]:
        x = gmsh.model.getValue(1, c, [t]); ns = []
        for s in up:
            _, uv = gmsh.model.getClosestPoint(2, s, x); n = np.array(gmsh.model.getNormal(s, uv)); ns.append(n/np.linalg.norm(n))
        amax = max(amax, math.degrees(math.acos(min(1, abs(ns[0] @ ns[1])))))
    ang_of[c] = amax
    if amax > ANG: sharp.append(c)
L = sum(gmsh.model.occ.getMass(1, c) for c in sharp) if case != "ard" else None
print("courbes %d, surfaces %d ; aretes vives (> %g deg) : %d" % (len(C), len(S), ANG, len(sharp)))
f = gmsh.model.mesh.field
f.add("Distance", 1); f.setNumbers(1, "CurvesList", sharp); f.setNumber(1, "Sampling", 400)
f.add("Threshold", 2); f.setNumber(2, "InField", 1); f.setNumber(2, "SizeMin", he); f.setNumber(2, "SizeMax", hf)
f.setNumber(2, "DistMin", 0); f.setNumber(2, "DistMax", (hf - he)/g)
import os
fl = [2]
if "H_REAR" in os.environ:  # "xmin:h" : aretes vives dont le centre est en x > xmin (volets, culot) a la taille h, meme gradient g
    vr = [float(v) for v in os.environ["H_REAR"].split(":")]; xr, hr = vr[0], vr[1]; gr = vr[2] if len(vr) > 2 else g  # "xmin:h[:g]"
    rear = [c for c in sharp if 0.5 * (gmsh.model.getBoundingBox(1, c)[0] + gmsh.model.getBoundingBox(1, c)[3]) > xr]
    f.add("Distance", 3); f.setNumbers(3, "CurvesList", rear); f.setNumber(3, "Sampling", 800)
    f.add("Threshold", 4); f.setNumber(4, "InField", 3); f.setNumber(4, "SizeMin", hr); f.setNumber(4, "SizeMax", hf)
    f.setNumber(4, "DistMin", 0); f.setNumber(4, "DistMax", (hf - hr)/gr)
    fl.append(4); print("aretes vives arriere (x > %g) : %d, h = %g" % (xr, len(rear), hr))
if "H_HINGE" in os.environ:  # "xmin:h[:g]" : aretes a diedre entre 10 deg et ANG (charnieres des volets, 15 deg), x > xmin, taille h, gradient g (defaut : celui des aretes)
    vh = [float(v) for v in os.environ["H_HINGE"].split(":")]; xh, hh = vh[0], vh[1]; gh = vh[2] if len(vh) > 2 else g
    hinge = [c for c in C if c not in sharp and ang_of.get(c, 0) > 10.0 and 0.5 * (gmsh.model.getBoundingBox(1, c)[0] + gmsh.model.getBoundingBox(1, c)[3]) > xh]
    f.add("Distance", 5); f.setNumbers(5, "CurvesList", hinge); f.setNumber(5, "Sampling", 1600)
    f.add("Threshold", 6); f.setNumber(6, "InField", 5); f.setNumber(6, "SizeMin", hh); f.setNumber(6, "SizeMax", hf)
    f.setNumber(6, "DistMin", 0); f.setNumber(6, "DistMax", (hf - hh)/gh)
    fl.append(6); print("charnieres (10 < diedre <= %g deg, x > %g) : %s, h = %g, gradient %g" % (ANG, xh, hinge, hh, gh))
for typ, key in (("Sphere", "H_FRONT"), ("Torus", "H_SHOULDER")):  # tailles imposees par type de face (ARD : calotte, epaule)
    if key in os.environ:
        ss = [s for s in S if gmsh.model.getType(2, s) == typ]; k = 10 + len(fl)
        f.add("Constant", k); f.setNumber(k, "VIn", float(os.environ[key])); f.setNumber(k, "VOut", 1e22); f.setNumbers(k, "SurfacesList", ss)
        fl.append(k); print("%s : faces %s, h = %s" % (typ, ss, os.environ[key]))
f.add("Min", 99); f.setNumbers(99, "FieldsList", fl); f.setAsBackgroundMesh(99)
for k, v in (("Mesh.MeshSizeFromPoints", 0), ("Mesh.MeshSizeExtendFromBoundary", 0), ("Mesh.MeshSizeFromCurvature", nc),
             ("Mesh.MeshSizeMax", hf), ("Mesh.MeshSizeMin", min([he] + [float(os.environ[k].split(":")[1]) for k in ("H_REAR", "H_HINGE") if k in os.environ])), ("Mesh.Algorithm", algo)):
    gmsh.option.setNumber(k, v)
if algo == 8:
    gmsh.option.setNumber("Mesh.RecombineAll", 1); gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 1)
if "TORUS_ALGO" in os.environ:
    for s_ in S:
        if gmsh.model.getType(2, s_) == "Torus": gmsh.model.mesh.setAlgorithm(2, s_, int(os.environ["TORUS_ALGO"]))
if "ALGO_FACES" in os.environ:  # "1,4,5:6" : algorithme 2D impose sur ces faces
    fs, al = os.environ["ALGO_FACES"].split(":")
    for s_ in fs.split(","): gmsh.model.mesh.setAlgorithm(2, int(s_), int(al))
gmsh.model.mesh.generate(2)
if algo == 8: gmsh.model.mesh.optimize("Laplace2D")
nt = nq = 0
for d, s in gmsh.model.getEntities(2):
    ty, tags, _ = gmsh.model.mesh.getElements(2, s)
    for t, tg in zip(ty, tags):
        if t == 2: nt += len(tg)
        if t == 3: nq += len(tg)
print("RESULTAT %s : quads %d, triangles %d (%.1f %% de quads en nombre)" % (out, nq, nt, 100*nq/max(1, nq+nt)))
gmsh.write(out + ".msh"); gmsh.write(out + ".vtk")
gmsh.finalize()
