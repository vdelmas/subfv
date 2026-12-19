#!/usr/bin/env python3
"""Convertit une sortie mmg3d (.mesh Medit) en .msh 2.2 avec les groupes physiques de subfvns
(ref 1 -> side_surf, ref 2 -> wall_surf, ref 3 -> outflow_surf, volume -> fluid), puis gmsh le passe en msh 4.1.
Affiche la qualite euclidienne (rapport de rayons) et l anisotropie (arete max / hauteur min).

Usage : python3 mesh_to_msh.py <in.mesh> <out.msh>
"""
import subprocess
import sys

import numpy as np

NAMES = {1: "side_surf", 2: "wall_surf", 3: "outflow_surf"}


def read_medit(fn):
    toks = open(fn).read().split()
    i, out = 0, {}
    while i < len(toks):
        k = toks[i]
        if k in ("Vertices", "Triangles", "Tetrahedra"):
            n = int(toks[i + 1]); w = {"Vertices": 4, "Triangles": 4, "Tetrahedra": 5}[k]
            out[k] = np.array(toks[i + 2:i + 2 + n * w], dtype=float).reshape(n, w)
            i += 2 + n * w
        else:
            i += 1
    return out


def main():
    m = read_medit(sys.argv[1])
    P = m["Vertices"][:, :3]
    T = m["Triangles"][:, :3].astype(np.int64); tref = m["Triangles"][:, 3].astype(int)
    E = m["Tetrahedra"][:, :4].astype(np.int64)
    if not set(np.unique(tref)) <= set(NAMES):
        raise RuntimeError("references de triangles inattendues : %s" % np.unique(tref))
    X = P[E - 1]; D = X[:, 1:] - X[:, :1]; v = np.linalg.det(D) / 6
    fa = [(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)]
    A = sum(np.linalg.norm(np.cross(X[:, j] - X[:, i], X[:, k] - X[:, i]), axis=1) / 2 for i, j, k in fa)
    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    lmax = np.max([np.linalg.norm(X[:, a] - X[:, b], axis=1) for a, b in edges], axis=0)
    hmin = 3 * np.abs(v) / np.max([np.linalg.norm(np.cross(X[:, j] - X[:, i], X[:, k] - X[:, i]), axis=1) / 2
                                   for i, j, k in fa], axis=0)
    rin = 3 * np.abs(v) / A
    a, b, c = D[:, 0], D[:, 1], D[:, 2]
    num = np.linalg.norm((a * a).sum(1)[:, None] * np.cross(b, c) + (b * b).sum(1)[:, None] * np.cross(c, a)
                         + (c * c).sum(1)[:, None] * np.cross(a, b), axis=1)
    q = 3 * rin / (num / (12 * np.abs(v)))
    asp = lmax / hmin
    print("sommets %d, tetras %d, triangles %d (paroi %d, sphere %d, sortie %d) ; volumes <= 0 : %d"
          % (len(P), len(E), len(T), (tref == 2).sum(), (tref == 1).sum(), (tref == 3).sum(), (v <= 0).sum()))
    print("rapport de rayons min %.3g p1 %.3g med %.3g ; anisotropie med %.1f p99 %.1f max %.1f"
          % (q.min(), np.percentile(q, 1), np.median(q), np.median(asp), np.percentile(asp, 99), asp.max()))
    # orientation positive
    neg = v < 0
    E[neg] = E[neg][:, [0, 2, 1, 3]]
    out = sys.argv[2]
    tmp = out + ".v2.msh"
    with open(tmp, "w") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n4\n")
        f.write('2 1 "side_surf"\n2 2 "wall_surf"\n2 3 "outflow_surf"\n3 4 "fluid"\n$EndPhysicalNames\n')
        f.write("$Nodes\n%d\n" % len(P))
        np.savetxt(f, np.c_[np.arange(1, len(P) + 1), P], fmt="%d %.17g %.17g %.17g")
        f.write("$EndNodes\n$Elements\n%d\n" % (len(T) + len(E)))
        ids = np.arange(1, len(T) + 1)
        np.savetxt(f, np.c_[ids, np.full(len(T), 2), np.full(len(T), 2), tref, tref, T], fmt="%d")
        ids = np.arange(len(T) + 1, len(T) + len(E) + 1)
        np.savetxt(f, np.c_[ids, np.full(len(E), 4), np.full(len(E), 2), np.full(len(E), 4),
                            np.full(len(E), 4), E], fmt="%d")
        f.write("$EndElements\n")
    subprocess.run(["gmsh", "-0", tmp, "-format", "msh41", "-o", out], check=True,
                   stdout=subprocess.DEVNULL)
    print("ecrit", out)


if __name__ == "__main__":
    main()
