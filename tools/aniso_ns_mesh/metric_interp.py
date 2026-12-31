#!/usr/bin/env python3
"""Metrique d une solution (in.mesh/in.sol de make_metric) reportee au plus proche sommet sur un maillage cible.
Usage (python avec scipy) : metric_interp.py src.mesh src.sol cible.mesh out_base   -> out_base.mesh/.sol (refs : 1 sphere, 2 dessus couche)"""
import sys, numpy as np
from scipy.spatial import cKDTree
def rdm(fn, keys):
    t = open(fn).read().split(); out = {}
    for k, w in keys:
        i = t.index(k); n = int(t[i+1]); out[k] = np.array(t[i+2:i+2+w*n], float).reshape(n, w)
    return out
S = rdm(sys.argv[1], [('Vertices',4)])['Vertices'][:,:3]
t = open(sys.argv[2]).read().split(); k = t.index('SolAtVertices'); n = int(t[k+1]); M = np.array(t[k+4:k+4+6*n], float).reshape(n,6)
Tm = rdm(sys.argv[3], [('Vertices',4),('Triangles',4),('Tetrahedra',5)])
V = Tm['Vertices'][:,:3]; d, j = cKDTree(S).query(V)
print("cible %d sommets ; distance au sommet source : med %.2e max %.2e" % (len(V), np.median(d), d.max()))
C = Tm['Tetrahedra'][:,:4].astype(int); X = V[C-1]; vol = np.linalg.det(X[:,1:]-X[:,:1]); neg = vol < 0; C[neg] = C[neg][:,[0,2,1,3]]
with open(sys.argv[4] + '.mesh','w') as f:
    f.write("MeshVersionFormatted 2\nDimension 3\nVertices\n%d\n" % len(V)); np.savetxt(f, np.c_[V, np.zeros(len(V))], fmt="%.17g %.17g %.17g %d")
    f.write("Triangles\n%d\n" % len(Tm['Triangles'])); np.savetxt(f, Tm['Triangles'].astype(int), fmt="%d")
    f.write("Tetrahedra\n%d\n" % len(C)); np.savetxt(f, np.c_[C, np.zeros(len(C))], fmt="%d"); f.write("End\n")
with open(sys.argv[4] + '.sol','w') as f:
    f.write("MeshVersionFormatted 2\nDimension 3\nSolAtVertices\n%d\n1 3\n" % len(V)); np.savetxt(f, M[j], fmt="%.10g"); f.write("End\n")
