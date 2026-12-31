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
