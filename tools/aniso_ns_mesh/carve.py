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
