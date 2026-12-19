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
