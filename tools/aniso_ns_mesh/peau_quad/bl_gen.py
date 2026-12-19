#!/usr/bin/env python3
"""Couche limite extrudee sur une peau quad/tri (gmsh .msh) : hexas sur les quads, prismes sur les triangles.
Normales : moyenne angulaire, rendues visibles (n.n_f) aux aretes vives, melangees vers celles des aretes sur W.
Epaisseur reduite localement (1re maille h1 gardee) tant qu un tetra de coin est retourne.
Usage : bl_gen.py peau.msh h1 ratio n W out.npz"""
import sys, numpy as np, gmsh
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree
skin, h1, r0, n, W, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.open(skin)
tags, X, _ = gmsh.model.mesh.getNodes(); X = X.reshape(-1, 3)
idx = np.zeros(tags.max() + 1, int); idx[tags] = np.arange(len(tags))
F = [idx[gmsh.model.mesh.getElementsByType(3)[1].reshape(-1, 4)] if len(gmsh.model.mesh.getElementsByType(3)[0]) else np.zeros((0, 4), int),
     idx[gmsh.model.mesh.getElementsByType(2)[1].reshape(-1, 3)]]
gmsh.finalize()
used = np.unique(np.r_[F[0].ravel(), F[1].ravel()]); g = -np.ones(len(X), int); g[used] = np.arange(len(used)); X = X[used]; F = [g[f] for f in F]
nv = len(X); faces = [list(f) for f in F[0]] + [list(f) for f in F[1]]; nf = len(faces)
print("peau : %d noeuds, %d quads, %d triangles" % (nv, len(F[0]), len(F[1])))

# orientation coherente (parcours en largeur) puis normales sortantes (volume > 0)
ed = {}
for k, f in enumerate(faces):
    for j in range(len(f)):
        a, b = f[j], f[(j + 1) % len(f)]; ed.setdefault((min(a, b), max(a, b)), []).append((k, a < b))
bad = [e for e, l in ed.items() if len(l) != 2]
print("aretes non partagees par exactement 2 faces : %d" % len(bad))
nb = [[] for _ in range(nf)]
for l in ed.values():
    if len(l) == 2: (k1, s1), (k2, s2) = l; nb[k1].append((k2, s1 == s2)); nb[k2].append((k1, s1 == s2))
flip = np.zeros(nf, bool); seen = np.zeros(nf, bool); ncomp = 0
for s in range(nf):
    if seen[s]: continue
    ncomp += 1; seen[s] = True; st = [s]
    while st:
        k = st.pop()
        for k2, same in nb[k]:
            if not seen[k2]: seen[k2] = True; flip[k2] = flip[k] ^ same; st.append(k2)
faces = [f[::-1] if fl else f for f, fl in zip(faces, flip)]
Q = np.array([f for f in faces if len(f) == 4], int).reshape(-1, 4); T3 = np.array([f for f in faces if len(f) == 3], int).reshape(-1, 3)
def area(Q, T3):
    aq = 0.5 * np.cross(X[Q[:, 2]] - X[Q[:, 0]], X[Q[:, 3]] - X[Q[:, 1]]); at = 0.5 * np.cross(X[T3[:, 1]] - X[T3[:, 0]], X[T3[:, 2]] - X[T3[:, 0]])
    return np.r_[aq, at], np.r_[X[Q].mean(1), X[T3].mean(1)]
import os
OPEN_X = float(os.environ["OPEN_X"]) if "OPEN_X" in os.environ else None  # peau ouverte sur le plan x = OPEN_X (sortie)
Av, C = area(Q, T3); vol = (Av * C).sum() / 3
if OPEN_X is not None: vol = (Av * (C - X.mean(0))).sum()  # peau ouverte : normales opposees au centre des noeuds
if vol < 0: Q = Q[:, ::-1]; T3 = T3[:, ::-1]; Av, C = area(Q, T3); vol = -vol
# quads non convexes (coin rentrant) : coupes en 2 triangles par la diagonale du coin rentrant
nq = Av[:len(Q)] / np.linalg.norm(Av[:len(Q)], axis=1)[:, None]
def _sn(j):
    u = X[Q[:, (j + 1) % 4]] - X[Q[:, j]]; v = X[Q[:, (j - 1) % 4]] - X[Q[:, j]]
    return (np.cross(u, v) * nq).sum(1) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1)
cv = np.stack([_sn(j) for j in range(4)], 1)  # sinus signe du coin : <= 0.05 = rentrant ou plat
nc = (cv <= 0.05).any(1)
import os
if os.environ.get("THIN_FROM"):  # quads touchant une colonne amincie au passage precedent (+ 1 couronne) -> triangles
    d0 = np.load(os.environ["THIN_FROM"]); Xp = d0['X'][:int(d0['nv'])]; th = d0['Tn'] < d0['Tn'].max() * (1 - 1e-9)
    dd_, jj_ = cKDTree(Xp).query(X); thin = th[jj_] & (dd_ < 1e-12)
    for _ in range(int(os.environ.get("THIN_RING", 1))): thin = thin | (np.bincount(Q[thin[Q].any(1)].ravel(), minlength=len(X)) > 0)
    print("quads touchant une colonne amincie (couronne %s) : %d" % (os.environ.get("THIN_RING", 1), (thin[Q].any(1) & ~nc).sum()))
    nc |= thin[Q].any(1)
nc = np.flatnonzero(nc)
if len(nc):
    j = np.argmin(cv[nc], 1); R = np.stack([np.roll(Q[nc[k]], -j[k]) for k in range(len(nc))]).reshape(-1, 4)
    T3 = np.r_[T3, R[:, [0, 1, 2]], R[:, [0, 2, 3]]]; Q = np.delete(Q, nc, 0); Av, C = area(Q, T3)
print("quads a coin rentrant ou plat coupes en triangles : %d" % len(nc))
print("composantes %d, volume enferme %.5g m3" % (ncomp, vol) if OPEN_X is None else "composantes %d (peau ouverte)" % ncomp)
FL = [Q, T3]; nfac = Av / np.linalg.norm(Av, axis=1)[:, None]
# paires (noeud, face) et angle au coin
pn, pf, pa = [], [], []; off = 0
for E in FL:
    k = E.shape[1]
    for j in range(k):
        a, b, c = E[:, j], E[:, (j + 1) % k], E[:, (j - 1) % k]
        u = X[b] - X[a]; v = X[c] - X[a]
        pn.append(a); pf.append(off + np.arange(len(E))); pa.append(np.arccos(np.clip((u * v).sum(1) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1), -1, 1)))
    off += len(E)
pn, pf, pa = np.concatenate(pn), np.concatenate(pf), np.concatenate(pa)
N0 = np.zeros((nv, 3)); np.add.at(N0, pn, pa[:, None] * nfac[pf]); N0 /= np.linalg.norm(N0, axis=1)[:, None]
dmin = lambda N: np.minimum.reduceat(((N[pn] * nfac[pf]).sum(1))[o], st0)
o = np.argsort(pn, kind="stable"); st0 = np.r_[0, np.flatnonzero(np.diff(pn[o])) + 1]
# aretes vives : ecart > 15 deg entre la normale moyenne et une face voisine
sharp = dmin(N0) < np.cos(np.radians(7.5))
def visible(N, it=200, c=0.95):
    for _ in range(it):
        d = (N[pn] * nfac[pf]).sum(1); v = d < c
        if not v.any(): break
        dN = np.zeros_like(N); np.add.at(dN, pn[v], 0.1 * (c - d[v])[:, None] * nfac[pf[v]]); N = N + dN; N /= np.linalg.norm(N, axis=1)[:, None]
    return N
N1 = visible(N0.copy())
print("noeuds d arete vive : %d ; min n.n_f moyenne %.3f -> visible %.3f" % (sharp.sum(), dmin(N0).min(), dmin(N1).min()))
# melange vers les normales d arete sur W
js = np.flatnonzero(sharp); tr = cKDTree(X[js]); N = N1.copy()
lst = tr.query_ball_point(X, W)
for i in range(nv):
    if sharp[i] or not lst[i]: continue
    j = js[lst[i]]; d = np.linalg.norm(X[j] - X[i], axis=1); w = (1 - d / W) ** 2 * np.maximum(N1[j] @ N1[i], 0); nb_ = (w[:, None] * N1[j]).sum(0)
    if w.sum() == 0 or np.linalg.norm(nb_) < 1e-3 * w.sum(): continue
    a = 1 - d[w > 0].min() / W; N[i] = a * nb_ / np.linalg.norm(nb_) + (1 - a) * N1[i]
N /= np.linalg.norm(N, axis=1)[:, None]; N = visible(N, 50, 0.3)
if OPEN_X is not None:  # colonnes du contour de sortie dans le plan
    onp = np.abs(X[:, 0] - OPEN_X) < 1e-9; N[onp, 0] = 0; N /= np.linalg.norm(N, axis=1)[:, None]
    print("noeuds sur le plan de sortie : %d ; n_x max des autres %.2e" % (onp.sum(), np.abs(N[~onp, 0]).max()))
print("apres melange : min n.n_f %.3f, quantile 1 %% %.3f" % (dmin(N).min(), np.quantile(dmin(N), 0.01)))

def ratio(Tt):  # raison geometrique par noeud : h1 (r^n - 1)/(r - 1) = T
    lo = np.ones_like(Tt); hi = np.full_like(Tt, 3.0)
    for _ in range(80):
        m = 0.5 * (lo + hi); s = h1 * (m ** n - 1) / np.maximum(m - 1, 1e-14); s[m - 1 < 1e-14] = h1 * n
        lo = np.where(s < Tt, m, lo); hi = np.where(s < Tt, hi, m)
    return 0.5 * (lo + hi)
T0 = h1 * (r0 ** n - 1) / (r0 - 1); Tn = np.full(nv, T0)
I = np.r_[Q[:, [0, 1]].ravel(), Q[:, [1, 2]].ravel(), Q[:, [2, 3]].ravel(), Q[:, [3, 0]].ravel(), T3[:, [0, 1]].ravel(), T3[:, [1, 2]].ravel(), T3[:, [2, 0]].ravel()].reshape(-1, 2)
SLOPE = float(__import__('os').environ.get('SLOPE', 0)); Ie = np.unique(np.sort(I, 1), axis=0); Le = np.linalg.norm(X[Ie[:, 0]] - X[Ie[:, 1]], axis=1)
A = coo_matrix((np.ones(2 * len(I)), (np.r_[I[:, 0], I[:, 1]], np.r_[I[:, 1], I[:, 0]])), shape=(nv, nv)).tocsr(); A.data[:] = 1
def layers(Tn):
    r = ratio(Tn); k = np.arange(n + 1)[:, None]
    S = np.where(np.abs(r - 1) < 1e-12, h1 * k, h1 * (r[None, :] ** k - 1) / np.maximum(r[None, :] - 1, 1e-14))
    S *= (Tn / S[-1])[None, :]
    return X[None, :, :] + S[:, :, None] * N[None, :, :]
def check(L):
    badn = np.zeros(nv, bool); nbad = 0
    for E in FL:
        k = E.shape[1]
        for l in range(n):
            B, U = L[l][E], L[l + 1][E]; ok = np.ones(len(E), bool)
            for j in range(k):
                p, q = (j - 1) % k, (j + 1) % k
                vb = (np.cross(B[:, q] - B[:, j], B[:, p] - B[:, j]) * (U[:, j] - B[:, j])).sum(1)
                vt = (np.cross(U[:, p] - U[:, j], U[:, q] - U[:, j]) * (B[:, j] - U[:, j])).sum(1)
                ok &= (vb > 0) & (vt > 0)
            nbad += (~ok).sum(); badn[E[~ok].ravel()] = True
    return nbad, badn
Tri = np.r_[Q[:, [0, 1, 2]], Q[:, [0, 2, 3]], T3]  # dessus et peau decoupes en triangles
Seg = np.unique(np.sort(I, 1), axis=0)
def crossing(L):  # aretes du dessus contre triangles du dessus et de la peau, sans noeud de base commun
    P = np.r_[L[-1][Tri], L[0][Tri]]; tb = np.r_[Tri, Tri]; c = P.mean(1); rho = np.linalg.norm(P - c[:, None], axis=2).max(1)
    S0, S1 = L[-1][Seg[:, 0]], L[-1][Seg[:, 1]]; m = 0.5 * (S0 + S1); hs = 0.5 * np.linalg.norm(S1 - S0, axis=1)
    bad = np.zeros(nv, bool); nx = 0
    edges = np.quantile(rho, np.linspace(0, 1, 9)); edges[-1] += 1
    for k in range(8):
        sel = np.flatnonzero((rho >= edges[k]) & (rho < edges[k + 1]))
        if not len(sel): continue
        tr = cKDTree(c[sel]); rq = hs + rho[sel].max()
        for i0 in range(0, len(Seg), 20000):
            ii = np.arange(i0, min(i0 + 20000, len(Seg))); lst = tr.query_ball_point(m[ii], rq[ii])
            si = np.repeat(ii, [len(l) for l in lst]); ti = sel[np.concatenate([np.asarray(l, int) for l in lst])] if len(si) else np.zeros(0, int)
            if not len(si): continue
            keep = ~((tb[ti] == Seg[si, 0:1]) | (tb[ti] == Seg[si, 1:2])).any(1); si, ti = si[keep], ti[keep]
            a_, b_, c_ = P[ti, 0], P[ti, 1], P[ti, 2]; p0, d_ = S0[si], S1[si] - S0[si]
            e1, e2 = b_ - a_, c_ - a_; h = np.cross(d_, e2); det = (e1 * h).sum(1); ok = np.abs(det) > 1e-30
            f = np.where(ok, 1 / np.where(ok, det, 1), 0); s_ = p0 - a_; u = f * (s_ * h).sum(1); q = np.cross(s_, e1)
            v = f * (d_ * q).sum(1); t = f * (e2 * q).sum(1); e = 1e-9
            hit = ok & (u > -e) & (v > -e) & (u + v < 1 + e) & (t > -e) & (t < 1 + e)
            nx += hit.sum(); bad[Seg[si[hit]].ravel()] = True; bad[tb[ti[hit]].ravel()] = True
    return nx, bad
for it in range(int(__import__('os').environ.get('NPASS', 60))):
    L = layers(Tn); nbad, badn = check(L)
    if nbad == 0:
        nx, badx = crossing(L); print("passe %d : intersections du dessus %d, noeuds touches %d" % (it, nx, badx.sum()), flush=True)
        nbad, badn = nx, badx
    print("passe %d : elements retournes %d, noeuds touches %d, epaisseur min %.3g" % (it, nbad, badn.sum(), Tn.min()), flush=True)
    if nbad == 0: break
    Tn[badn] *= 0.8
    for _ in range(3): Tn = np.minimum(Tn, 1.25 * (A @ Tn) / np.maximum(A.sum(1).A1, 1))
    if SLOPE > 0:  # pente physique de l epaisseur bornee : |T_i - T_j| <= SLOPE |x_i - x_j| (independant de la taille des mailles)
        for _ in range(500):
            T_old = Tn.copy(); np.minimum.at(Tn, Ie[:, 0], Tn[Ie[:, 1]] + SLOPE * Le); np.minimum.at(Tn, Ie[:, 1], Tn[Ie[:, 0]] + SLOPE * Le)
            if np.array_equal(T_old, Tn): break
if nbad:
    L = layers(np.full(nv, n * h1 * 1e-3)); nb0, bn0 = check(L)
    for E in FL:
        k = E.shape[1]
        cn = np.stack([np.cross(X[E[:, (j + 1) % k]] - X[E[:, j]], X[E[:, (j - 1) % k]] - X[E[:, j]]) for j in range(k)], 1)
        cn /= np.linalg.norm(cn, axis=2)[:, :, None]
        dN = (cn * N[E]).sum(2); bb = np.flatnonzero((dN <= 0).any(1))
        for e in bb[:12]: print("elem %d noeuds : coin.N_j %s ; X %s" % (k, np.round(dN[e], 3), np.round(X[E[e]], 4).tolist()))
    for i in np.flatnonzero(bn0)[:0]:
        m = pn == i; print("noeud %d x %s : n.n_f %s" % (i, np.round(X[i], 4), np.round((N[i] * nfac[pf[m]]).sum(1), 3)))
    sys.exit("ECHEC : elements retournes restants (%d a epaisseur quasi nulle)" % nb0)
print("epaisseur : min %.3g, q01 %.3g, med %.3g, max %.3g ; colonnes amincies %d (%.2f %%)" % (Tn.min(), np.quantile(Tn, .01), np.median(Tn), Tn.max(), (Tn < T0 * (1 - 1e-9)).sum(), 100 * (Tn < T0 * (1 - 1e-9)).mean()))
h1e = (L[1] - L[0]); h1e = np.abs((h1e * N).sum(1)); print("1re maille : min %.3g med %.3g max %.3g" % (h1e.min(), np.median(h1e), h1e.max()))
if OPEN_X is not None:
    print("x max des couches - OPEN_X : %.2e" % (L[..., 0].max() - OPEN_X))
    if L[..., 0].max() > OPEN_X + 1e-9: sys.exit("ECHEC : couche au-dela du plan de sortie")
np.savez(out, X=L.reshape(-1, 3), nv=nv, n=n, Q=Q, T3=T3, Tn=Tn, N=N)
print("ecrit", out)
