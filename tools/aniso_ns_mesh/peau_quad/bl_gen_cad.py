#!/usr/bin/env python3
"""Couche limite extrudee sur une peau quad/tri (gmsh .msh issue d un BREP) : hexas sur les quads, prismes sur les triangles.
Normales tirees de la CAO : sur chaque face, N = n_face(u,v) + P(u,v), P polynome (degre DEG en u et v) ajuste aux moindres carres :
P = 0 aux noeuds interieurs, N = moyenne des normales des faces voisines sur les aretes (echantillons) et aux sommets.
Noeuds sur une arete ou un sommet : directement la moyenne. Epaisseur reduite localement tant qu un element est retourne.
Usage : bl_gen_cad.py peau.msh cao.brep echelle h1 ratio n out.npz   (env : DEG=1, W_EDGE=1, W_VERT=1, NS_EDGE=21)"""
import sys, os, numpy as np, gmsh
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree
skin, cad, scl, h1, r0, n, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.open(skin)
tags, X, _ = gmsh.model.mesh.getNodes(); X = X.reshape(-1, 3)
idx = np.zeros(tags.max() + 1, int); idx[tags] = np.arange(len(tags))
# classification CAO des noeuds : dimension et numero de l entite (sommet, courbe, face)
cdim = -np.ones(len(X), int); ctag = -np.ones(len(X), int)
for d_, t_ in gmsh.model.getEntities():
    if d_ > 2: continue
    nt_ = gmsh.model.mesh.getNodes(d_, t_, False, False)[0]
    if len(nt_): cdim[idx[nt_]] = d_; ctag[idx[nt_]] = t_
F = [idx[gmsh.model.mesh.getElementsByType(3)[1].reshape(-1, 4)] if len(gmsh.model.mesh.getElementsByType(3)[0]) else np.zeros((0, 4), int),
     idx[gmsh.model.mesh.getElementsByType(2)[1].reshape(-1, 3)]]
gmsh.finalize()
used = np.unique(np.r_[F[0].ravel(), F[1].ravel()]); g = -np.ones(len(X), int); g[used] = np.arange(len(used)); X = X[used]; cdim = cdim[used]; ctag = ctag[used]; F = [g[f] for f in F]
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
print("noeuds non classes CAO : %d" % (cdim < 0).sum())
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
o = np.argsort(pn, kind="stable"); st0 = np.r_[0, np.flatnonzero(np.diff(pn[o])) + 1]
dmin = lambda N: np.minimum.reduceat(((N[pn] * nfac[pf]).sum(1))[o], st0)
def visible(N, it=200, c=0.95):
    for _ in range(it):
        d = (N[pn] * nfac[pf]).sum(1); v = d < c
        if not v.any(): break
        dN = np.zeros_like(N); np.add.at(dN, pn[v], 0.1 * (c - d[v])[:, None] * nfac[pf[v]]); N = N + dN; N /= np.linalg.norm(N, axis=1)[:, None]
    return N

# --- CAO
DEG = int(os.environ.get("DEG", 1)); WE = float(os.environ.get("W_EDGE", 1)); WV = float(os.environ.get("W_VERT", 1)); NSE = int(os.environ.get("NS_EDGE", 21))
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.option.setNumber("Geometry.OCCScaling", scl)
gmsh.merge(cad); gmsh.model.occ.synchronize()
S = [t for d, t in gmsh.model.getEntities(2)]; Cv = [t for d, t in gmsh.model.getEntities(1)]; Pv = [t for d, t in gmsh.model.getEntities(0)]
def nrm(s, x):  # normales unitaires de la face s aux points x (projetes), et (u, v)
    _, uv = gmsh.model.getClosestPoint(2, s, np.asarray(x, float).ravel())
    nn = np.array(gmsh.model.getNormal(s, uv)).reshape(-1, 3); return nn / np.linalg.norm(nn, axis=1)[:, None], np.array(uv).reshape(-1, 2)
# orientation de chaque face : signe donnant la normale sortante (comparee aux normales du maillage)
sg = {}
for s in S:
    m = np.flatnonzero((cdim == 2) & (ctag == s))
    if not len(m): m = np.flatnonzero(np.isin(ctag, gmsh.model.getAdjacencies(2, s)[1]) & (cdim == 1))
    nn, _ = nrm(s, X[m[:200]]); sg[s] = 1.0 if (nn * N0[m[:200]]).sum() >= 0 else -1.0
cs = {c: list(gmsh.model.getAdjacencies(1, c)[0]) for c in Cv}
def avg(surfs, x):  # moyenne des normales sortantes des faces surfs aux points x
    a = sum(sg[s] * nrm(s, x)[0] for s in surfs); return a / np.linalg.norm(a, axis=1)[:, None]
# cibles : echantillons d aretes et sommets
Ex = {}; Et = {}
for c in Cv:
    if len(cs[c]) < 2: continue
    lo, hi = gmsh.model.getParametrizationBounds(1, c); tt = np.linspace(lo[0], hi[0], NSE)
    x = np.array(gmsh.model.getValue(1, c, tt)).reshape(-1, 3); Ex[c] = x; Et[c] = avg(cs[c], x)
Vx = {}; Vt = {}
for p in Pv:
    surfs = sorted({s for c in gmsh.model.getAdjacencies(0, p)[0] for s in cs.get(c, [])})
    if not surfs: continue
    x = np.array(gmsh.model.getValue(0, p, [])).reshape(1, 3); Vx[p] = x; Vt[p] = avg(surfs, x)
def basis(uv, lb):
    u = (uv[:, 0] - lb[0]) / max(lb[2] - lb[0], 1e-30); v = (uv[:, 1] - lb[1]) / max(lb[3] - lb[1], 1e-30)
    return np.stack([u ** i * v ** j for i in range(DEG + 1) for j in range(DEG + 1)], 1)
N = np.zeros((nv, 3)); res_e = []; res_i = []; nf_exact = np.zeros((nv, 3))
for s in S:
    lo, hi = gmsh.model.getParametrizationBounds(2, s); lb = (lo[0], lo[1], hi[0], hi[1])
    mi = np.flatnonzero((cdim == 2) & (ctag == s))
    bc = list(gmsh.model.getAdjacencies(2, s)[1]); bp = sorted({p for c in bc for p in gmsh.model.getAdjacencies(1, c)[1]})
    rows = []; rhs = []
    if len(mi):
        sub = mi[np.linspace(0, len(mi) - 1, min(len(mi), 400)).astype(int)]; _, uv = nrm(s, X[sub])
        rows.append(basis(uv, lb) / np.sqrt(len(sub))); rhs.append(np.zeros((len(sub), 3)))
    xe = [Ex[c] for c in bc if c in Ex]; te = [Et[c] for c in bc if c in Ex]
    if xe:
        xe = np.vstack(xe); te = np.vstack(te); ne, uv = nrm(s, xe)
        rows.append(WE * basis(uv, lb) / np.sqrt(len(xe))); rhs.append(WE * (te - sg[s] * ne) / np.sqrt(len(xe)))
    xv = [Vx[p] for p in bp if p in Vx]; tv = [Vt[p] for p in bp if p in Vx]
    if xv:
        xv = np.vstack(xv); tv = np.vstack(tv); nvv, uv = nrm(s, xv)
        rows.append(WV * basis(uv, lb) / np.sqrt(len(xv))); rhs.append(WV * (tv - sg[s] * nvv) / np.sqrt(len(xv)))
    A_ = np.vstack(rows); b_ = np.vstack(rhs); coef = np.linalg.lstsq(A_, b_, rcond=None)[0]
    if xe is not None and len(xe):
        ne, uv = nrm(s, xe); q = sg[s] * ne + basis(uv, lb) @ coef; q /= np.linalg.norm(q, axis=1)[:, None]
        res_e.append(np.degrees(np.arccos(np.clip((q * te).sum(1), -1, 1))).max())
    if len(mi):
        nn, uv = nrm(s, X[mi]); q = sg[s] * nn + basis(uv, lb) @ coef; N[mi] = q / np.linalg.norm(q, axis=1)[:, None]
        nf_exact[mi] = sg[s] * nn
        res_i.append(np.degrees(np.arccos(np.clip((N[mi] * sg[s] * nn).sum(1), -1, 1))).max())
for c in Cv:  # noeuds sur les courbes : moyenne exacte des faces voisines
    m = np.flatnonzero((cdim == 1) & (ctag == c))
    if len(m): N[m] = avg(cs[c], X[m]) if len(cs[c]) >= 1 else N0[m]
for p in Pv:
    m = np.flatnonzero((cdim == 0) & (ctag == p))
    if len(m): N[m] = Vt[p] if p in Vt else N0[m]
gmsh.finalize()
if os.environ.get("MODE") == "lisse":
    # champ porte par les fonctions chapeau de la peau : N - l^2 Lap N = n_face aux noeuds interieurs, N impose sur aretes et sommets CAO
    from scipy.sparse import csr_matrix, diags
    from scipy.sparse.linalg import spsolve
    ell = float(os.environ.get("ELL", h1 * (r0 ** n - 1) / (r0 - 1)))
    E2 = np.unique(np.sort(np.r_[Q[:, [0, 1]], Q[:, [1, 2]], Q[:, [2, 3]], Q[:, [3, 0]], T3[:, [0, 1]], T3[:, [1, 2]], T3[:, [2, 0]]], 1), axis=0)
    w = ell ** 2 / np.sum((X[E2[:, 0]] - X[E2[:, 1]]) ** 2, 1)
    W_ = csr_matrix((np.r_[w, w], (np.r_[E2[:, 0], E2[:, 1]], np.r_[E2[:, 1], E2[:, 0]])), shape=(nv, nv))
    Lp = diags(np.asarray(W_.sum(1)).ravel()) - W_
    fr = cdim == 2; fx = ~fr
    K = (diags(np.ones(nv)) + Lp).tocsr(); Kff = K[fr][:, fr]; Kfx = K[fr][:, fx]
    rhsN = nf_exact[fr] - Kfx @ N[fx]
    Nf = np.stack([spsolve(Kff.tocsc(), rhsN[:, k]) for k in range(3)], 1)
    N[fr] = Nf / np.linalg.norm(Nf, axis=1)[:, None]
    print("mode lisse : l = %.4g m ; inclinaison sur les faces par rapport a n_face (deg) : med %.2f q99 %.1f max %.1f"
          % (ell, *np.percentile(np.degrees(np.arccos(np.clip((N[fr] * nf_exact[fr]).sum(1), -1, 1))), [50, 99, 100])))
print("faces CAO %d : ecart max champ / moyenne d arete (deg) med %.1f max %.1f ; inclinaison max sur la face (deg) med %.1f max %.1f"
      % (len(S), np.median(res_e), np.max(res_e), np.median(res_i), np.max(res_i)))
bad0 = (N * N0).sum(1) < 0
print("noeuds dont N s oppose a la normale maillage : %d" % bad0.sum())
print("avant visibilite : min n.n_f %.3f, quantile 1 %% %.3f" % (dmin(N).min(), np.quantile(dmin(N), 0.01)))
N = visible(N, 50, 0.3)
print("apres visibilite : min n.n_f %.3f, quantile 1 %% %.3f" % (dmin(N).min(), np.quantile(dmin(N), 0.01)))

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
