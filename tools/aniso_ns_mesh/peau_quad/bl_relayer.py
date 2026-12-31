#!/usr/bin/env python3
"""Redecoupe la couche d un bl.npz sous sa derniere couche (dessus garde intact, avec les etoiles et pyramides au-dessus).
Chaque colonne : noeuds 0..n-1 replaces le long de la polyligne d origine, 1re maille H0, NB couches sous la derniere.
Le bas de la derniere couche descend (le long de sa colonne) si un volume de coin subfv (centres de faces et de maille) y est <= 0.
Usage : bl_relayer.py in.npz out.npz NB H0"""
import sys, numpy as np

def ratio(h0, T, n):  # r tel que h0 (r^n - 1)/(r - 1) = T
    lo, hi = np.full(len(T), 1.0 + 1e-12), np.full(len(T), 3.0)
    for _ in range(200):
        r = 0.5 * (lo + hi); s = h0 * (r ** n - 1) / (r - 1)
        lo = np.where(s < T, r, lo); hi = np.where(s >= T, r, hi)
    return 0.5 * (lo + hi)

def trip(a, b, c): return np.einsum('ij,ij->i', np.cross(a, b), c)
def fcent(P):  # compute_face_centroid de subfv
    g = sum(P) / len(P); c = 0; s = 0
    for k in range(len(P)):
        a = 0.5 * np.linalg.norm(np.cross(P[k] - g, P[(k + 1) % len(P)] - g), axis=1)[:, None]
        c = c + a * (P[k] + P[(k + 1) % len(P)] + g) / 3; s = s + a
    return c / s
def subvol(B, U):  # volumes de coin subfv (compute_subelem_volume) d un prisme a base k-gone, et volume total
    k = B.shape[1]; V = [B[:, j] for j in range(k)] + [U[:, j] for j in range(k)]
    F = [tuple(range(k - 1, -1, -1)), tuple(range(k, 2 * k))] + [(j, (j + 1) % k, k + (j + 1) % k, k + j) for j in range(k)]
    cf = [fcent([V[i] for i in f]) for f in F]; cg = sum(V) / len(V); cen = 0; vt = 0
    for f, c in zip(F, cf):
        for j in range(len(f)):
            a, b = V[f[j]], V[f[(j + 1) % len(f)]]; v = trip(a - c, b - c, c - cg) / 6; cen = cen + v[:, None] * (a + b + c + cg) / 4; vt = vt + v
    ce = cen / vt[:, None]; sub = np.zeros((len(B), 2 * k))
    for f, c in zip(F, cf):
        m = len(f)
        for j in range(m):
            cp = V[f[j]]; cpm = 0.5 * (V[f[j - 1]] + cp); cpp = 0.5 * (V[f[(j + 1) % m]] + cp)
            sub[:, f[j]] += (trip(cpm - c, cp - c, c - ce) + trip(cp - c, cpp - c, c - ce)) / 6
    return sub, vt

d = dict(np.load(sys.argv[1])); NB, H0 = int(sys.argv[3]), float(sys.argv[4])
nv, n = int(d['nv']), int(d['n']); X = d['X'].reshape(n + 1, nv, 3); EL = [d['Q'], d['T3']]
top = X[n]; Pc = np.concatenate([X[:n], top[None]], 0).transpose(1, 0, 2)
sc = np.c_[np.zeros(nv), np.cumsum(np.linalg.norm(np.diff(Pc, axis=1), axis=2), 1)]; hl0 = sc[:, -1] - sc[:, -2]; hl = hl0.copy()
def low(hl): return np.stack([np.array([np.interp(sc[i, -1] - hl[i], sc[i], Pc[i, :, j]) for i in np.flatnonzero(hl != hl0)]) for j in range(3)], 1) if (hl != hl0).any() else np.zeros((0, 3))
for it in range(200):  # derniere couche : colonnes d une maille fautive portees a la plus grande epaisseur de la maille
    nb = 0; Lw = X[n - 1].copy(); Lw[hl != hl0] = low(hl)
    for E in EL:
        sub, vt = subvol(Lw[E], top[E]); bad = sub.min(1) <= 0; nb += bad.sum()
        if (vt <= 0).any(): sys.exit("ECHEC : maille de derniere couche de volume <= 0")
        np.maximum.at(hl, E[bad].ravel(), np.repeat(hl[E[bad]].max(1), E.shape[1]))
    if nb == 0: break
    print("passe %d : mailles de derniere couche a volume de coin <= 0 : %d" % (it, nb))
if nb: sys.exit("ECHEC : volumes de coin <= 0 restants en derniere couche")
mv = hl > hl0
print("derniere couche : %d colonnes epaissies, %s" % (mv.sum(), " ; ".join("%.3g -> %.3g" % (a, b) for a, b in zip(hl0[mv], hl[mv]))))
P = np.concatenate([X[:n], top[None]], 0).transpose(1, 0, 2)  # colonnes, paroi -> dessus
seg = np.linalg.norm(np.diff(P, axis=1), axis=2); s = np.c_[np.zeros(nv), np.cumsum(seg, 1)]; T = s[:, -1] - hl
if (T < NB * H0).any(): sys.exit("ECHEC : colonne plus mince que NB*H0")
r = ratio(np.full(nv, H0), T, NB); k = np.arange(NB + 1)
sn = H0 * (r[:, None] ** k - 1) / (r[:, None] - 1); sn[:, -1] = T
Pn = np.stack([np.array([np.interp(sn[i], s[i], P[i, :, j]) for i in range(nv)]) for j in range(3)], 2)
# dans les BLEND premieres mailles d origine, les noeuds partent selon la normale de la peau et rejoignent la colonne (colonnes lissees inclinees)
Qs, T3s = d['Q'], d['T3']; X0 = P[:, 0]; nw = np.zeros((nv, 3))
for F_ in (Qs, T3s):
    a_ = np.cross(X0[F_[:, 2]] - X0[F_[:, 0]], X0[F_[:, -1]] - X0[F_[:, 1]]) if F_.shape[1] == 4 else np.cross(X0[F_[:, 1]] - X0[F_[:, 0]], X0[F_[:, 2]] - X0[F_[:, 0]])
    for j_ in range(F_.shape[1]): np.add.at(nw, F_[:, j_], a_)
KB = int(__import__('os').environ.get('BLEND', 1))  # nombre de mailles d origine sur lesquelles la direction passe de la normale de peau a la colonne
nw /= np.linalg.norm(nw, axis=1)[:, None]; s1 = s[:, KB]; Nc = (P[:, KB] - X0) / s1[:, None]
nw *= np.sign((nw * Nc).sum(1))[:, None]
t_ = np.clip(sn / s1[:, None], 0, 1); near = sn < s1[:, None]
dirn = (1 - t_)[:, :, None] * nw[:, None, :] + t_[:, :, None] * Nc[:, None, :]
Pn = np.where(near[:, :, None], X0[:, None, :] + sn[:, :, None] * dirn, Pn)
ang = np.degrees(np.arccos(np.clip((nw * Nc).sum(1), -1, 1)))
print("normale de peau / colonne lissee : angle med %.2f deg, q99 %.2f, max %.2f ; noeuds repris par colonne (mediane) : %d" % (np.median(ang), np.quantile(ang, .99), ang.max(), np.median(near.sum(1))))
Xn = np.concatenate([Pn.transpose(1, 0, 2), X[n:]], 0)  # NB+1 couches de noeuds recalculees + dessus inchange
assert np.array_equal(Xn[-1], X[-1]), "dessus modifie"
nbad = 0
for l in range(NB + 1):
    for E in EL:
        b_ = subvol(Xn[l][E], Xn[l + 1][E])[0].min(1) <= 0; nbad += b_.sum()
        for e in np.flatnonzero(b_)[:4]: print("volume de coin <= 0 : couche %d, %d sommets, centre %s, angle peau/colonne %s" % (l, E.shape[1], np.round(Xn[l][E[e]].mean(0), 4), np.round(ang[E[e]], 1)))
print("colonnes %d : %d couches -> %d ; 1re maille avant min/med/max %.3g %.3g %.3g -> %.3g ; raison min/med/max %.4f %.4f %.4f"
      % (nv, n, NB + 1, seg[:, 0].min(), np.median(seg[:, 0]), seg[:, 0].max(), H0, r.min(), np.median(r), r.max()))
print("avant-derniere maille apres med %.3g ; derniere med %.3g ; mailles a volume de coin <= 0 (toutes couches) : %d" % (np.median(sn[:, -1] - sn[:, -2]), np.median(hl), nbad))
if nbad: sys.exit("ECHEC : volumes de coin <= 0 dans la couche")
d['X'] = Xn.reshape(-1, 3); d['n'] = np.array(NB + 1)
np.savez(sys.argv[2], **d)
