#!/usr/bin/env python3
"""Redecoupe la couche d un bl.npz sous sa derniere couche (gardee intacte, avec les etoiles et pyramides au-dessus).
Chaque colonne : noeuds 0..n-1 replaces le long de la polyligne d origine, 1re maille H0, NB couches sous la derniere.
Usage : bl_relayer.py in.npz out.npz NB H0"""
import sys, numpy as np

def ratio(h0, T, n):  # r tel que h0 (r^n - 1)/(r - 1) = T
    lo, hi = np.full(len(T), 1.0 + 1e-12), np.full(len(T), 3.0)
    for _ in range(200):
        r = 0.5 * (lo + hi); s = h0 * (r ** n - 1) / (r - 1)
        lo = np.where(s < T, r, lo); hi = np.where(s >= T, r, hi)
    return 0.5 * (lo + hi)

d = dict(np.load(sys.argv[1])); NB, H0 = int(sys.argv[3]), float(sys.argv[4])
nv, n = int(d['nv']), int(d['n']); X = d['X'].reshape(n + 1, nv, 3)
P = X[:n].transpose(1, 0, 2)  # colonnes, paroi -> avant-derniere couche de noeuds
seg = np.linalg.norm(np.diff(P, axis=1), axis=2); s = np.c_[np.zeros(nv), np.cumsum(seg, 1)]; T = s[:, -1]
if (T < NB * H0).any(): sys.exit("ECHEC : colonne plus mince que NB*H0")
r = ratio(np.full(nv, H0), T, NB); k = np.arange(NB + 1)
sn = H0 * (r[:, None] ** k - 1) / (r[:, None] - 1); sn[:, -1] = T
Pn = np.stack([np.array([np.interp(sn[i], s[i], P[i, :, j]) for i in range(nv)]) for j in range(3)], 2)
Xn = np.concatenate([Pn.transpose(1, 0, 2), X[n:]], 0)  # NB+1 couches de noeuds recalculees + dessus inchange
last = np.linalg.norm(X[n] - X[n - 1], axis=1)
print("colonnes %d : %d couches -> %d ; 1re maille avant min/med/max %.3g %.3g %.3g -> %.3g ; raison min/med/max %.4f %.4f %.4f"
      % (nv, n, NB + 1, seg[:, 0].min(), np.median(seg[:, 0]), seg[:, 0].max(), H0, r.min(), np.median(r), r.max()))
print("avant-derniere maille apres med %.3g ; derniere (inchangee) med %.3g" % (np.median(sn[:, -1] - sn[:, -2]), np.median(last)))
assert np.array_equal(Xn[-2:], X[-2:]), "deux dernieres couches de noeuds modifiees"
d['X'] = Xn.reshape(-1, 3); d['n'] = np.array(NB + 1)
np.savez(sys.argv[2], **d)
