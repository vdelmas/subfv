#!/usr/bin/env python3
"""Redecoupe la couche de prismes ARD (npz de bl_extrude.py : X couche par couche, Pr, Tw, Ttop, n = noeuds par couche, nl = couches)
sous sa derniere couche (gardee intacte) : 1re maille H0, NB couches sous la derniere. Usage : bl_relayer_ard.py in.npz out.npz NB H0"""
import sys, numpy as np
def ratio(h0, T, n):  # r tel que h0 (r^n - 1)/(r - 1) = T
    lo, hi = np.full(len(T), 1.0 + 1e-12), np.full(len(T), 3.0)
    for _ in range(200):
        r = 0.5 * (lo + hi); s = h0 * (r ** n - 1) / (r - 1); lo = np.where(s < T, r, lo); hi = np.where(s >= T, r, hi)
    return 0.5 * (lo + hi)
d = dict(np.load(sys.argv[1])); NB, H0 = int(sys.argv[3]), float(sys.argv[4])
nv, nl = int(d['n']), int(d['nl']); X = d['X'].reshape(nl + 1, nv, 3); Tw = d['Tw']
P = X[:nl].transpose(1, 0, 2); seg = np.linalg.norm(np.diff(P, axis=1), axis=2); s = np.c_[np.zeros(nv), np.cumsum(seg, 1)]; T = s[:, -1]
if (T < NB * H0).any(): sys.exit("ECHEC : colonne plus mince que NB*H0")
r = ratio(np.full(nv, H0), T, NB); k = np.arange(NB + 1); sn = H0 * (r[:, None] ** k - 1) / (r[:, None] - 1); sn[:, -1] = T
Pn = np.stack([np.array([np.interp(sn[i], s[i], P[i, :, j]) for i in range(nv)]) for j in range(3)], 2)
Xn = np.concatenate([Pn.transpose(1, 0, 2), X[nl:]], 0); NL = NB + 1
assert np.array_equal(Xn[-2:], X[-2:]), "deux dernieres couches de noeuds modifiees"
print("colonnes %d : %d couches -> %d ; 1re maille %.3g -> %.3g ; raison min/med/max %.4f %.4f %.4f ; avant-derniere med %.3g ; derniere med %.3g"
      % (nv, nl, NL, np.median(seg[:, 0]), H0, r.min(), np.median(r), r.max(), np.median(sn[:, -1] - sn[:, -2]), np.median(np.linalg.norm(X[nl] - X[nl - 1], axis=1))))
Pr = np.concatenate([np.c_[Tw + kk * nv, Tw + (kk + 1) * nv] for kk in range(NL)])
d.update(X=Xn.reshape(-1, 3), Pr=Pr, Ttop=Tw + NL * nv, nl=np.array(NL)); np.savez(sys.argv[2], **d)
