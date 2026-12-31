#!/usr/bin/env python3
"""Reprojette les noeuds d une peau ARD (medit) sur le profil axisymetrique exact (ard_sphere_tet.geo).
Usage : python3 project_skin.py in.mesh out.mesh"""
import sys, numpy as np
P = np.array([[0,0],[3.36,0],[0.2679219484395623,1.31478261437327],[0.3967585316076586,1.26],
 [0.4730079955760281,1.377413880118733],[1.580192278067245,0.6584],[1.580192278067245,0.507584],
 [1.925426669462999,0.434202164794676],[2.040192278067245,0.3596725071291451],[2.040192278067245,0]])
curves = [('arc',1,0,2),('arc',3,2,4),('seg',4,5),('seg',5,6),('seg',6,7),('seg',7,8),('seg',8,9)]
a = np.deg2rad(20.0)
Ry = np.array([[np.cos(a),0,np.sin(a)],[0,1,0],[-np.sin(a),0,np.cos(a)]])  # rotation +20 deg autour de y
Rz = np.diag([-1.0,-1.0,1.0])
R = Ry @ Rz  # profil -> monde
t = open(sys.argv[1]).read().split(); i = t.index('Vertices'); n = int(t[i+1])
V = np.array(t[i+2:i+2+4*n], float).reshape(n,4)[:,:3]
L = V @ R  # monde -> profil (R orthogonale : x_prof = R^T x)
x, r = L[:,0], np.hypot(L[:,1], L[:,2]); th = np.arctan2(L[:,2], L[:,1])
q = np.c_[x, r]
best = np.full(n, np.inf); proj = np.zeros((n,2)); cid = np.zeros(n, int)
for k, c in enumerate(curves):
    if c[0] == 'seg':
        A, B = P[c[1]], P[c[2]]; d = B - A
        s = np.clip(((q - A) @ d)/(d @ d), 0, 1); pr = A + s[:,None]*d
    else:
        C, A, B = P[c[1]], P[c[2]], P[c[3]]; rad = np.linalg.norm(A - C)
        u = q - C; pr = C + rad*u/np.linalg.norm(u, axis=1)[:,None]
        a0, a1 = np.arctan2(*(A-C)[::-1]), np.arctan2(*(B-C)[::-1]); ang = np.arctan2(u[:,1], u[:,0])
        lo, hi = min(a0,a1), max(a0,a1); out = (ang < lo) | (ang > hi)
        e = np.where(np.linalg.norm(q-A,axis=1)[:,None] < np.linalg.norm(q-B,axis=1)[:,None], A, B)
        pr[out] = e[out]
    dd = np.linalg.norm(q - pr, axis=1); m = dd < best
    best[m] = dd[m]; proj[m] = pr[m]; cid[m] = k
print("deplacement : max %.2e p99 %.2e med %.2e" % (best.max(), np.percentile(best,99), np.median(best)))
for k in range(len(curves)): print(" courbe %d : %d noeuds, max %.2e" % (k, (cid==k).sum(), best[cid==k].max() if (cid==k).any() else 0))
if 'Edges' in t:  # noeuds des aretes CAO : recales exactement sur le coin de profil le plus proche
    j = t.index('Edges'); me = int(t[j+1]); en = np.unique(np.array(t[j+2:j+2+3*me], int).reshape(me,3)[:,:2]) - 1
    Cn = P[[2,4,5,6,7,8]]; dc = np.linalg.norm(q[en][:,None,:] - Cn[None], axis=2); kk = dc.argmin(1); ok = dc.min(1) < 1e-3
    proj[en[ok]] = Cn[kk[ok]]; print("noeuds d arete recales sur un coin : %d (ecart max %.2e) ; restants %d" % (ok.sum(), dc.min(1)[ok].max(), (~ok).sum()))
Lp = np.c_[proj[:,0], proj[:,1]*np.cos(th), proj[:,1]*np.sin(th)]
Vn = Lp @ R.T
txt = open(sys.argv[1]).read().split('\n')
# reecrit les sommets dans l ordre
out = []; k = 0; it = iter(txt); done = False
for line in it:
    out.append(line)
    if line.strip() == 'Vertices' and not done:
        out.append(next(it))
        for j in range(n):
            ref = next(it).split()[-1]
            out.append('%.17g %.17g %.17g %s' % (*Vn[j], ref))
        done = True
open(sys.argv[2], 'w').write('\n'.join(out))
if len(sys.argv) > 3:
    for thr in (1e-5, 1e-4, 1e-3):
        print("depl > %.0e : %d noeuds" % (thr, (best > thr).sum()))
    big = best > 1e-4
    h, e = np.histogram(proj[big,0], bins=20)
    for c, x0 in zip(h, e): 
        if c: print("  x_prof %.3f : %d" % (x0, c))
