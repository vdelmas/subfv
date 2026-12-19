#!/usr/bin/env python3
"""Couche de prismes ARD par extrusion de la peau le long de la normale EXACTE du profil axisymetrique.
Aux aretes vives P6..P9 la normale est melangee lineairement vers la bissectrice sur une fenetre W (abscisse curviligne).
Usage : python3 bl_extrude.py peau.mesh h1 raison n W sortie.npz"""
import sys, numpy as np
P = np.array([[0,0],[3.36,0],[0.2679219484395623,1.31478261437327],[0.3967585316076586,1.26],
 [0.4730079955760281,1.377413880118733],[1.580192278067245,0.6584],[1.580192278067245,0.507584],
 [1.925426669462999,0.434202164794676],[2.040192278067245,0.3596725071291451],[2.040192278067245,0]])
curves = [('arc',1,0,2),('arc',3,2,4),('seg',4,5),('seg',5,6),('seg',6,7),('seg',7,8),('seg',8,9)]
a = np.deg2rad(20.0)
R = np.array([[np.cos(a),0,np.sin(a)],[0,1,0],[-np.sin(a),0,np.cos(a)]]) @ np.diag([-1.0,-1.0,1.0])
fn, h1, ra, nl, W, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
t = open(fn).read().split(); i = t.index('Vertices'); n = int(t[i+1])
V = np.array(t[i+2:i+2+4*n], float).reshape(n,4)[:,:3]
j = t.index('Triangles'); m = int(t[j+1]); T = np.array(t[j+2:j+2+4*m], int).reshape(m,4)[:,:3] - 1
L = V @ R; x, r = L[:,0], np.hypot(L[:,1], L[:,2]); th = np.arctan2(L[:,2], L[:,1]); q = np.c_[x, r]

def nseg(A, B):  # normale sortante (profil parcouru dans le sens horaire : normale a gauche)
    d = (B - A)/np.linalg.norm(B - A); return np.array([-d[1], d[0]])
best = np.full(n, np.inf); cid = np.zeros(n, int); N2 = np.zeros((n,2)); S = np.zeros(n)  # abscisse sur la courbe
for k, c in enumerate(curves):
    if c[0] == 'seg':
        A, B = P[c[1]], P[c[2]]; d = B - A; s = np.clip(((q-A)@d)/(d@d), 0, 1); pr = A + s[:,None]*d
        nn = np.tile(nseg(A, B), (n,1)); ss = s*np.linalg.norm(d)
    else:
        C, A, B = P[c[1]], P[c[2]], P[c[3]]; rad = np.linalg.norm(A-C); u = q - C
        nn = u/np.linalg.norm(u, axis=1)[:,None]; pr = C + rad*nn; ss = np.zeros(n)
    dd = np.linalg.norm(q-pr, axis=1); mk = dd < best - 1e-12
    best[mk] = dd[mk]; cid[mk] = k; N2[mk] = nn[mk]; S[mk] = ss[mk]
print("ecart des noeuds au profil : max %.2e" % best.max())
# aretes vives : coin -> (courbe avant, courbe apres)
corners = {5: (2, 3), 6: (3, 4), 7: (4, 5), 8: (5, 6)}
segn = {k: nseg(P[curves[k][1]], P[curves[k][2]]) for k in (2,3,4,5,6)}
for pc, (ka, kb) in corners.items():
    bis = segn[ka] + segn[kb]; bis /= np.linalg.norm(bis)
    ang = np.degrees(np.arccos(np.clip(segn[ka] @ segn[kb], -1, 1)))
    cross = segn[ka][0]*segn[kb][1] - segn[ka][1]*segn[kb][0]
    print("coin P%d : angle des normales %.1f deg, %s" % (pc+1, ang, "convexe" if cross < 0 else "concave"))
    on = np.linalg.norm(q - P[pc], axis=1) < 1e-9
    N2[on] = bis
    for k in (ka, kb):
        sel = (cid == k) & ~on
        dist = np.linalg.norm(q[sel] - P[pc], axis=1)  # segments : distance = abscisse au coin
        w = np.clip(1 - dist/W, 0, 1)
        nn = (1-w)[:,None]*N2[sel] + w[:,None]*bis; N2[sel] = nn/np.linalg.norm(nn, axis=1)[:,None]
c, s = np.cos(th), np.sin(th)
N3 = np.c_[N2[:,0], N2[:,1]*c, N2[:,1]*s] @ R.T
H = np.r_[0, h1*np.cumsum(ra**np.arange(nl))]
print("couche : %d couches, 1re %.2e, derniere %.2e, epaisseur %.4f" % (nl, h1, h1*ra**(nl-1), H[-1]))
X = (V[None] + H[:,None,None]*N3[None]).reshape(-1,3)   # noeud (k, i) -> k*n + i
# orientation : normale du triangle de peau vers le fluide
e = V[T]; nt = np.cross(e[:,1]-e[:,0], e[:,2]-e[:,0]); flip = (nt*N3[T].mean(1)).sum(1) < 0
T[flip] = T[flip][:, [0,2,1]]
Pr = np.concatenate([np.c_[T + k*n, T + (k+1)*n] for k in range(nl)])
# validite : 6 tetras d angle de chaque prisme
Y = X[Pr]
def vol(a,b,c,d): return np.einsum('ij,ij->i', np.cross(Y[:,b]-Y[:,a], Y[:,c]-Y[:,a]), Y[:,d]-Y[:,a])/6
vs = np.c_[vol(0,1,2,3), vol(1,2,0,4), vol(2,0,1,5), vol(3,5,4,0), vol(4,3,5,1), vol(5,4,3,2)]
bad = (vs <= 0).any(1)
print("prismes %d ; prismes avec un tetra d angle <= 0 : %d (couches %s)" % (len(Pr), bad.sum(), np.unique(np.arange(len(Pr))[bad]//m)[:10]))
np.savez(out, X=X, Pr=Pr, Tw=T, Ttop=T + nl*n, n=n, nl=nl)
