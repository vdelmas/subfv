#!/usr/bin/env python3
"""Intersecte une metrique de peau ARD (.sol tenseur aux sommets de la peau) avec la metrique de courbure
du profil exact : h_m = sqrt(8 R_m e) (meridien), h_a = sqrt(8 R_a e) (azimutal), e = ecart corde-surface.
Usage : python3 curv_cap.py peau.mesh in.sol out.sol e"""
import sys, numpy as np
P = np.array([[0,0],[3.36,0],[0.2679219484395623,1.31478261437327],[0.3967585316076586,1.26],
 [0.4730079955760281,1.377413880118733],[1.580192278067245,0.6584],[1.580192278067245,0.507584],
 [1.925426669462999,0.434202164794676],[2.040192278067245,0.3596725071291451],[2.040192278067245,0]])
curves = [('arc',1,0,2),('arc',3,2,4),('seg',4,5),('seg',5,6),('seg',6,7),('seg',7,8),('seg',8,9)]
a = np.deg2rad(20.0)
R = np.array([[np.cos(a),0,np.sin(a)],[0,1,0],[-np.sin(a),0,np.cos(a)]]) @ np.diag([-1.0,-1.0,1.0])
e = float(sys.argv[4]); HBIG = 1e3
t = open(sys.argv[1]).read().split(); i = t.index('Vertices'); n = int(t[i+1])
V = np.array(t[i+2:i+2+4*n], float).reshape(n,4)[:,:3]
L = V @ R; x, r = L[:,0], np.hypot(L[:,1], L[:,2]); th = np.arctan2(L[:,2], L[:,1]); q = np.c_[x, r]
best = np.full(n, np.inf); tm = np.zeros((n,2)); Rm = np.zeros(n); nr = np.zeros(n)
for c in curves:
    if c[0] == 'seg':
        A, B = P[c[1]], P[c[2]]; d = B - A; s = np.clip(((q-A)@d)/(d@d), 0, 1); pr = A + s[:,None]*d
        tg = np.tile(d/np.linalg.norm(d), (n,1)); rm = np.full(n, np.inf)
    else:
        C, A, B = P[c[1]], P[c[2]], P[c[3]]; rad = np.linalg.norm(A-C); u = q - C
        nu = u/np.linalg.norm(u, axis=1)[:,None]; pr = C + rad*nu; tg = np.c_[-nu[:,1], nu[:,0]]; rm = np.full(n, rad)
        a0, a1 = np.arctan2(*(A-C)[::-1]), np.arctan2(*(B-C)[::-1]); ang = np.arctan2(u[:,1], u[:,0])
        out = (ang < min(a0,a1) - 1e-9) | (ang > max(a0,a1) + 1e-9)
        ee = np.where(np.linalg.norm(q-A,axis=1)[:,None] < np.linalg.norm(q-B,axis=1)[:,None], A, B); pr[out] = ee[out]
    dd = np.linalg.norm(q-pr, axis=1); m = dd < best - 1e-12
    best[m] = dd[m]; tm[m] = tg[m]; Rm[m] = rm[m]
    nr[m] = np.abs(tg[m,0])  # composante radiale de la normale du profil = |dx| du vecteur tangent unitaire
Ra = np.where(nr > 1e-9, np.maximum(r, 1e-9)/np.maximum(nr, 1e-9), np.inf)
Ra[r < 1e-6] = 3.36
hm = np.minimum(np.sqrt(8*Rm*e), HBIG); ha = np.minimum(np.sqrt(8*Ra*e), HBIG)
c, s = np.cos(th), np.sin(th)
tmw = np.c_[tm[:,0], tm[:,1]*c, tm[:,1]*s] @ R.T
taw = np.c_[np.zeros(n), -s, c] @ R.T
nw = np.cross(tmw, taw)
Mc = (tmw[:,:,None]*tmw[:,None,:])/hm[:,None,None]**2 + (taw[:,:,None]*taw[:,None,:])/ha[:,None,None]**2 \
   + (nw[:,:,None]*nw[:,None,:])/HBIG**2
print("h_m min/med %.3g %.3g ; h_a min/med %.3g %.3g" % (hm.min(), np.median(hm), ha.min(), np.median(ha)))
t = open(sys.argv[2]).read().split(); k = t.index('SolAtVertices'); assert int(t[k+1]) == n and t[k+3] == '3'
S = np.array(t[k+4:k+4+6*n], float).reshape(n,6)  # m11 m12 m22 m13 m23 m33
M = np.zeros((n,3,3)); M[:,0,0],M[:,0,1],M[:,1,1],M[:,0,2],M[:,1,2],M[:,2,2] = S.T
M[:,1,0], M[:,2,0], M[:,2,1] = M[:,0,1], M[:,0,2], M[:,1,2]
def inter(M1, M2):  # reduction simultanee
    w, Q = np.linalg.eigh(M1); Mh = Q*np.sqrt(w)[:,None,:] @ np.transpose(Q,(0,2,1)); Mih = Q/np.sqrt(w)[:,None,:] @ np.transpose(Q,(0,2,1))
    A = Mih @ M2 @ Mih; w2, Q2 = np.linalg.eigh(A); A = Q2*np.maximum(w2,1)[:,None,:] @ np.transpose(Q2,(0,2,1))
    return Mh @ A @ Mh
Mi = inter(M, Mc)
ch = np.linalg.eigvalsh(Mi)[:,0] > np.linalg.eigvalsh(M)[:,0]*1.0001
print("sommets resserres par la courbure : %d / %d" % ((np.abs(Mi-M).max(axis=(1,2)) > 1e-9*np.abs(M).max(axis=(1,2))).sum(), n))
with open(sys.argv[3], 'w') as f:
    f.write("MeshVersionFormatted 2\nDimension 3\nSolAtVertices\n%d\n1 3\n" % n)
    np.savetxt(f, np.c_[Mi[:,0,0],Mi[:,0,1],Mi[:,1,1],Mi[:,0,2],Mi[:,1,2],Mi[:,2,2]], fmt="%.10g")
    f.write("End\n")
