# aniso_metric.py <in.mesh> <out.sol> h0 r h_along h_far ang lmax : metrique anisotrope autour des aretes vives
import sys, numpy as np
fin, fout = sys.argv[1], sys.argv[2]
h0, r, hal, hfar, ang, lmax = map(float, sys.argv[3:9])
L = open(fin).read().split()
def block(kw, ncol):
    i = L.index(kw); n = int(L[i+1]); a = np.array(L[i+2:i+2+n*ncol], float).reshape(n, ncol); return a
X = block('Vertices', 4)[:, :3]
T = block('Triangles', 4)[:, :3].astype(int) - 1
nv = len(X)
P = X[T]; fn = np.cross(P[:,1]-P[:,0], P[:,2]-P[:,0]); fa = np.linalg.norm(fn, axis=1); fn /= fa[:, None]
# aretes et leurs deux triangles
E = np.sort(np.concatenate([T[:,[0,1]], T[:,[1,2]], T[:,[2,0]]]), axis=1)
tid = np.tile(np.arange(len(T)), 3)
o = np.lexsort((E[:,1], E[:,0])); E = E[o]; tid = tid[o]
same = np.all(E[1:] == E[:-1], axis=1)
i = np.where(same)[0]
c = np.abs(np.sum(fn[tid[i]]*fn[tid[i+1]], axis=1))
ridge = E[i][np.degrees(np.arccos(np.clip(c, -1, 1))) > ang]
# seules les aretes vives CAO, maillees fin au depart (segments < lmax), pas les cretes de courbure
ridge = ridge[np.linalg.norm(X[ridge[:,1]]-X[ridge[:,0]], axis=1) < lmax]
print("aretes de crete : %d segments" % len(ridge))
A = X[ridge[:,0]]; B = X[ridge[:,1]]; AB = B-A; L2 = np.sum(AB*AB, axis=1)
# normale aux sommets
vn = np.zeros((nv, 3))
for k in range(3): np.add.at(vn, T[:,k], fn*fa[:,None])
nrm = np.linalg.norm(vn, axis=1); orphan = nrm < 1e-30; vn[~orphan] /= nrm[~orphan, None]
d = np.full(nv, 1e9); tang = np.zeros((nv, 3))
for s in range(0, nv, 2000):
    Q = X[s:s+2000]
    t = np.clip(np.einsum('ijk,jk->ij', Q[:,None,:]-A[None], AB)/L2[None], 0, 1)
    D = np.linalg.norm(Q[:,None,:]-(A[None]+t[...,None]*AB[None]), axis=2)
    j = D.argmin(1); d[s:s+2000] = D[np.arange(len(Q)), j]; tang[s:s+2000] = AB[j]/np.sqrt(L2[j])[:,None]
hb = np.minimum(hfar, h0 + (r-1)*d)              # perpendiculaire a l'arete
ht = np.minimum(hfar, np.maximum(hal, hb))       # le long de l'arete
b = np.cross(vn, tang); nb = np.linalg.norm(b, axis=1)
bad = (nb < 1e-6) | orphan; b[~bad] /= nb[~bad, None]
iso = d > (hfar-h0)/(r-1)
with open(fout, 'w') as f:
    f.write("MeshVersionFormatted 2\n\nDimension 3\n\nSolAtVertices\n%d\n1 3\n" % nv)
    for k in range(nv):
        if iso[k] or bad[k]:
            h = ht[k] if not iso[k] else hfar; m = np.eye(3)/h**2
        else:
            t_ = tang[k]; b_ = b[k]; n_ = vn[k]
            m = np.outer(t_, t_)/ht[k]**2 + np.outer(b_, b_)/hb[k]**2 + np.outer(n_, n_)/ht[k]**2
        f.write("%.10g %.10g %.10g %.10g %.10g %.10g\n" % (m[0,0], m[0,1], m[1,1], m[0,2], m[1,2], m[2,2]))
    f.write("\nEnd\n")
print("sommets %d ; dans la zone anisotrope : %d ; d min %.2e" % (nv, (~iso).sum(), d.min()))
