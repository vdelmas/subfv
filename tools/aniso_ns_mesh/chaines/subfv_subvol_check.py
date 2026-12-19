import sys, numpy as np
# volumes de coin (sub_elem) de subfv sur un .msh 4.1 ASCII, formules de mesh_geometry_module
f = sys.argv[1]
txt = open(f, 'rb').read()
def sec(name):
    a = txt.index(b'$' + name) + len(name) + 1; b = txt.index(b'$End' + name)
    return np.array(txt[a:b].split(), dtype=np.float64)
nd = sec(b'Nodes'); nb = int(nd[0]); maxtag = int(nd[3]); X = np.zeros((maxtag + 1, 3)); p = 4
for _ in range(nb):
    n = int(nd[p + 3]); p += 4; tags = nd[p:p + n].astype(np.int64); p += n
    X[tags] = nd[p:p + 3 * n].reshape(n, 3); p += 3 * n
el = sec(b'Elements'); nb = int(el[0]); p = 4; E = {}
NV = {4: 4, 5: 8, 6: 6, 7: 5}
for _ in range(nb):
    t = int(el[p + 2]); n = int(el[p + 3]); p += 4
    nn = {1: 2, 2: 3, 3: 4, 15: 1}.get(t, NV.get(t, 0))
    blk = el[p:p + n * (nn + 1)].reshape(n, nn + 1); p += n * (nn + 1)
    if t in NV: E.setdefault(t, []).append(blk[:, 1:].astype(np.int64))
del el, nd, txt
FACES = {4: [(0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3)],
         5: [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)],
         6: [(0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)],
         7: [(0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)]}
NAME = {4: 'tetra', 5: 'hexa', 6: 'prisme', 7: 'pyramide'}
def trip(a, b, c): return np.einsum('ij,ij->i', np.cross(a, b), c)
def fcent(P):
    g = sum(P) / len(P); c = 0; s = 0
    for k in range(len(P)):
        a = 0.5 * np.linalg.norm(np.cross(P[k] - g, P[(k + 1) % len(P)] - g), axis=1)[:, None]
        c = c + a * (P[k] + P[(k + 1) % len(P)] + g) / 3; s = s + a
    return c / s
out = []
for t, L in E.items():
    C = np.concatenate(L); V = [X[C[:, k]] for k in range(C.shape[1])]
    cg = sum(V) / len(V); cfs = [fcent([V[k] for k in fc]) for fc in FACES[t]]
    cen = 0; vt = 0
    for fc, cf in zip(FACES[t], cfs):
        for k in range(len(fc)):
            a, b = V[fc[k]], V[fc[(k + 1) % len(fc)]]; v = trip(a - cf, b - cf, cf - cg) / 6
            cen = cen + v[:, None] * (a + b + cf + cg) / 4; vt = vt + v
    ce = cen / vt[:, None]
    sub = np.zeros((len(C), C.shape[1]))
    for fc, cf in zip(FACES[t], cfs):
        m = len(fc)
        for k in range(m):
            cp = V[fc[k]]; cpm = 0.5 * (V[fc[k - 1]] + cp); cpp = 0.5 * (V[fc[(k + 1) % m]] + cp)
            sub[:, fc[k]] += (trip(cpm - cf, cp - cf, cf - ce) + trip(cp - cf, cpp - cf, cf - ce)) / 6
    r = sub.min(1) / vt; bad = np.where(sub.min(1) <= 0)[0]
    print(f"{NAME[t]:9s} {len(C):8d} vol<=0 {np.sum(vt<=0):6d}  sous-vol<=0 {len(bad):6d}  min ratio sous/vol {r.min():.3e}  ratio<1e-3 {np.sum(r<1e-3)}")
    for i in bad[:3]: print('   ex', ce[i], 'vol', vt[i], 'sous', sub[i])
    if len(bad): out.append(np.c_[np.full(len(bad), t), ce[bad], r[bad]])
if out: np.savetxt(sys.argv[2], np.concatenate(out), fmt='%d %.6g %.6g %.6g %.3e')
if len(sys.argv) > 3:
    C = np.concatenate(E[5]); V = X[C]; cg = V.mean(1)
    i = np.argmin(np.linalg.norm(cg - np.array([4.0007386, 0.05654011, -0.70043564]), axis=1))
    np.set_printoptions(precision=6, suppress=False, linewidth=150)
    print('noeuds', C[i]); print(V[i]); print('aretes 0-4..3-7', np.linalg.norm(V[i, 4:] - V[i, :4], axis=1))
    print('aretes base', [np.linalg.norm(V[i, (k + 1) % 4] - V[i, k]) for k in range(4)])
