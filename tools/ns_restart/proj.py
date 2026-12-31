# usage : proj.py <src_dir> <tgt_dir> <out_dir>
# injection au centre le plus proche (= project_sol_box) de la solution wobl sur le maillage wbl,
# ecrit les fichiers de restart par rang lus par restart_from_vtu_file, et des diagnostics
import sys, os, glob, re, mmap
import numpy as np
from scipy.spatial import cKDTree

def arrays(fn, names):
    with open(fn, 'rb') as f:
        m = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
        out = {}
        for n in names:
            i = m.find(("Name='%s'" % n).encode())
            if i < 0: raise RuntimeError('%s absent de %s' % (n, fn))
            a = m.find(b'>', i) + 1; b = m.find(b'</DataArray>', a)
            out[n] = np.array(m[a:b].split(), dtype=float)
        m.close()
    return out

def load(d, tgt=False):
    fs = sorted(glob.glob(d + '/*_output_-1.vtu'), key=lambda s: int(os.path.basename(s).split('_')[0]))
    R = []
    for fn in fs:
        A = arrays(fn, ['Points', 'connectivity', 'offsets', 'Centroid', 'Density', 'Momentum', 'Energy'])
        P = A['Points'].reshape(-1, 3); con = A['connectivity'].astype(np.int64); off = A['offsets'].astype(np.int64)
        c = A['Centroid'].reshape(-1, 3); nc = len(c)
        st = np.concatenate([[0], off[:-1]]); nv = off - st
        # taille de maille : distance max centre-sommet
        h = np.zeros(nc)
        for k in range(nv.max()):
            ok = nv > k
            h[ok] = np.maximum(h[ok], np.linalg.norm(P[con[st[ok] + k]] - c[ok], axis=1))
        R.append(dict(fn=fn, rank=int(os.path.basename(fn).split('_')[0]), c=c, h=h, nv=nv,
                      rho=A['Density'], mom=A['Momentum'].reshape(-1, 3), E=A['Energy']))
    return R

src_dir, tgt_dir, out_dir = sys.argv[1:4]
os.makedirs(out_dir, exist_ok=True)
S = load(src_dir); T = load(tgt_dir)
sc = np.vstack([s['c'] for s in S]); sh = np.concatenate([s['h'] for s in S])
srho = np.concatenate([s['rho'] for s in S]); smom = np.vstack([s['mom'] for s in S]); sE = np.concatenate([s['E'] for s in S])
print('source : %d mailles, %d rangs ; cible : %d mailles, %d rangs' % (len(sc), len(S), sum(len(t['c']) for t in T), len(T)))
tree = cKDTree(sc)
H1 = " <DataArray type='Float64' Name='%s' format='ascii' NumberOfComponents='%d'>\n"
allD = []
for t in T:
    d, i = tree.query(t['c'], k=1)
    rho, mom, E = srho[i], smom[i], sE[i]
    if not (np.all(np.isfinite(rho)) and rho.min() > 0 and np.all(np.isfinite(E))):
        raise RuntimeError('etat source non admissible rang %d' % t['rank'])
    with open('%s/%d_proj_wobl.vtu' % (out_dir, t['rank']), 'w') as f:
        f.write(H1 % ('Density', 1)); np.savetxt(f, rho, fmt='%.17g'); f.write(' </DataArray>\n')
        f.write(H1 % ('Momentum', 3)); np.savetxt(f, mom, fmt='%.17g'); f.write(' </DataArray>\n')
        f.write(H1 % ('Energy', 1)); np.savetxt(f, E, fmt='%.17g'); f.write(' </DataArray>\n')
    u_p = mom / rho[:, None]; u_t = t['mom'] / t['rho'][:, None]
    allD.append(np.column_stack([t['c'], d, sh[i], t['nv'], rho, t['rho'], np.linalg.norm(u_p, axis=1),
                                 np.linalg.norm(u_t, axis=1), np.sum(u_p * u_t, axis=1)]))
D = np.vstack(allD)
x, y, z, d, hs, nv, rp, rt, up, ut, dot = D.T
r = np.hypot(y, z); pr = nv == 6
print('rho projetee : min %.3e ; prismes : %d' % (rp.min(), pr.sum()))
q = d / hs
print('distance au centre source / taille source : med %.2f, q99 %.2f, max %.2f ; > 1 : %d ; > 2 : %d'
      % (np.median(q), np.quantile(q, .99), q.max(), (q > 1).sum(), (q > 2).sum()))
# comparaison a la solution two_wave sur le meme maillage (meme cote de paroi attendu)
U = np.quantile(ut, .99)
cosang = dot / np.maximum(up * ut, 1e-30)
bad = (up > .1 * U) & (ut > .1 * U) & (cosang < np.cos(np.radians(60)))
badr = (rp / rt > 10) | (rp / rt < .1)
for lab, m in [('vitesse a > 60 deg de two_wave', bad), ('rho a un facteur > 10 de two_wave', badr)]:
    print('%s : %d mailles (%d prismes)' % (lab, m.sum(), (m & pr).sum()), end='')
    if m.sum():
        print(' ; x %.3f..%.3f med %.3f ; r %.3f..%.3f med %.3f'
              % (x[m].min(), x[m].max(), np.median(x[m]), r[m].min(), r[m].max(), np.median(r[m])), end='')
    print()
np.save(out_dir + '/diag.npy', D)
