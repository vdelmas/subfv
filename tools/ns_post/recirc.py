# recirculation a la jonction corps/volets du PRE-X : cellules a u_x<0 a moins de DMAX de l intrados, x in [3.3,4.4]
# usage : python recirc.py <dossier_run> <k> <tag> ; lit les <r>_coeffs_k.vtu (paroi) et <r>_output_k.vtu (volume), ascii
import sys, glob, re, numpy as np
from multiprocessing import Pool
d, k, tag = sys.argv[1], sys.argv[2], sys.argv[3]
X0, X1, H, DMAX = 3.3, 4.4, 0.005, 0.03
def arr(txt, name):
    m = re.search(r"<DataArray[^>]*Name=.%s.[^>]*>(.*?)</DataArray>" % name, txt, re.S)
    return np.array(m.group(1).split(), float).reshape(-1, 3)
def wall(f):
    t = open(f).read(); c = arr(t, "Centroid"); return c[(c[:, 0] > X0) & (c[:, 0] < X1)]
def vol(f):
    t = open(f).read(); c = arr(t, "Centroid"); m = (c[:, 0] > X0) & (c[:, 0] < X1)
    if not m.any(): return np.zeros((0, 6))
    v = arr(t, "Velocity"); return np.c_[c[m], v[m]]
fw = sorted(glob.glob("%s/*_coeffs_%s.vtu" % (d, k))); fv = sorted(glob.glob("%s/*_output_%s.vtu" % (d, k)))
assert len(fw) == len(fv) == 64, (len(fw), len(fv))
with Pool(16) as p: W = np.vstack(p.map(wall, fw)); V = np.vstack(p.map(vol, fv))
# paroi d intrados : z min des faces par case (x,y) de H
ix = lambda a: np.floor((a[:, 0] - X0) / H).astype(int); iy = lambda a: np.floor((a[:, 1] + 1.5) / H).astype(int)
nx, ny = int((X1 - X0) / H) + 2, int(3.0 / H) + 2
zw = np.full((nx, ny), np.inf); np.minimum.at(zw, (ix(W), iy(W)), W[:, 2])
a, b = ix(V), iy(V); ok = (a >= 0) & (a < nx) & (b >= 0) & (b < ny); V = V[ok]; dz = V[:, 2] - zw[a[ok], b[ok]]
n = (dz > -1e-4) & (dz < DMAX); V, dz = V[n], dz[n]
r = V[:, 3] < 0
print("%s it-tag : %d cellules a moins de %.0f mm de l intrados (x %.1f-%.1f), %d a u_x<0" % (tag, len(V), DMAX * 1e3, X0, X1, r.sum()))
for y0 in (0.3, -0.3):
    s = np.abs(V[:, 1] - y0) < 0.01
    rs = s & r & (V[:, 0] < 3.95)
    print("  y=%+.1f : amont charniere (x<3.95) u_x<0 : %d cellules%s" % (y0, rs.sum(), ", x de %.3f a %.3f, hauteur max %.1f mm" % (V[rs, 0].min(), V[rs, 0].max(), dz[rs].max() * 1e3) if rs.any() else ""))
    for x0 in (3.70, 3.80, 3.85, 3.90, 3.94):
        c = s & (np.abs(V[:, 0] - x0) < 0.005) & (dz < 0.005)
        if c.any(): print("    x=%.2f : u_x min a moins de 5 mm de la paroi %.1f m/s (%d cellules)" % (x0, V[c, 3].min(), c.sum()))
up = r & (V[:, 0] < 3.95)
print("  toutes envergures, amont charniere : %d cellules u_x<0%s" % (up.sum(), ", x min %.3f, |y| %.3f-%.3f" % (V[up, 0].min(), np.abs(V[up, 1]).min(), np.abs(V[up, 1]).max()) if up.any() else ""))
np.savez_compressed("recirc_%s.npz" % tag, V=V, dz=dz)
