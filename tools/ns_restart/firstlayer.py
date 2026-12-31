# firstlayer.py <run> <k> <premiere_couche.npz> [Tw] : T-Tw et (T-Tw)/d des mailles de premiere couche dans <run>/<r>_output_<k>.vtu
import sys, mmap, numpy as np
R, K, F = sys.argv[1], sys.argv[2], sys.argv[3]; Tw = float(sys.argv[4]) if len(sys.argv) > 4 else 1500.0
z = np.load(F); dT, G = [], []
for key in z.files:
    if key[0] != "i": continue
    r = key[1:]
    with open("%s/%s_output_%s.vtu" % (R, r, K), "rb") as f:
        m = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ); i = m.find(b"Name=\x27Temperature\x27")
        a = m.find(b">", i) + 1; b = m.find(b"</DataArray>", a); T = np.array(m[a:b].split(), float); m.close()
    t = T[z[key]] - Tw; dT.append(t); G.append(t / z["d" + r])
dT = np.concatenate(dT); G = np.concatenate(G)
print("1re couche (%d) : T-Tw med %.1f q99 %.0f max %.0f K, >100 K : %d ; (T-Tw)/d med %.3g K/m" % (len(dT), np.median(dT), np.quantile(dT, .99), dT.max(), (dT > 100).sum(), np.median(G)))
