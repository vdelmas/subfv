# firstlayer_prep.py <proj_p1 dir> : mailles de premiere couche (distance a la paroi < 2e-6, paroi en triangles autour des centres de faces)
# par rang, depuis diag.npy (X, d, ...) et cible_cache_fan.npz (decoupage par rang) -> premiere_couche.npz
import sys, numpy as np
P = sys.argv[1]; D = np.load(P + "/diag.npy", mmap_mode="r"); z = np.load(P + "/cible_cache_fan.npz")
out = {}
for r, a, b in z["parts"]:
    d = np.asarray(D[a:b, 3]); x = np.asarray(D[a:b, 0]); m = np.flatnonzero(d < 2e-6)
    out["i%d" % r] = m; out["d%d" % r] = d[m]; out["x%d" % r] = x[m]
np.savez(P + "/premiere_couche.npz", **out); print("mailles de premiere couche :", sum(len(v) for k, v in out.items() if k[0] == "i"))
