#!/usr/bin/env python3
"""Metrique anisotrope pour mmg3d a partir d une solution subfvns (export_solution.py).

Hessienne nodale du Mach (valeurs nodales = moyenne volumique des mailles, puis gradient P1
deux fois, moyennes volumiques aux noeuds), metrique multi-echelle Lp (Loseille-Alauzet) :
  M = D det|H|^(-1/(2p+3)) |H|,  D = N^(2/3) (int det|H|^(p/(2p+3)))^(-2/3)
N = complexite visee (~ nombre de sommets). Valeurs propres bornees a [1/HMAX^2, 1/HMIN^2],
rapport d anisotropie <= AMAX (defaut 30), taille <= H_WALL a la paroi.
Ecrit <base>.mesh (Medit, refs : 1 sphere, 2 paroi) et <base>.sol (tenseur par sommet).

Clipping (H_CHOC=<m>) : en Euler la hessienne au choc croit sans fin avec le raffinement et
absorbe la complexite. Les valeurs propres sont bornees a 1/H_CHOC^2 et l echelle est reajustee
(dichotomie) pour que la metrique bornee ait la complexite N : le reste de l ecoulement en profite.

Boite de raffinement (BOX=x0,x1,y0,y1,z0,z1,h) : taille <= h dedans, prise dans la complexite N.
Variables : mach, p, rho, T (= p/rho).

Plusieurs variables (VARS=mach,p) : |H| de chacune divisee par son etendue, puis intersection
des tenseurs (reduction simultanee) avant la normalisation Lp.

Usage : python3 make_metric.py <solution.npz> <base_sortie> <complexite N>
        H_CHOC=0.02 [H_WALL=0.15] [VARS=mach,p] python3 make_metric.py ...
"""
import os
import sys

import numpy as np

GAMMA = 1.4
P_NORM = float(os.environ.get("P_NORM", "2.0"))
HMIN, HMAX = 3.8e-4, 0.05  # double ellipsoide : ARD x 0,077 (L = 0.215 m), HMAX borne par le domaine
AMAX = float(os.environ.get("AMAX", "30"))  # rapport d anisotropie max de la metrique
H_WALL = float(os.environ.get("H_WALL", "0.05"))  # plafond de taille a la paroi (m)
BODY_CENTER = np.array([-0.05, 0.0, 0.01])  # double ellipsoide
R_WALL = 0.15
X_OUT = 0.0571  # plan de sortie (culot)


def main():
    src, base, ncomp = sys.argv[1], sys.argv[2], float(sys.argv[3])
    d = np.load(src)
    P, C = d["P"], d["C"].astype(np.int64)
    rho, vel, p = d["rho"], d["vel"], d["p"]
    n = len(P)
    X = P[C]
    D = X[:, 1:] - X[:, :1]
    vol = np.linalg.det(D) / 6
    # orientation positive (mmg l exige)
    neg = vol < 0
    C[neg] = C[neg][:, [0, 2, 1, 3]]
    X = P[C]; D = X[:, 1:] - X[:, :1]; vol = np.abs(vol)
    Dinv = np.linalg.inv(D)

    vnode = np.zeros(n)
    for k in range(4):
        np.add.at(vnode, C[:, k], vol)

    def to_nodes(v):  # moyenne volumique aux noeuds (v : par tetra, scalaire ou vecteur)
        out = np.zeros((n,) + v.shape[1:])
        for k in range(4):
            np.add.at(out, C[:, k], v * vol.reshape((-1,) + (1,) * (v.ndim - 1)))
        return out / vnode.reshape((-1,) + (1,) * (v.ndim - 1))

    def p1_grad(f):  # gradient P1 par tetra d un champ nodal (scalaire ou vecteur)
        df = f[C[:, 1:]] - f[C[:, :1]]
        return np.einsum("eij,ej...->ei...", Dinv, df)

    def abs_hessian(phi):  # |H| nodal de phi / etendue de phi (sans dimension)
        fn = to_nodes(phi)
        H = to_nodes(p1_grad(to_nodes(p1_grad(fn))))
        H = 0.5 * (H + H.transpose(0, 2, 1))
        l, Q = np.linalg.eigh(H)
        return np.einsum("nij,nj,nkj->nik", Q, np.abs(l), Q) / (fn.max() - fn.min())

    def intersect(M1, M2):  # reduction simultanee : M1^1/2 (Q max(1,a) Q^T) M1^1/2
        l1, R1 = np.linalg.eigh(M1)
        l1 = np.maximum(l1, 1e-30 * l1.max())
        S = np.einsum("nij,nj,nkj->nik", R1, l1 ** -0.5, R1)
        Si = np.einsum("nij,nj,nkj->nik", R1, l1 ** 0.5, R1)
        a, Q = np.linalg.eigh(S @ M2 @ S)
        return Si @ np.einsum("nij,nj,nkj->nik", Q, np.maximum(a, 1.0), Q) @ Si

    mach = np.linalg.norm(vel, axis=1) / np.sqrt(GAMMA * p / rho)
    fields = {"mach": mach, "p": p, "rho": rho, "T": p / rho, "logrho": np.log(rho), "logp": np.log(p)}
    if "mach" in d.files:
        fields["machv"] = d["mach"]  # Mach du solveur (loi d etat tabulee)
    if "temp" in d.files:
        fields["tempv"] = d["temp"]  # temperature du solveur (table)
    names = os.environ.get("VARS", "mach").split(",")
    H = abs_hessian(fields[names[0]])
    for nm in names[1:]:
        H = intersect(H, abs_hessian(fields[nm]))
    lam, R = np.linalg.eigh(H)
    lam = np.maximum(np.abs(lam), 1e-12 * np.abs(lam).max())
    detH = lam.prod(1)
    ex = P_NORM / (2 * P_NORM + 3)
    Dn = ncomp ** (2.0 / 3.0) * ((detH ** ex) * vnode / 4).sum() ** (-2.0 / 3.0)
    lam_raw = Dn * detH[:, None] ** (-1.0 / (2 * P_NORM + 3)) * lam

    # bornes : tailles, anisotropie, paroi
    F = np.sort(np.concatenate([C[:, [0, 1, 2]], C[:, [0, 1, 3]],
                                C[:, [0, 2, 3]], C[:, [1, 2, 3]]]), 1)
    u, cnt = np.unique(F, axis=0, return_counts=True)
    bf = u[cnt == 1]
    bn = np.unique(bf)
    body = np.zeros(n, bool)
    body[bn[np.linalg.norm(P[bn] - BODY_CENTER, axis=1) < R_WALL]] = True
    onplane = np.zeros(n, bool); onplane[bn[P[bn, 0] > X_OUT - 1e-9]] = True
    body &= ~onplane
    h_choc = float(os.environ.get("H_CHOC", "0"))
    box = [float(v) for v in os.environ["BOX"].split(",")] if "BOX" in os.environ else None
    if box is not None:
        inbox = np.all((P >= box[0:6:2]) & (P <= box[1:6:2]), axis=1)
        print("BOX : %d noeuds, h <= %g" % (inbox.sum(), box[6]))
    hmin = max(HMIN, h_choc)

    def bound(s):
        lam = np.clip(s * lam_raw, 1 / HMAX ** 2, 1 / hmin ** 2)
        lam = np.maximum(lam, lam.max(1, keepdims=True) / AMAX ** 2)
        lam[body] = np.maximum(lam[body], 1 / H_WALL ** 2)
        if box is not None:  # taille <= h_box dans la boite (zone des volets)
            lam[inbox] = np.maximum(lam[inbox], 1 / box[6] ** 2)
        return lam, (np.sqrt(lam.prod(1)) * vnode / 4).sum()

    s = 1.0
    if h_choc > 0:
        lo, hi = 1e-3, 1e6
        for k in range(80):
            s = np.sqrt(lo * hi)
            lam, nv = bound(s)
            if abs(nv / ncomp - 1) < 0.002:
                break
            lo, hi = (s, hi) if nv < ncomp else (lo, s)
        if abs(nv / ncomp - 1) > 0.01:
            raise RuntimeError("complexite %g inatteignable avec H_CHOC %g (%g)" % (ncomp, h_choc, nv))
    lam, nv = bound(s)
    sat = lam.max(1) >= 0.999 / hmin ** 2
    print("H_CHOC %g : echelle x%.3g ; %.1f %% des noeuds et %.0f %% de la complexite a h = %g"
          % (h_choc, s, 100 * sat.mean(), 100 * (np.sqrt(lam.prod(1)) * vnode / 4)[sat].sum() / nv, hmin))
    M = np.einsum("nij,nj,nkj->nik", R, lam, R)
    # bruit d arrondi hors diagonale (1e-17) sur les metriques isotropes : il fait diverger
    # le solveur propre de mmg (MMG5_truncate_met3d : valeurs propres 0 0 x)
    tr = np.trace(M, axis1=1, axis2=2)[:, None, None]
    M[np.abs(M) < 1e-12 * tr] = 0.0

    h = 1 / np.sqrt(lam)
    nv_est = (np.sqrt(lam.prod(1)) * vnode / 4).sum()
    print("noeuds %d, tetras %d ; h min/med %.4f %.4f ; anisotropie med/max %.1f %.1f ; "
          "sommets attendus ~%.0f" % (n, len(C), h.min(), np.median(h.min(1)),
                                      np.median(h.max(1) / h.min(1)), (h.max(1) / h.min(1)).max(),
                                      nv_est))

    # faces de bord orientees (normale sortante n importe pas pour mmg) et references
    bc = P[bf].mean(1)
    ref = np.where(np.linalg.norm(bc - BODY_CENTER, axis=1) < R_WALL, 2, 1)
    ref[np.all(P[bf, 0] > X_OUT - 1e-9, axis=1)] = 3
    with open(base + ".mesh", "w") as f:
        f.write("MeshVersionFormatted 2\nDimension 3\nVertices\n%d\n" % n)
        np.savetxt(f, np.c_[P, np.zeros(n)], fmt="%.17g %.17g %.17g %d")
        f.write("Triangles\n%d\n" % len(bf))
        np.savetxt(f, np.c_[bf + 1, ref], fmt="%d")
        f.write("Tetrahedra\n%d\n" % len(C))
        np.savetxt(f, np.c_[C + 1, np.zeros(len(C), int)], fmt="%d")
        f.write("End\n")
    with open(base + ".sol", "w") as f:
        f.write("MeshVersionFormatted 2\nDimension 3\nSolAtVertices\n%d\n1 3\n" % n)
        # format fichier Medit : triangle inferieur par lignes (m11 m21 m22 m31 m32 m33),
        # different de l ordre de l API MMG3D_Set_tensorSol (m11 m12 m13 m22 m23 m33)
        np.savetxt(f, np.c_[M[:, 0, 0], M[:, 1, 0], M[:, 1, 1], M[:, 2, 0], M[:, 2, 1], M[:, 2, 2]],
                   fmt="%.10g")
        f.write("End\n")


if __name__ == "__main__":
    main()
