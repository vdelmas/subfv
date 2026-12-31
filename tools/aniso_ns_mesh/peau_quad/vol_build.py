#!/usr/bin/env python3
"""Volume entre le dessus de la couche (bl.npz) et la sphere d un maillage existant (OPEN_X=x : sortie plane, outflow_surf = 3).
  surf  bl.npz ancien.msh surf.msh pyr.npz : pyramides sur les quads du dessus + dessus de couche (quads+tris, surface 2) + sphere side_surf (surface 1), msh2 discret
  base  vol.msh base.mesh               : tetras gmsh -> medit pour mmg3d (refs : 1 sphere, 2 autres)
  merge bl.npz pyr.npz mmg.mesh out.msh : couche + pyramides + tetras mmg, conformite face par face, msh2.2 (side_surf, wall_surf, fluid)"""
import sys, numpy as np, gmsh
from scipy.spatial import cKDTree
cmd = sys.argv[1]
import os
OPEN_X = float(os.environ["OPEN_X"]) if "OPEN_X" in os.environ else None  # sortie plane x = OPEN_X (outflow_surf = 3)

def loops(E):  # aretes non orientees -> boucles ordonnees de noeuds
    adj = {}
    for a, b in E: adj.setdefault(a, []).append(b); adj.setdefault(b, []).append(a)
    if any(len(v) != 2 for v in adj.values()): sys.exit("ECHEC : contour non manifold")
    seen, out = set(), []
    for s0 in adj:
        if s0 in seen: continue
        lp = [s0]; seen.add(s0); p, c = s0, adj[s0][0]
        while c != s0: lp.append(c); seen.add(c); p, c = c, (adj[c][0] if adj[c][1] == p else adj[c][1])
        out.append(lp)
    return out

def annulus(V, Ein, Eout):  # couronne plane entre deux contours (noeuds de bord imposes), renvoie nouveaux noeuds + triangles
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("couronne")
    L = loops(Ein) + loops(Eout); pt = {}; cl = []
    for lp in L:
        m = len(lp); h = 0.5 * (np.linalg.norm(V[lp] - V[np.roll(lp, 1)], axis=1) + np.linalg.norm(V[lp] - V[np.roll(lp, -1)], axis=1))
        for k, i in enumerate(lp): pt[i] = gmsh.model.geo.addPoint(*V[i], h[k])
        ln = [gmsh.model.geo.addLine(pt[lp[k]], pt[lp[(k + 1) % m]]) for k in range(m)]
        cl.append((gmsh.model.geo.addCurveLoop(ln), ln, np.ptp(V[lp], 0).max()))
    cl.sort(key=lambda c: -c[2])
    gmsh.model.geo.addPlaneSurface([c[0] for c in cl]); gmsh.model.geo.synchronize()
    for c in cl:
        for l in c[1]: gmsh.model.mesh.setTransfiniteCurve(l, 2)
    hin = np.median(np.linalg.norm(V[Ein[:, 0]] - V[Ein[:, 1]], axis=1)); f = gmsh.model.mesh.field  # h = h_contour + 0.15 d
    f.add("Distance", 1); f.setNumbers(1, "CurvesList", cl[-1][1]); f.setNumber(1, "Sampling", 20)
    f.add("MathEval", 2); f.setString(2, "F", "%g + 0.15*F1" % hin); f.setAsBackgroundMesh(2)
    for k, v in (("Mesh.MeshSizeFromPoints", 0), ("Mesh.MeshSizeExtendFromBoundary", 0), ("Mesh.MeshSizeMax", cl[0][2] / 20), ("Mesh.Algorithm", 6)): gmsh.option.setNumber(k, v)
    gmsh.model.mesh.generate(2)
    tags, Xn, _ = gmsh.model.mesh.getNodes(); Xn = Xn.reshape(-1, 3)
    T = gmsh.model.mesh.getElementsByType(2)[1].reshape(-1, 3); gmsh.finalize()
    ids = np.array(list(pt.keys())); dd, jj = cKDTree(V[ids]).query(Xn); g = {}
    new = []
    for t, d_, j_, x in zip(tags, dd, jj, Xn):
        if d_ < 1e-12: g[t] = ids[j_]
        else: g[t] = len(V) + len(new); new.append(x)
    new = np.array(new).reshape(-1, 3); new[:, 0] = OPEN_X
    print("couronne : contours %s noeuds, %d noeuds interieurs, %d triangles" % ([len(lp) for lp in L], len(new), len(T)))
    return new, np.vectorize(g.get)(T)

def wmsh2(fn, V, blocks, phys):  # blocks : liste (type gmsh, connectivite 0-based, physique)
    with open(fn, 'w') as f:
        f.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n%d\n' % len(phys))
        for d, t, nm in phys: f.write('%d %d "%s"\n' % (d, t, nm))
        f.write('$EndPhysicalNames\n$Nodes\n%d\n' % len(V)); np.savetxt(f, np.c_[np.arange(1, len(V) + 1), V], fmt='%d %.17g %.17g %.17g')
        f.write('$EndNodes\n$Elements\n%d\n' % sum(len(b[1]) for b in blocks)); k = 0
        for t, E, p in blocks:
            if not len(E): continue
            m = len(E); np.savetxt(f, np.c_[np.arange(k + 1, k + m + 1), np.full(m, t), np.full(m, 2), np.full(m, p), np.full(m, p), E + 1], fmt='%d'); k += m
        f.write('$EndElements\n')

def sphere_of(fn):
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.open(fn)
    tags, X, _ = gmsh.model.mesh.getNodes(); X = X.reshape(-1, 3); idx = np.zeros(tags.max() + 1, int); idx[tags] = np.arange(len(tags))
    ph = [t for d, t in gmsh.model.getPhysicalGroups(2) if gmsh.model.getPhysicalName(2, t) == 'side_surf'][0]
    T = []
    for e in gmsh.model.getEntitiesForPhysicalGroup(2, ph):
        ty, _, nd = gmsh.model.mesh.getElements(2, e); T.append(idx[nd[0].reshape(-1, 3)])
    gmsh.finalize(); T = np.concatenate(T); u = np.unique(T); g = -np.ones(len(X), int); g[u] = np.arange(len(u))
    return X[u], g[T]

def crossing(V, Seg, Tri):  # aretes contre triangles sans noeud commun (Moller-Trumbore), renvoie les paires touchees
    P = V[Tri]; c = P.mean(1); rho = np.linalg.norm(P - c[:, None], axis=2).max(1)
    S0, S1 = V[Seg[:, 0]], V[Seg[:, 1]]; m = 0.5 * (S0 + S1); hs = 0.5 * np.linalg.norm(S1 - S0, axis=1)
    out_s, out_t = [], []; edges = np.quantile(rho, np.linspace(0, 1, 9)); edges[-1] += 1
    for k in range(8):
        sel = np.flatnonzero((rho >= edges[k]) & (rho < edges[k + 1]))
        if not len(sel): continue
        tr = cKDTree(c[sel]); rq = hs + rho[sel].max()
        for i0 in range(0, len(Seg), 20000):
            ii = np.arange(i0, min(i0 + 20000, len(Seg))); lst = tr.query_ball_point(m[ii], rq[ii])
            si = np.repeat(ii, [len(l) for l in lst])
            if not len(si): continue
            ti = sel[np.concatenate([np.asarray(l, int) for l in lst])]
            keep = ~((Tri[ti] == Seg[si, 0:1]) | (Tri[ti] == Seg[si, 1:2])).any(1); si, ti = si[keep], ti[keep]
            a_, b_, c_ = P[ti, 0], P[ti, 1], P[ti, 2]; p0, d_ = S0[si], S1[si] - S0[si]
            e1, e2 = b_ - a_, c_ - a_; h = np.cross(d_, e2); det = (e1 * h).sum(1); ok = np.abs(det) > 1e-30
            f = np.where(ok, 1 / np.where(ok, det, 1), 0); s_ = p0 - a_; u = f * (s_ * h).sum(1); q = np.cross(s_, e1)
            v = f * (d_ * q).sum(1); t = f * (e2 * q).sum(1); e = 1e-9
            hit = ok & (u > -e) & (v > -e) & (u + v < 1 + e) & (t > -e) & (t < 1 + e)
            out_s.append(si[hit]); out_t.append(ti[hit])
    return np.concatenate(out_s) if out_s else np.zeros(0, int), np.concatenate(out_t) if out_t else np.zeros(0, int)

if cmd == 'surf':
    d = np.load(sys.argv[2]); nv, n = int(d['nv']), int(d['n']); Xa = d['X']; Xt = Xa[n * nv:(n + 1) * nv]; Q, T3 = d['Q'], d['T3']
    # quads du dessus a coin rentrant ou plat : colonne coupee en 2 prismes (meme diagonale a toutes les couches)
    B = Xt[Q]; Av = 0.5 * np.cross(B[:, 2] - B[:, 0], B[:, 3] - B[:, 1]); nq = Av / np.linalg.norm(Av, axis=1)[:, None]
    sn = np.stack([(np.cross(B[:, (j + 1) % 4] - B[:, j], B[:, (j - 1) % 4] - B[:, j]) * nq).sum(1)
                   / np.linalg.norm(B[:, (j + 1) % 4] - B[:, j], axis=1) / np.linalg.norm(B[:, (j - 1) % 4] - B[:, j], axis=1) for j in range(4)], 1)
    nc = np.flatnonzero((sn <= 0.05).any(1)) if __import__('os').environ.get('SPLIT') else np.zeros(0, int)
    def prism_ok(T):  # tetras de coin positifs a toutes les couches
        ok = np.ones(len(T), bool)
        for l in range(n):
            Bl, Ul = Xa[l * nv + T], Xa[(l + 1) * nv + T]
            for j in range(3):
                p, q = (j - 1) % 3, (j + 1) % 3
                ok &= ((np.cross(Bl[:, q] - Bl[:, j], Bl[:, p] - Bl[:, j]) * (Ul[:, j] - Bl[:, j])).sum(1) > 0) & ((np.cross(Ul[:, p] - Ul[:, j], Ul[:, q] - Ul[:, j]) * (Bl[:, j] - Ul[:, j])).sum(1) > 0)
        return ok
    def split(Q, T3, nc):
        R = Q[nc]; o02 = prism_ok(R[:, [0, 1, 2]]) & prism_ok(R[:, [0, 2, 3]]); o13 = prism_ok(R[:, [1, 2, 3]]) & prism_ok(R[:, [1, 3, 0]])
        print("colonnes coupees en prismes : %d ; diagonale 0-2 valide %d, 1-3 valide %d, aucune %d" % (len(nc), o02.sum(), o13.sum(), (~o02 & ~o13).sum()), flush=True)
        if (~o02 & ~o13).any(): sys.exit("ECHEC : colonne non decoupable")
        newT = np.where(o02[:, None, None], np.stack([R[:, [0, 1, 2]], R[:, [0, 2, 3]]], 1), np.stack([R[:, [1, 2, 3]], R[:, [1, 3, 0]]], 1)).reshape(-1, 3)
        return np.delete(Q, nc, 0), np.r_[T3, newT]
    if len(nc): Q, T3 = split(Q, T3, nc)
    def star_build(ids):  # derniere couche en etoile autour du centre : 5 pyramides + 2 tetras ; diagonale du dessus au choix
        b = Xa[(n - 1) * nv + Q[ids]]; t = Xa[n * nv + Q[ids]]; M = np.r_['1', b, t].mean(1)
        def pyr_ok(Bq):
            ok = np.ones(len(ids), bool)
            for j_ in range(4):
                ok &= (np.cross(Bq[:, (j_ + 1) % 4] - Bq[:, j_], Bq[:, (j_ - 1) % 4] - Bq[:, j_]) * (M - Bq[:, j_])).sum(1) > 0
            return ok
        bases = [b] + [np.stack([b[:, j_], t[:, j_], t[:, (j_ + 1) % 4], b[:, (j_ + 1) % 4]], 1) for j_ in range(4)]
        okp = np.all([pyr_ok(x) for x in bases], 0); res = []
        for dg in ((0, 1, 2, 0, 2, 3), (1, 2, 3, 1, 3, 0)):
            T1, T2 = t[:, list(dg[:3])], t[:, list(dg[3:])]
            vt = lambda T: (np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]) * (M - T[:, 0])).sum(1) < 0
            res.append(okp & vt(T1) & vt(T2))
        return res, M
    star = np.zeros(len(Q), bool)
    for rnd in range(4):
        Qp = Q[~star]; ks = np.flatnonzero(star)
        (o0, o1), XM = star_build(ks) if len(ks) else ((np.zeros(0, bool), np.zeros(0, bool)), np.zeros((0, 3)))
        if len(ks):
            print("colonnes en etoile : %d ; diagonale 0-2 valide %d, 1-3 valide %d, aucune %d" % (len(ks), o0.sum(), o1.sum(), (~o0 & ~o1).sum()), flush=True)
            if (~o0 & ~o1).any():
                for c_ in Xt[Q[ks[~o0 & ~o1]]].mean(1): print("etoile invalide en x %.4f y %+.4f z %+.4f" % tuple(c_))
                sys.exit("ECHEC : etoile invalide")
        R = Q[ks]; Ts_top = np.where(o0[:, None, None], np.stack([R[:, [0, 1, 2]], R[:, [0, 2, 3]]], 1), np.stack([R[:, [1, 2, 3]], R[:, [1, 3, 0]]], 1)).reshape(-1, 3)
        # pyramide sur chaque quad du dessus : sommet a alpha*sqrt(aire) dans la direction des colonnes
        B = Xt[Qp]; Av = 0.5 * np.cross(B[:, 2] - B[:, 0], B[:, 3] - B[:, 1]); ar = np.linalg.norm(Av, axis=1)
        cq = B.mean(1); hq = np.sqrt(ar); al = np.full(len(Qp), 0.5); nq_ = len(Qp)
        dc = (Xt - Xa[(n - 1) * nv:n * nv])[Qp].sum(1); nq = dc / np.linalg.norm(dc, axis=1)[:, None]
        Seg0 = np.unique(np.sort(np.r_[Q[:, [0, 1]], Q[:, [1, 2]], Q[:, [2, 3]], Q[:, [3, 0]], T3[:, [0, 1]], T3[:, [1, 2]], T3[:, [2, 0]], Ts_top[:, [0, 2]]], 1), axis=0)
        flaky = np.zeros(nq_, bool); done = False
        for it in range(30):
            Ap = cq + (al * hq)[:, None] * nq; V = np.r_[Xt, Ap]; ia = nv + np.arange(nq_)
            ok = np.ones(nq_, bool)
            for j_ in range(4):
                p, q = (j_ - 1) % 4, (j_ + 1) % 4
                ok &= (np.cross(B[:, q] - B[:, j_], B[:, p] - B[:, j_]) * (Ap - B[:, j_])).sum(1) > 0
            Tri = np.r_[T3, Ts_top, np.c_[Qp[:, 0], Qp[:, 1], ia], np.c_[Qp[:, 1], Qp[:, 2], ia], np.c_[Qp[:, 2], Qp[:, 3], ia], np.c_[Qp[:, 3], Qp[:, 0], ia]]
            Seg = np.r_[Seg0, np.c_[Qp[:, 0], ia], np.c_[Qp[:, 1], ia], np.c_[Qp[:, 2], ia], np.c_[Qp[:, 3], ia]]
            si, ti = crossing(V, Seg, Tri)
            bn = np.zeros(len(V), bool); bn[Seg[si].ravel()] = True; bn[Tri[ti].ravel()] = True
            hitq = bn[ia] | bn[Qp].any(1)
            print("tour %d passe %d : pyramides retournees %d, intersections %d (quads touches %d), alpha min %.3g" % (rnd, it, (~ok).sum(), len(si), hitq.sum(), al.min()), flush=True)
            if ok.all() and not len(si): done = True; break
            if it >= 20: flaky |= ~ok | hitq
            al[hitq] *= 0.7; al[~ok & ~hitq] = np.minimum(al[~ok & ~hitq] * 1.4, 3.0)
        if done: break
        star[np.flatnonzero(~star)[flaky]] = True
    else: sys.exit("ECHEC : pyramides")
    np.savez(sys.argv[6], X=Xa, nv=nv, n=n, Q=Q, T3=T3, star=star)
    print("alpha : min %.3g, q01 %.3g, med %.3g, max %.3g ; reduites %d, augmentees %d" % (al.min(), np.quantile(al, .01), np.median(al), al.max(), (al < 0.5).sum(), (al > 0.5).sum()))
    # elements des etoiles en coordonnees (recolles par le plus proche noeud a la fusion)
    bq = Xa[(n - 1) * nv + R]; tq = Xa[n * nv + R]
    SP = np.concatenate([bq[:, None]] + [np.stack([bq[:, j_], tq[:, j_], tq[:, (j_ + 1) % 4], bq[:, (j_ + 1) % 4]], 1)[:, None] for j_ in range(4)], 1)
    SP = np.concatenate([SP, np.repeat(XM[:, None, None], 5, 1)], 2).reshape(-1, 5, 3)
    ST = np.concatenate([Xa[n * nv + Ts_top], np.repeat(XM, 2, 0)[:, None]], 1)
    Vs, Ts = sphere_of(sys.argv[3]); V = np.r_[V, Vs]
    blk, phys = [(2, Tri, 2), (2, Ts + nv + nq_, 1)], [(2, 1, 'side_surf'), (2, 2, 'wall_surf')]
    if OPEN_X is not None:
        print("x max des sommets de pyramide - OPEN_X : %.2e" % (Ap[:, 0].max() - OPEN_X))
        if Ap[:, 0].max() > OPEN_X + 1e-9: sys.exit("ECHEC : pyramide au-dela du plan de sortie")
        e = np.sort(np.r_[Q[:, [0, 1]], Q[:, [1, 2]], Q[:, [2, 3]], Q[:, [3, 0]], T3[:, [0, 1]], T3[:, [1, 2]], T3[:, [2, 0]]], 1); u, c = np.unique(e, axis=0, return_counts=True); Ein = u[c == 1]
        e = np.sort(np.r_[Ts[:, [0, 1]], Ts[:, [1, 2]], Ts[:, [2, 0]]], 1); u, c = np.unique(e, axis=0, return_counts=True); Eout = u[c == 1] + nv + nq_
        Xn, Ta = annulus(V, Ein, Eout); V = np.r_[V, Xn]; blk.append((2, Ta, 3)); phys.append((2, 3, 'outflow_surf'))
    wmsh2(sys.argv[4], V, blk, phys)
    np.savez(sys.argv[5], XP=np.r_[np.concatenate([B, Ap[:, None]], 1), SP], XT=ST, XM=XM)
    print("dessus : %d pyramides, %d etoiles, %d triangles ; sphere %d triangles" % (nq_, len(ks), len(T3) + len(Ts_top), len(Ts)))

elif cmd == 'base':
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.open(sys.argv[2])
    tags, X, _ = gmsh.model.mesh.getNodes(); X = X.reshape(-1, 3); idx = np.zeros(tags.max() + 1, int); idx[tags] = np.arange(len(tags))
    Tt = idx[gmsh.model.mesh.getElementsByType(4)[1].reshape(-1, 4)]
    py = gmsh.model.mesh.getElementsByType(7); P = idx[py[1].reshape(-1, 5)] if len(py[0]) else np.zeros((0, 5), int)
    q = gmsh.model.mesh.getElementQualities(py[0], "minDetJac") if len(py[0]) else np.zeros(0)
    _, xs, _ = gmsh.model.mesh.getNodes(2, 1, True); xs = xs.reshape(-1, 3); gmsh.finalize()
    print("gmsh : %d tetras, %d pyramides (minDetJac <= 0 : %d)" % (len(Tt), len(P), (q <= 0).sum()))
    vol = np.einsum('ij,ij->i', np.cross(X[Tt[:, 1]] - X[Tt[:, 0]], X[Tt[:, 2]] - X[Tt[:, 0]]), X[Tt[:, 3]] - X[Tt[:, 0]])
    print("tetras gmsh volume <= 0 : %d" % (vol <= 0).sum()); neg = vol < 0; Tt[neg] = Tt[neg][:, [0, 2, 1, 3]]
    Fc = np.r_[Tt[:, [1, 2, 3]], Tt[:, [0, 3, 2]], Tt[:, [0, 1, 3]], Tt[:, [0, 2, 1]]]
    s = np.sort(Fc, 1); u, inv, cnt = np.unique(s, axis=0, return_inverse=True, return_counts=True); B = Fc[cnt[inv] == 1]
    on_sph = np.zeros(len(X), bool); on_sph[cKDTree(xs).query(X)[0] < 1e-9] = True
    ref = np.where(on_sph[B].all(1), 1, 2)
    if OPEN_X is not None: ref[(X[B, 0] > OPEN_X - 1e-9).all(1)] = 3
    print("bord des tetras : %d triangles (sphere %d, couche/pyramides %d, sortie %d)" % (len(B), (ref == 1).sum(), (ref == 2).sum(), (ref == 3).sum()))
    used = np.unique(np.r_[Tt.ravel(), B.ravel()]); g = -np.ones(len(X), int); g[used] = np.arange(len(used))
    with open(sys.argv[3], 'w') as f:
        f.write("MeshVersionFormatted 2\nDimension 3\nVertices\n%d\n" % len(used)); np.savetxt(f, np.c_[X[used], np.zeros(len(used))], fmt="%.17g %.17g %.17g %d")
        f.write("Triangles\n%d\n" % len(B)); np.savetxt(f, np.c_[g[B] + 1, ref], fmt="%d")
        f.write("Tetrahedra\n%d\n" % len(Tt)); np.savetxt(f, np.c_[g[Tt] + 1, np.zeros(len(Tt))], fmt="%d"); f.write("End\n")

elif cmd == 'merge':
    d = np.load(sys.argv[2]); nv, n = int(d['nv']), int(d['n']); Xb = d['X']; Q, T3 = d['Q'], d['T3']
    pz = np.load(sys.argv[3]); XP, XT, XM = pz['XP'], pz['XT'], pz['XM']; star = d['star']
    t = open(sys.argv[4]).read().split()
    def sec(k, w):
        i = t.index(k); m = int(t[i + 1]); return np.array(t[i + 2:i + 2 + w * m], float).reshape(m, w)
    Vm = sec('Vertices', 4)[:, :3]; Tm = sec('Tetrahedra', 5)[:, :4].astype(int) - 1; Bm = sec('Triangles', 4).astype(int)
    # noeuds mmg -> noeuds du dessus de couche
    top = np.arange(n * nv, (n + 1) * nv); dd, j = cKDTree(Xb[top]).query(Vm); hit = dd < 1e-9
    print("noeuds mmg sur le dessus de couche : %d / %d (ecart max %.2e)" % (hit.sum(), nv, dd[hit].max()))
    if hit.sum() != nv: sys.exit("ECHEC : dessus de couche incomplet dans mmg")
    gm = np.where(hit, top[j], -1); new = np.flatnonzero(~hit); gm[new] = len(Xb) + np.arange(len(new))
    V = np.r_[Xb, Vm[new], XM]; Tt = gm[Tm]
    if len(XT):
        de, je = cKDTree(V).query(XT.reshape(-1, 3)); print("tetras des etoiles : %d, ecart max %.2e" % (len(XT), de.max()))
        if de.max() > 1e-9: sys.exit("ECHEC : sommet d etoile absent")
        Tt = np.r_[Tt, je.reshape(-1, 4)]
    dp, jp = cKDTree(V).query(XP.reshape(-1, 3)); P = jp.reshape(-1, 5)
    print("pyramides : %d, ecart des sommets max %.2e" % (len(P), dp.max() if len(dp) else 0))
    if len(dp) and dp.max() > 1e-9: sys.exit("ECHEC : sommet de pyramide absent")
    vol = np.einsum('ij,ij->i', np.cross(V[Tt[:, 1]] - V[Tt[:, 0]], V[Tt[:, 2]] - V[Tt[:, 0]]), V[Tt[:, 3]] - V[Tt[:, 0]])
    neg = vol < 0; Tt[neg] = Tt[neg][:, [0, 2, 1, 3]]; print("tetras : %d (reorientes %d, |volume| min %.3g)" % (len(Tt), neg.sum(), np.abs(vol).min()))
    L = np.arange(n)[:, None, None] * nv
    H = np.c_[Q[None] + L, Q[None] + L + nv]; keep = np.ones(H.shape[:2], bool); keep[-1, star] = False; H = H[keep]
    print("hexas de derniere couche remplaces par des etoiles : %d" % star.sum())
    W = np.c_[T3[None] + L, T3[None] + L + nv].reshape(-1, 6)
    sph = gm[Bm[Bm[:, 3] == 1, :3] - 1]
    out_t = gm[Bm[Bm[:, 3] == 3, :3] - 1]; out_q = np.zeros((0, 4), int)
    if OPEN_X is not None:  # faces laterales de la couche sur le plan de sortie
        e = np.sort(np.r_[Q[:, [0, 1]], Q[:, [1, 2]], Q[:, [2, 3]], Q[:, [3, 0]], T3[:, [0, 1]], T3[:, [1, 2]], T3[:, [2, 0]]], 1); u, c = np.unique(e, axis=0, return_counts=True); Eb = u[c == 1]
        out_q = np.concatenate([np.c_[Eb[:, 0] + l * nv, Eb[:, 1] + l * nv, Eb[:, 1] + (l + 1) * nv, Eb[:, 0] + (l + 1) * nv] for l in range(n)])
        print("sortie : %d triangles (tetras), %d quads (couche) ; x des noeuds - OPEN_X max %.2e" % (len(out_t), len(out_q), np.abs(V[np.r_[out_t.ravel(), out_q.ravel()], 0] - OPEN_X).max()))
    # conformite : chaque face interieure 2 fois, bord = paroi + sphere
    tri = [Tt[:, [1, 2, 3]], Tt[:, [0, 3, 2]], Tt[:, [0, 1, 3]], Tt[:, [0, 2, 1]], W[:, [0, 1, 2]], W[:, [3, 4, 5]]]
    qua = [W[:, [0, 1, 4, 3]], W[:, [1, 2, 5, 4]], W[:, [2, 0, 3, 5]]] + [H[:, c] for c in ([0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7])]
    if len(P): tri += [P[:, [0, 1, 4]], P[:, [1, 2, 4]], P[:, [2, 3, 4]], P[:, [3, 0, 4]]]; qua += [P[:, :4]]
    ok = True
    for nm, Fs, bnd in (("triangles", tri, np.r_[T3, sph, out_t]), ("quads", qua, np.r_[Q, out_q])):
        s = np.sort(np.concatenate(Fs), 1); u, c = np.unique(s, axis=0, return_counts=True)
        b = u[c == 1]; sb = np.unique(np.sort(bnd, 1), axis=0)
        print("faces %s : %d, >2 fois : %d, bord %d (attendu %d)" % (nm, len(u), (c > 2).sum(), len(b), len(sb)))
        if (c > 2).any() or len(b) != len(sb) or not (b == sb).all(): ok = False
    if not ok: sys.exit("ECHEC : maillage non conforme")
    if OPEN_X is None:
        wmsh2(sys.argv[5], V, [(2, sph, 1), (3, Q, 2), (2, T3, 2), (5, H, 3), (6, W, 3), (7, P, 3), (4, Tt, 3)],
              [(2, 1, 'side_surf'), (2, 2, 'wall_surf'), (3, 3, 'fluid')])
    else:
        wmsh2(sys.argv[5], V, [(2, sph, 1), (3, Q, 2), (2, T3, 2), (2, out_t, 3), (3, out_q, 3), (5, H, 4), (6, W, 4), (7, P, 4), (4, Tt, 4)],
              [(2, 1, 'side_surf'), (2, 2, 'wall_surf'), (2, 3, 'outflow_surf'), (3, 4, 'fluid')])
    print("noeuds %d : hexas %d, prismes %d, pyramides %d, tetras %d = %d mailles ; paroi %d quads + %d triangles, sphere %d"
          % (len(V), len(H), len(W), len(P), len(Tt), len(H) + len(W) + len(P) + len(Tt), len(Q), len(T3), len(sph)))
