#!/usr/bin/env python3
"""Domaine double ellipsoide : demi-sphere (x <= X_OUT) moins le corps, sortie = plan du culot.
Peau quad (h_arete + g*d pres des aretes vives paroi/paroi, courbure, h_loin), sphere a h_sph, couronne de sortie h_loin + 0.15*d.
Ecrit <out>_quad.msh (quads paroi) et <out>.msh (tout triangles, une surface discrete par groupe) : side_surf=1, wall_surf=2, outflow_surf=3.
Usage : venv/bin/python domain_skin.py body.brep R h_arete g h_loin n_courbure h_sph out"""
import sys, math, numpy as np, gmsh
fb, R, he, g, hf, nc, hs, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7]), sys.argv[8]
X_OUT, ANG = 0.0571, 15.0
import os; ALGO_W = int(os.environ.get("ALGO_W", "6"))  # algorithme 2D des faces ellipsoidales
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", int(os.environ.get("GT", "0"))); gmsh.option.setNumber("General.NumThreads", int(os.environ.get("NT", "4")))
body = gmsh.model.occ.importShapes(fb); bv = [e for e in body if e[0] == 3]
sph = gmsh.model.occ.addSphere(X_OUT, 0, 0, R); box = gmsh.model.occ.addBox(X_OUT, -2*R, -2*R, 4*R, 4*R, 4*R)
hemi, _ = gmsh.model.occ.cut([(3, sph)], [(3, box)])
dom, _ = gmsh.model.occ.cut(hemi, bv); gmsh.model.occ.synchronize()
W, O, S = [], [], []
for d, t in gmsh.model.getEntities(2):
    b = gmsh.model.getBoundingBox(2, t)
    if b[0] > X_OUT - 1e-6: O.append(t)
    elif max(abs(v) for v in b) > 0.9*R: S.append(t)
    else: W.append(t)
print("faces : paroi %d, sphere %s, sortie %s" % (len(W), S, O))
sharp = []
for c in [t for d, t in gmsh.model.getEntities(1)]:
    up, _ = gmsh.model.getAdjacencies(1, c)
    if len(up) != 2 or not all(s in W for s in up): continue
    lo, hi = gmsh.model.getParametrizationBounds(1, c); amax = 0
    for t in np.linspace(lo[0], hi[0], 7)[1:-1]:
        x = gmsh.model.getValue(1, c, [t]); ns = []
        for s in up:
            _, uv = gmsh.model.getClosestPoint(2, s, x); n = np.array(gmsh.model.getNormal(s, uv)); ns.append(n/np.linalg.norm(n))
        amax = max(amax, math.degrees(math.acos(min(1, abs(ns[0] @ ns[1])))))
    if amax > ANG: sharp.append(c)
base = [t for d, t in gmsh.model.getBoundary([(2, s) for s in O], oriented=False) if abs(gmsh.model.getBoundingBox(1, t)[4]) < 0.5*R]
print("aretes vives paroi/paroi : %d ; contour du culot : %d courbes" % (len(sharp), len(base)))
f = gmsh.model.mesh.field
f.add("Distance", 1); f.setNumbers(1, "CurvesList", sharp); f.setNumber(1, "Sampling", 400)
f.add("Threshold", 2); f.setNumber(2, "InField", 1); f.setNumber(2, "SizeMin", he); f.setNumber(2, "SizeMax", hs)
f.setNumber(2, "DistMin", 0); f.setNumber(2, "DistMax", (hs - he)/g)
f.add("Distance", 3); f.setNumbers(3, "CurvesList", base); f.setNumber(3, "Sampling", 400)
f.add("MathEval", 4); f.setString(4, "F", "%g + 0.15*F3" % hf)
f.add("Restrict", 5); f.setNumber(5, "InField", 4); f.setNumbers(5, "SurfacesList", O + S); f.setNumbers(5, "CurvesList", base)
WC = sorted({t for d, t in gmsh.model.getBoundary([(2, s) for s in W], combined=False, oriented=False)})
f.add("MathEval", 7); f.setString(7, "F", "%g" % hf)
f.add("Restrict", 6); f.setNumber(6, "InField", 7); f.setNumbers(6, "SurfacesList", W); f.setNumbers(6, "CurvesList", WC)
JT = [float(v) for v in os.environ["JT"].split(":")] if "JT" in os.environ else None  # h0:raison canopee:h_max:t jonction:raison fuselage
JL = [c for c in sharp if gmsh.model.getBoundingBox(1, c)[0] < 0.05] if JT else []  # jonction (x<0) + aretes arriere (0<x<0,057), pas le culot
fl99 = [2, 5, 6]
if JT:
    h0j, rc, hmx, tj, rf = JT
    f.setNumbers(1, "CurvesList", [c for c in sharp if c not in JL])
    f.add("Distance", 20); f.setNumbers(20, "CurvesList", JL); f.setNumber(20, "Sampling", 400)
    f.add("Threshold", 21); f.setNumber(21, "InField", 20); f.setNumber(21, "SizeMin", tj); f.setNumber(21, "SizeMax", hs)
    f.setNumber(21, "DistMin", 0); f.setNumber(21, "DistMax", (hs - tj)/g); fl99.append(21)
f.add("Min", 99); f.setNumbers(99, "FieldsList", fl99); f.setAsBackgroundMesh(99)
for k, v in (("Mesh.MeshSizeFromPoints", 0), ("Mesh.MeshSizeExtendFromBoundary", 0), ("Mesh.MeshSizeFromCurvature", nc),
             ("Mesh.MeshSizeMax", hs), ("Mesh.MeshSizeMin", he), ("Mesh.Algorithm", 6)):
    gmsh.option.setNumber(k, v)
# paroi : quads (Frontal-Delaunay for Quads sur les ellipsoides, Frontal-Delaunay + recombinaison sur l arriere-corps)
for s in W:
    b = gmsh.model.getBoundingBox(2, s)
    gmsh.model.mesh.setAlgorithm(2, s, ALGO_W if b[0] < -1e-6 else 6); gmsh.model.mesh.setRecombine(2, s)
gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 1)
def ends(c):
    return [abs(t) for _, t in gmsh.model.getBoundary([(1, c)], oriented=False)]
def clen(c):
    return gmsh.model.occ.getMass(1, c)
if JT:
    can, fus = [], []
    for c in JL:
        up = list(gmsh.model.getAdjacencies(1, c)[0]); up.sort(key=lambda s_: -gmsh.model.getBoundingBox(2, s_)[5])
        can.append(up[0]); fus.append(up[1])
    can, fus = sorted(set(can)), sorted(set(fus))
    print("jonction+arriere %s ; canopee %s ; fuselage %s" % (JL, can, fus))
    lat, side = {}, {}
    for s_ in can:
        bc = [abs(t) for _, t in gmsh.model.getBoundary([(2, s_)], oriented=False)]
        c0 = [c for c in bc if c in JL]; assert len(c0) == 1 and len(bc) == 4, (s_, bc); c0 = c0[0]
        c2 = [c for c in bc if c != c0 and not set(ends(c)) & set(ends(c0))]; assert len(c2) == 1; c2 = c2[0]
        n0 = int(round(clen(c0)/tj)) + 1; side[c0] = n0; side[c2] = n0
        for c in bc:
            if c not in (c0, c2): lat[c] = (set(ends(c)) & set(ends(c0))).pop()  # extremite cote jonction
    # distribution laterale commune : etagement h0, raison rc jusqu a hmx, puis pas constant (meme nombre de noeuds partout)
    Lmax = max(clen(c) for c in lat); gs = [0.0]; sp = h0j
    while sp < hmx and gs[-1] + sp < 0.5*Lmax: gs.append(gs[-1] + sp); sp *= rc
    ng = len(gs) - 1; nu = int(math.ceil((Lmax - gs[-1])/hmx)); M = ng + nu + 1
    print("canopee : %d noeuds le long de la jonction (pas %.2e) ; lateraux %d noeuds (%d etages de %.1e a %.2e, puis %d pas <= %.1e)" % (max(side.values()), tj, M, ng, h0j, gs[-1]-gs[-2], nu, hmx))
    for c, n in side.items(): gmsh.model.mesh.setTransfiniteCurve(c, n)
    opp = [c for c in side if c not in JL]  # cotes opposes a la jonction : la face voisine prend leur pas
    for i_, c in enumerate(opp):
        k_ = 30 + 2*i_; hc = clen(c)/(side[c] - 1)
        f.add("Distance", k_); f.setNumbers(k_, "CurvesList", [c]); f.setNumber(k_, "Sampling", 400)
        f.add("Threshold", k_ + 1); f.setNumber(k_ + 1, "InField", k_); f.setNumber(k_ + 1, "SizeMin", hc); f.setNumber(k_ + 1, "SizeMax", hs)
        f.setNumber(k_ + 1, "DistMin", 0); f.setNumber(k_ + 1, "DistMax", (hs - hc)/g); fl99.append(k_ + 1)
    f.setNumbers(99, "FieldsList", fl99)
    for c in lat: gmsh.model.mesh.setTransfiniteCurve(c, M)
    for s_ in can: gmsh.model.mesh.setTransfiniteSurface(s_); gmsh.model.mesh.setRecombine(2, s_)
    gmsh.model.mesh.generate(1)
    for c, pj in lat.items():
        L = clen(c); off = np.r_[gs, gs[-1] + (L - gs[-1])*np.arange(1, nu + 1)/nu]
        lo, hi = gmsh.model.getParametrizationBounds(1, c); tt = np.linspace(lo[0], hi[0], 20001)
        P = np.array(gmsh.model.getValue(1, c, tt)).reshape(-1, 3); sa = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
        xj = np.array(gmsh.model.getValue(0, pj, [])); off = off*sa[-1]/L
        if np.linalg.norm(P[0] - xj) > np.linalg.norm(P[-1] - xj): off = sa[-1] - off[::-1]  # abscisse depuis l extremite jonction
        tg, _, pr = gmsh.model.mesh.getNodes(1, c, includeBoundary=False); o = np.argsort(pr); tg = tg[o]
        assert len(tg) == M - 2, (c, len(tg), M)
        tq = np.interp(off[1:-1], sa, tt)
        for k_, tq_ in zip(tg, tq): gmsh.model.mesh.setNode(int(k_), gmsh.model.getValue(1, c, [tq_]), [tq_])
gmsh.model.mesh.generate(2)
if JT:
    # fuselage : 1re rangee le long de JL decoupee en n tranches depuis h0j (raison ajustee par arete)
    ntag, nx, _ = gmsh.model.mesh.getNodes(); nx = nx.reshape(-1, 3); ntag = ntag.astype(int); XP = dict(zip(ntag.tolist(), nx))
    Jn = set()
    for c in JL: Jn |= set(gmsh.model.mesh.getNodes(1, c, includeBoundary=True)[0].astype(int).tolist())
    oncurve = {}
    for _, c in gmsh.model.getEntities(1):
        for t_ in gmsh.model.mesh.getNodes(1, c, includeBoundary=True)[0].astype(int): oncurve.setdefault(int(t_), set()).add(c)
    EL = {}
    for s_ in fus + O:
        ty, tg, en = gmsh.model.mesh.getElements(2, s_)
        EL[s_] = [list(e) for t_, e_ in zip(ty, en) for e in e_.astype(int).reshape(-1, 3 if t_ == 2 else 4)]
    latE = {}  # (noeud J, autre) -> face
    for s_ in fus:
        for q in EL[s_]:
            if len(q) != 4: continue
            for a_ in range(4):
                if q[a_] in Jn and q[(a_+1) % 4] in Jn:
                    latE[(q[(a_+1) % 4], q[(a_+2) % 4])] = s_; latE[(q[a_], q[(a_+3) % 4])] = s_
    W_ = np.array([np.linalg.norm(XP[b_] - XP[a_]) for a_, b_ in latE]); wm = np.median(W_)
    nl = int(math.ceil(math.log(1 + wm*(rf - 1)/h0j)/math.log(rf)))
    def ratio(w):
        lo_, hi_ = 1.0 + 1e-9, 3.0
        for _ in range(100):
            m_ = 0.5*(lo_ + hi_)
            if h0j*(m_**nl - 1)/(m_ - 1) > w: hi_ = m_
            else: lo_ = m_
        return m_
    nxt = int(ntag.max()) + 1; SP = {}; RR = []; newn = {}
    for (a_, b_), s_ in latE.items():
        A_, B_ = XP[a_], XP[b_]; w = np.linalg.norm(B_ - A_); r_ = ratio(w); RR.append(r_)
        fr = h0j*(r_**np.arange(1, nl) - 1)/(r_ - 1)/w
        cc = (oncurve.get(a_, set()) & oncurve.get(b_, set()))
        lst = []
        for t_ in fr:
            x_ = A_ + t_*(B_ - A_)
            x_ = np.array(gmsh.model.getClosestPoint(1, min(cc), x_)[0]) if cc else np.array(gmsh.model.getClosestPoint(2, s_, x_)[0])
            newn.setdefault(s_, []).append((nxt, x_)); XP[nxt] = x_; lst.append(nxt); nxt += 1
        SP[(a_, b_)] = lst; SP[(b_, a_)] = lst[::-1]
    print("fuselage : %d aretes laterales, largeur med %.3e [%.2e-%.2e], %d tranches, raison %.3f-%.3f" % (len(latE), wm, W_.min(), W_.max(), nl, min(RR), max(RR)))
    cnt = {"rangee": 0, "eventail": 0, "tri": 0, "quad_1": 0}
    for s_, els in EL.items():
        new = []
        for e in els:
            k_ = len(e); sp_ = [a_ for a_ in range(k_) if (e[a_], e[(a_+1) % k_]) in SP]
            if not sp_: new.append(e); continue
            def chain(u, v): return [u] + SP[(u, v)] + [v]
            if k_ == 3 and len(sp_) == 1:
                a_ = sp_[0]; C = chain(e[a_], e[(a_+1) % 3]); z = e[(a_+2) % 3]
                new += [[C[i], C[i+1], z] for i in range(len(C) - 1)]; cnt["tri"] += 1
            elif k_ == 4 and len(sp_) == 2 and (sp_[1] - sp_[0]) % 4 == 2:
                a_ = (sp_[0] + 3) % 4 if e[sp_[0]] not in Jn else sp_[0]
                # aretes laterales : e[a+1]->e[a+2] et e[a]->e[a+3] (e[a], e[a+1] sur J)
                a_ = [x for x in range(4) if e[x] in Jn and e[(x+1) % 4] in Jn][0]
                Bc = chain(e[(a_+1) % 4], e[(a_+2) % 4]); Ac = chain(e[a_], e[(a_+3) % 4])
                new += [[Ac[i], Bc[i], Bc[i+1], Ac[i+1]] for i in range(len(Ac) - 1)]; cnt["rangee"] += 1
            elif k_ == 4 and len(sp_) == 2:
                v = [x for x in range(4) if e[x] in Jn][0]
                P_ = chain(e[v], e[(v+1) % 4]); Q_ = chain(e[v], e[(v+3) % 4]); x_ = e[(v+2) % 4]; n_ = len(P_) - 1
                new += [[P_[0], P_[1], Q_[1]]] + [[P_[i], P_[i+1], Q_[i+1], Q_[i]] for i in range(1, n_ - 1)]
                new += [[P_[n_-1], P_[n_], x_, Q_[n_-1]], [Q_[n_-1], x_, Q_[n_]]]; cnt["eventail"] += 1
            elif k_ == 4 and len(sp_) == 1:
                a_ = sp_[0]; C = chain(e[a_], e[(a_+1) % 4]); w_, z = e[(a_+2) % 4], e[(a_+3) % 4]
                new += [[C[i], C[i+1], z] for i in range(len(C) - 1)] + [[C[-1], w_, z]]; cnt["quad_1"] += 1
            else:
                raise RuntimeError("element non traite face %d : %s, aretes coupees %s" % (s_, e, sp_))
        EL[s_] = new
    print("decoupage : %s" % cnt)
    for s_, nn in newn.items():
        gmsh.model.mesh.addNodes(2, s_, [t_ for t_, _ in nn], np.concatenate([x_ for _, x_ in nn]).tolist())
    et = max(int(max(t_.max() for t_ in gmsh.model.mesh.getElements()[1])), 0) + 1
    for s_, els in EL.items():
        gmsh.model.mesh.removeElements(2, s_)
        for k_, ty_ in ((3, 2), (4, 3)):
            E_ = [e for e in els if len(e) == k_]
            if E_: gmsh.model.mesh.addElementsByType(s_, ty_, list(range(et, et + len(E_))), np.array(E_).ravel().tolist()); et += len(E_)
for nm, L in (("side_surf", S), ("wall_surf", W), ("outflow_surf", O)):
    gmsh.model.addPhysicalGroup(2, L, {"side_surf": 1, "wall_surf": 2, "outflow_surf": 3}[nm], nm)
nq = nt = 0
for s in W:
    ty, tg, _ = gmsh.model.mesh.getElements(2, s)
    for t, e in zip(ty, tg): nq += len(e) if t == 3 else 0; nt += len(e) if t == 2 else 0
q = np.concatenate([gmsh.model.mesh.getElementQualities(np.concatenate(gmsh.model.mesh.getElements(2, s)[1]), "minSICN") for s in W])
print("paroi : quads %d, triangles %d ; SICN min %.3f, < 0.1 : %d, < 0.3 : %d" % (nq, nt, q.min(), (q < 0.1).sum(), (q < 0.3).sum()))
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2); gmsh.write(out + "_quad.msh"); gmsh.write(out + "_quad.vtk")
# version triangles (petite diagonale) pour les maillages Euler
tags, X, _ = gmsh.model.mesh.getNodes(); X = X.reshape(-1, 3); gi = {t: i for i, t in enumerate(tags)}
F = {}
for nm, r, L in (("side_surf", 1, S), ("wall_surf", 2, W), ("outflow_surf", 3, O)):
    T = []
    for s in L:
        ty, _, en = gmsh.model.mesh.getElements(2, s)
        for t, e in zip(ty, en):
            e = np.vectorize(gi.get)(e)
            if t == 2: T.append(e.reshape(-1, 3))
            if t == 3:
                qd = e.reshape(-1, 4); a = np.linalg.norm(X[qd[:, 0]]-X[qd[:, 2]], axis=1) <= np.linalg.norm(X[qd[:, 1]]-X[qd[:, 3]], axis=1)
                T += [np.where(a[:, None], qd[:, [0, 1, 2]], qd[:, [0, 1, 3]]), np.where(a[:, None], qd[:, [0, 2, 3]], qd[:, [1, 2, 3]])]
    F[r] = np.concatenate(T)
gmsh.finalize()
A = np.concatenate(list(F.values())); e = np.sort(np.r_[A[:, [0, 1]], A[:, [1, 2]], A[:, [2, 0]]], 1); _, c = np.unique(e, axis=0, return_counts=True)
print("surface fermee : aretes non partagees par 2 : %d ; triangles sphere %d, paroi %d, sortie %d" % ((c != 2).sum(), len(F[1]), len(F[2]), len(F[3])))
u = np.unique(A); m = -np.ones(len(X), int); m[u] = np.arange(len(u))
with open(out + ".msh", "w") as fo:
    fo.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n3\n2 1 "side_surf"\n2 2 "wall_surf"\n2 3 "outflow_surf"\n$EndPhysicalNames\n')
    fo.write("$Nodes\n%d\n" % len(u)); np.savetxt(fo, np.c_[np.arange(1, len(u)+1), X[u]], fmt="%d %.17g %.17g %.17g"); fo.write("$EndNodes\n")
    fo.write("$Elements\n%d\n" % len(A)); k = 0
    for r in (1, 2, 3):
        T = m[F[r]]; n = len(T); np.savetxt(fo, np.c_[np.arange(k+1, k+n+1), np.full(n, 2), np.full(n, 2), np.full(n, r), np.full(n, r), T+1], fmt="%d"); k += n
    fo.write("$EndElements\n")
