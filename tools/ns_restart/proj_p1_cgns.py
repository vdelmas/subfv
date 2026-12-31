# usage : pvbatch proj_p1.py <src_dir> <tgt_dir> <out_dir> <Tw> <xmin xmax ymax zmin zmax (boite du corps)>
# projection P1 : valeurs de maille source -> noeuds (paroi : u=0, T=Tw), interpolation lineaire dans la maille source
# (source decoupee en tetraedres : poids barycentriques >= 0) au point cible decale de c_s - c_t (c_t : point de paroi cible le plus proche,
# c_s : point de paroi source le plus proche de c_t), qui corrige l ecart des deux facettisations ; restart par rang (format proj.py)
import sys, glob, os, time, numpy as np
import vtkmodules.all as vtk
from vtkmodules.util.numpy_support import vtk_to_numpy as v2n, numpy_to_vtk as n2v

src_dir, tgt_dir, out_dir, Tw = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
box = [float(v) for v in sys.argv[5:10]]
os.makedirs(out_dir, exist_ok=True); t0 = time.time()
def log(*a): print('[%6.0fs]' % (time.time() - t0), *a, flush=True)

def files(d): return sorted(glob.glob(d + '/*_output_-1.vtu'), key=lambda s: int(os.path.basename(s).split('_')[0]))
def read(d):
    ap = vtk.vtkAppendFilter(); ap.MergePointsOn(); parts = []
    for fn in files(d):
        r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update(); g = r.GetOutput()
        parts.append((int(os.path.basename(fn).split('_')[0]), v2n(g.GetCellData().GetArray('Centroid')).copy()))
        ap.AddInputData(g)
    ap.Update(); return ap.GetOutput(), parts

def inbox(P): return (P[:, 0] > box[0]) & (P[:, 0] < box[1]) & (np.abs(P[:, 1]) < box[2]) & (P[:, 2] > box[3]) & (P[:, 2] < box[4])
def wall(g):  # surface du corps ; polygones decoupes en triangles autour du centre de la face (sous-faces du code : paroi vue par le solveur)
    sf = vtk.vtkDataSetSurfaceFilter(); sf.SetInputData(g); sf.PassThroughPointIdsOn(); sf.Update(); s = sf.GetOutput()
    P = v2n(s.GetPoints().GetData()); off = v2n(s.GetPolys().GetOffsetsArray()); con = v2n(s.GetPolys().GetConnectivityArray())
    oid = v2n(s.GetPointData().GetArray('vtkOriginalPointIds'))
    tri, extra, ids = [], [], []; npt = len(P)
    for k in np.unique(np.diff(off)):
        st = off[:-1][np.diff(off) == k]; F = con[st[:, None] + np.arange(k)]; keep = inbox(P[F].mean(1)); F = F[keep]
        if not len(F): continue
        ids.append(F.ravel())
        if k == 3: tri.append(F); continue
        m = np.arange(npt, npt + len(F)); npt += len(F); extra.append(P[F].mean(1))
        for a in range(k): tri.append(np.column_stack([F[:, a], F[:, (a + 1) % k], m]))
    Pa = np.vstack([P] + extra); T3 = np.vstack(tri)
    pts = vtk.vtkPoints(); pts.SetData(n2v(np.ascontiguousarray(Pa), deep=1)); ca = vtk.vtkCellArray(); ca.SetData(3, n2v(np.ascontiguousarray(T3.ravel()).astype(np.int64), deep=1))
    w = vtk.vtkPolyData(); w.SetPoints(pts); w.SetPolys(ca)
    cl = vtk.vtkCleanPolyData(); cl.SetInputData(w); cl.PointMergingOff(); cl.Update()
    return cl.GetOutput(), np.unique(oid[np.concatenate(ids)]), len(T3)

def closest(surf, X):  # point le plus proche de la surface (localisateur de mailles, requete exacte par point) et distance
    loc = vtk.vtkStaticCellLocator(); loc.SetDataSet(surf); loc.BuildLocator()
    C = np.empty_like(X); D = np.empty(len(X)); I = np.empty(len(X), np.int64); cp = [0.0, 0.0, 0.0]; cid = vtk.reference(0); sid_ = vtk.reference(0); d2 = vtk.reference(0.0)
    for k in range(len(X)):
        loc.FindClosestPoint(X[k], cp, cid, sid_, d2); C[k] = cp; D[k] = d2.get(); I[k] = cid.get()
    return C, np.sqrt(D), I

S, sparts = read(src_dir); log('source : %d mailles, %d noeuds' % (S.GetNumberOfCells(), S.GetNumberOfPoints()))
cd = S.GetCellData(); rho = v2n(cd.GetArray('Density')); p = v2n(cd.GetArray('Pressure')); T = v2n(cd.GetArray('Temperature'))
e = v2n(cd.GetArray('Internal_energy')); Rg = p / (rho * T); g1 = p / (rho * e)
log('R = p/(rho T) : med %.6g, ecart relatif max %.2e ; gamma-1 = p/(rho e) : med %.6g, ecart relatif max %.2e'
    % (np.median(Rg), np.abs(Rg / np.median(Rg) - 1).max(), np.median(g1), np.abs(g1 / np.median(g1) - 1).max()))
Rg, g1 = np.median(Rg), np.median(g1)
c2p = vtk.vtkCellDataToPointData(); c2p.SetInputData(S); c2p.ProcessAllArraysOff()
for a in ('Pressure', 'Temperature', 'Velocity'): c2p.AddCellDataArray(a)
c2p.Update(); G = c2p.GetOutput()
sw, sid, nsf = wall(S); log('paroi source : %d triangles, %d noeuds' % (nsf, len(sid)))
v2n(G.GetPointData().GetArray('Temperature'))[sid] = Tw; v2n(G.GetPointData().GetArray('Velocity'))[sid] = 0.0
# geometrie source = maillage cgns (mailles standard : decoupage en tetraedres conforme, contrairement aux polyedres des sorties) ; valeurs nodales reportees par coordonnees
rc = vtk.vtkCGNSReader(); rc.SetFileName(os.environ['SRCMESH']); rc.UpdateInformation(); rc.EnableAllBases(); rc.Update(); ap = vtk.vtkAppendFilter(); itr = rc.GetOutput().NewIterator(); itr.InitTraversal()
while not itr.IsDoneWithTraversal(): ap.AddInputData(itr.GetCurrentDataObject()); itr.GoToNextItem()
ap.Update(); g0 = ap.GetOutput(); ty = v2n(g0.GetCellTypesArray()); keep = np.flatnonzero(np.isin(ty, (10, 12, 13, 14)))
if len(keep) < len(ty):
    il = vtk.vtkIdList(); il.SetNumberOfIds(len(keep))
    for k, i in enumerate(keep): il.SetId(k, int(i))
    ex = vtk.vtkExtractCells(); ex.SetInputData(g0); ex.SetCellList(il); ex.Update(); g0 = ex.GetOutput()
log('maillage source cgns : %d mailles 3D (types %s), %d noeuds' % (g0.GetNumberOfCells(), dict(zip(*np.unique(ty[keep], return_counts=True))), g0.GetNumberOfPoints()))
Xg = v2n(G.GetPoints().GetData()); Y = v2n(g0.GetPoints().GetData()); og_ = np.lexsort(Xg.T[::-1]); oy = np.lexsort(Y.T[::-1])  # appariement exact des coordonnees (17 chiffres)
idx = np.empty(len(Y), np.int64); idx[oy] = og_; dd = np.linalg.norm(Xg[idx] - Y, axis=1)
log('report des valeurs nodales : %d / %d noeuds identiques, ecart max %.3g, noeuds de paroi %d' % ((dd == 0).sum(), len(Y), dd.max(), np.isin(idx, sid).sum()))
if len(Xg) != len(Y) or dd.max() > 1e-12: sys.exit('noeuds cgns et sorties differents : arret')
for nm_ in ('Pressure', 'Temperature', 'Velocity'):
    arr = n2v(np.ascontiguousarray(v2n(G.GetPointData().GetArray(nm_))[idx]), deep=1); arr.SetName(nm_); g0.GetPointData().AddArray(arr)
tt = vtk.vtkDataSetTriangleFilter(); tt.SetInputData(g0); tt.Update(); G = tt.GetOutput(); log('source en tetraedres : %d' % G.GetNumberOfCells())
# paroi source = frontiere des tetraedres (diagonales des quads gauchis, ~0,1 mm de l eventail) : c_s y place le point a sa vraie hauteur
sf = vtk.vtkDataSetSurfaceFilter(); sf.SetInputData(G); sf.Update(); s0 = sf.GetOutput(); P0 = v2n(s0.GetPoints().GetData())
F0 = v2n(s0.GetPolys().GetConnectivityArray()).reshape(-1, 3); F0 = F0[inbox(P0[F0].mean(1))]
ca = vtk.vtkCellArray(); ca.SetData(3, n2v(np.ascontiguousarray(F0.ravel()).astype(np.int64), deep=1)); sw = vtk.vtkPolyData(); sw.SetPoints(s0.GetPoints()); sw.SetPolys(ca)
log('paroi source = frontiere des tetraedres : %d triangles (eventail : %d)' % (len(F0), nsf))

cache = out_dir + '/cible_cache_fan'
if os.path.exists(cache + '.npz'):  # centres et paroi de la cible deja extraits (lecture de la cible : 15 min)
    z = np.load(cache + '.npz'); X = z['X']; tparts = [(int(r), X[a:b]) for r, a, b in z['parts']]
    rd = vtk.vtkXMLPolyDataReader(); rd.SetFileName(cache + '.vtp'); rd.Update(); tw = rd.GetOutput(); ntf = tw.GetNumberOfCells()
else:
    Tg, tparts = read(tgt_dir); tw, tid, ntf = wall(Tg); X = np.vstack([c for _, c in tparts]); del Tg
    off = np.cumsum([0] + [len(c) for _, c in tparts]); np.savez(cache + '.npz', X=X, parts=np.array([(r, off[k], off[k + 1]) for k, (r, _) in enumerate(tparts)]))
    wr = vtk.vtkXMLPolyDataWriter(); wr.SetFileName(cache + '.vtp'); wr.SetInputData(tw); wr.Write()
log('cible : %d mailles, paroi %d triangles' % (len(X), ntf))
nm = vtk.vtkPolyDataNormals(); nm.SetInputData(sw); nm.SplittingOff(); nm.ConsistencyOn(); nm.AutoOrientNormalsOn(); nm.ComputeCellNormalsOn(); nm.Update()
sw = nm.GetOutput(); Ns = v2n(sw.GetCellData().GetNormals()); Cw = v2n(sw.GetPoints().GetData()); Tri = v2n(sw.GetPolys().GetConnectivityArray()).reshape(-1, 3)
og = (Ns * (Cw[Tri].mean(1) - Cw.mean(0))).sum(1); log('normales de la paroi source vers l exterieur du corps : %.1f %%' % (100 * (og > 0).mean()))
ct, dt, _ = closest(tw, X); cs, _, ics = closest(sw, ct); sh = np.linalg.norm(cs - ct, axis=1); Xs = X + (cs - ct)
log('distance paroi cible : min %.3g ; ecart des facettisations |c_s - c_t| : med %.3g, q99 %.3g, max %.3g' % (dt.min(), np.median(sh), np.quantile(sh, .99), sh.max()))
pd = vtk.vtkPolyData(); pts = vtk.vtkPoints(); pts.SetData(n2v(Xs, deep=1)); pd.SetPoints(pts)
loc0 = vtk.vtkStaticCellLocator(); loc0.SetDataSet(G); loc0.BuildLocator(); st0 = vtk.vtkCellLocatorStrategy(); st0.SetCellLocator(loc0); log('localisateur construit')
ok = np.zeros(len(Xs), bool); P = np.zeros(len(Xs)); TT = np.zeros(len(Xs)); U = np.zeros((len(Xs), 3)); CH = 1000000
for a in range(0, len(Xs), CH):  # sonde par paquets, avancement trace
    pdk = vtk.vtkPolyData(); pk = vtk.vtkPoints(); pk.SetData(n2v(np.ascontiguousarray(Xs[a:a + CH]), deep=1)); pdk.SetPoints(pk)
    pr = vtk.vtkProbeFilter(); pr.SetInputData(pdk); pr.SetSourceData(G); pr.SetFindCellStrategy(st0); pr.Update(); o = pr.GetOutput().GetPointData()
    ok[a:a + CH] = v2n(o.GetArray('vtkValidPointMask')).astype(bool); P[a:a + CH] = v2n(o.GetArray('Pressure')); TT[a:a + CH] = v2n(o.GetArray('Temperature')); U[a:a + CH] = v2n(o.GetArray('Velocity'))
    log('  sonde %d/%d, hors source %d, x %.2f..%.2f' % (min(a + CH, len(Xs)), len(Xs), (~ok[a:a + CH]).sum(), Xs[a:a + CH, 0].min(), Xs[a:a + CH, 0].max()))
nb = (~ok).sum(); log('points hors source : %d ; replaces le long de la normale de la facette source la plus proche' % nb)
if nb:
    w2 = np.flatnonzero(~ok); X2 = cs[w2] + dt[w2, None] * Ns[ics[w2]]; Xs[w2] = X2
    pd2 = vtk.vtkPolyData(); p2 = vtk.vtkPoints(); p2.SetData(n2v(np.ascontiguousarray(X2), deep=1)); pd2.SetPoints(p2)
    pr2 = vtk.vtkProbeFilter(); pr2.SetInputData(pd2); pr2.SetSourceData(G); pr2.SetCellLocatorPrototype(vtk.vtkStaticCellLocator()); pr2.Update()
    o2 = pr2.GetOutput().GetPointData(); ok2 = v2n(o2.GetArray('vtkValidPointMask')).astype(bool)
    P[w2[ok2]] = v2n(o2.GetArray('Pressure'))[ok2]; TT[w2[ok2]] = v2n(o2.GetArray('Temperature'))[ok2]; U[w2[ok2]] = v2n(o2.GetArray('Velocity'))[ok2]
    ok[w2[ok2]] = True; nb = (~ok).sum(); log('  apres replacement : %d points hors source' % nb)
if nb:  # repli : point le plus proche de la maille la plus proche, interpole avec les poids de cette maille
    loc = vtk.vtkStaticCellLocator(); loc.SetDataSet(G); loc.BuildLocator(); gp = G.GetPointData()
    Pg, Tgp, Ug = v2n(gp.GetArray('Pressure')), v2n(gp.GetArray('Temperature')), v2n(gp.GetArray('Velocity'))
    cp = [0.0, 0.0, 0.0]; cid = vtk.reference(0); sid_ = vtk.reference(0); d2 = vtk.reference(0.0); dd = np.zeros(nb)
    pc = [0.0, 0.0, 0.0]; w = [0.0] * 8; cl = [0.0, 0.0, 0.0]; sub = vtk.reference(0); dd2 = vtk.reference(0.0)
    for k, i in enumerate(np.flatnonzero(~ok)):
        loc.FindClosestPoint(Xs[i], cp, cid, sid_, d2); dd[k] = d2.get() ** 0.5
        c = G.GetCell(cid.get()); c.EvaluatePosition(cp, cl, sub, pc, dd2, w)
        ids = [c.GetPointId(m) for m in range(c.GetNumberOfPoints())]; ww = np.clip(np.array(w[:len(ids)]), 0, None); ww /= ww.sum()
        P[i], TT[i], U[i] = ww @ Pg[ids], ww @ Tgp[ids], ww @ Ug[ids]
    b = X[~ok]; log('  repli maille la plus proche : distance med %.3g, q99 %.3g, max %.3g ; x %.3f..%.3f ; d paroi med %.3g'
        % (np.median(dd), np.quantile(dd, .99), dd.max(), b[:, 0].min(), b[:, 0].max(), np.median(dt[~ok])))
bad = ~(np.isfinite(P) & np.isfinite(TT) & (P > 0) & (TT > 0))
if bad.any():
    b = X[bad]; log('NON ADMISSIBLE : %d points ; x %.3f..%.3f ; d cible %.3g..%.3g ; decalage max %.3g ; P min %.3g T min %.3g ; dans la source %d'
        % (bad.sum(), b[:, 0].min(), b[:, 0].max(), dt[bad].min(), dt[bad].max(), sh[bad].max(), np.nanmin(P[bad]), np.nanmin(TT[bad]), ok[bad].sum()))
    raise RuntimeError('etat projete non admissible')
R = P / (Rg * TT); M = R[:, None] * U; E = P / (g1 * R) + 0.5 * (U * U).sum(1)  # energie MASSIQUE : convention des sorties et du restart (sol(5)/sol(1))

# controle : gradient (T - Tw)/d des mailles de paroi, cible vs source
sc = v2n(S.GetCellData().GetArray('Centroid')); _, dss, _ = closest(sw, sc)
m1 = dss < 1.2e-5; Gs = (T[m1] - Tw) / dss[m1]; ps = vtk.vtkPoints(); ps.SetData(n2v(np.ascontiguousarray(sc[m1]), deep=1)); pd1 = vtk.vtkPolyData(); pd1.SetPoints(ps)
pl = vtk.vtkStaticPointLocator(); pl.SetDataSet(pd1); pl.BuildLocator()
m2 = dt < 1.2e-6; Gt = (TT[m2] - Tw) / dt[m2]; j2 = np.array([pl.FindClosestPoint(x) for x in X[m2]]); rr = Gt / Gs[j2]; x2 = X[m2, 0]; rp = ~ok[m2]
for lab, lo, hi in (('x<0.5', -1, .5), ('0.5<x<3.8', .5, 3.8), ('x>=3.8', 3.8, 9)):
    m = (x2 >= lo) & (x2 < hi) & ~rp
    if not m.any(): continue
    log('%-10s gradient (T-Tw)/d, cible / source la plus proche (hors repli, %d mailles) : q05 %.2f q25 %.2f med %.2f q75 %.2f q95 %.2f ; repli %d'
        % ((lab, m.sum()) + tuple(np.quantile(rr[m], [.05, .25, .5, .75, .95])) + (((x2 >= lo) & (x2 < hi) & rp).sum(),)))
m1c = dt < 2e-6
for lab, lo, hi in (('x<0.5', -1, .5), ('0.5<x<3.8', .5, 3.8), ('x>=3.8', 3.8, 9)):
    m = m1c & (X[:, 0] >= lo) & (X[:, 0] < hi); dT = TT[m] - Tw
    if not m.any(): continue
    log('%-10s mailles a d<2e-6 : %d ; T-Tw : med %.3g q99 %.3g max %.3g ; > 100 K : %d' % (lab, m.sum(), np.median(dT), np.quantile(dT, .99), dT.max(), (dT > 100).sum()))
H1 = " <DataArray type='Float64' Name='%s' format='ascii' NumberOfComponents='%d'>\n"
k = 0
for rk, c in tparts:
    sl = slice(k, k + len(c)); k += len(c)
    with open('%s/%d_proj_wobl.vtu' % (out_dir, rk), 'w') as f:
        f.write(H1 % ('Density', 1)); np.savetxt(f, R[sl], fmt='%.17g'); f.write(' </DataArray>\n')
        f.write(H1 % ('Momentum', 3)); np.savetxt(f, M[sl], fmt='%.17g'); f.write(' </DataArray>\n')
        f.write(H1 % ('Energy', 1)); np.savetxt(f, E[sl], fmt='%.17g'); f.write(' </DataArray>\n')
np.save(out_dir + '/diag.npy', np.column_stack([X, dt, sh, ok, R, P, TT]))
log('fini : %d fichiers' % len(tparts))
