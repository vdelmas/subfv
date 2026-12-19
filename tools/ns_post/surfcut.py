# pvbatch surfcut.py <coeffs.pvtu> <ARD|PREX> <tag> <rhoinf> <vinf>
# cartes de surface Cp / q + coupes (ARD : y=0, abscisse s ; PREX : y=0 et y=0.3, abscisse x)
import sys, math
import numpy as np
from paraview.simple import *
from paraview import servermanager as sm
from vtk.util.numpy_support import vtk_to_numpy as v2n

f, kind, tag, rinf, vinf = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
qref = 0.5 * rinf * vinf**3
rd = XMLPartitionedUnstructuredGridReader(FileName=[f])
mb = MergeBlocks(Input=rd)
ch = Calculator(Input=mb, AttributeType='Cell Data', ResultArrayName='Ch', Function='q/%.12g' % qref)
ch.UpdatePipeline()
d = sm.Fetch(ch)
q = v2n(d.GetCellData().GetArray('q')); cp = v2n(d.GetCellData().GetArray('Cp'))
print('%s : %d faces de paroi ; q min/max %.4g / %.4g W/m2 ; q<0 : %d faces ; Cp max %.4f ; Ch max %.4g ; qref %.6g'
      % (tag, d.GetNumberOfCells(), q.min(), q.max(), (q < 0).sum(), cp.max(), q.max() / qref, qref), flush=True)

# ---- coupes
def cut(y0):
    sl = Slice(Input=ch); sl.SliceType = 'Plane'; sl.SliceType.Origin = [0, y0, 0]; sl.SliceType.Normal = [0, 1, 0]
    sl.Triangulatetheslice = 0
    m2 = MergeBlocks(Input=sl); m2.UpdatePipeline(); g = sm.Fetch(m2)
    P = v2n(g.GetPoints().GetData()); cd = g.GetCellData()
    Cp, Q, Ch = (v2n(cd.GetArray(n)) for n in ('Cp', 'q', 'Ch'))
    key = {}; pid = np.empty(len(P), int)
    for i, p in enumerate(np.round(P, 7)):
        pid[i] = key.setdefault(tuple(p), len(key))
    X = np.zeros((len(key), 3))
    X[pid] = P
    seg = []
    for c in range(g.GetNumberOfCells()):
        ids = g.GetCell(c).GetPointIds()
        if ids.GetNumberOfIds() == 2:
            seg.append((pid[ids.GetId(0)], pid[ids.GetId(1)], c))
    adj = {}
    for k, (u, v, c) in enumerate(seg):
        adj.setdefault(u, []).append(k); adj.setdefault(v, []).append(k)
    Delete(m2); Delete(sl)
    used = np.zeros(len(seg), bool); comps = []
    while not used.all():
        # depart : extremite libre si elle existe, sinon x min
        free = [u for u, l in adj.items() if len(l) == 1 and not all(used[l])]
        if free: start = free[0]
        else:
            cand = {u for k in np.where(~used)[0] for u in seg[k][:2]}
            start = min(cand, key=lambda u: X[u, 0])
        path = []; u = start
        while True:
            nxt = [k for k in adj[u] if not used[k]]
            if not nxt: break
            k = nxt[0]; used[k] = True; a_, b_, c = seg[k]
            v = b_ if a_ == u else a_; path.append((u, v, c)); u = v
        comps.append(path)
    return X, comps, Cp, Q, Ch

def body_ard(p):  # monde -> repere corps (nez en 0, axe +x, profil (x, z))
    t = math.radians(20.0)
    x1 = p[..., 0] * math.cos(t) - p[..., 2] * math.sin(t); z1 = p[..., 0] * math.sin(t) + p[..., 2] * math.cos(t)
    return -x1, z1

out = open('%s_cut.dat' % tag, 'w')
if kind == 'ARD':
    X, comps, Cp, Q, Ch = cut(0.0)
    path = max(comps, key=len)
    print('ARD coupe y=0 : %d composantes, %d segments dans la principale' % (len(comps), len(path)))
    xb, zb = body_ard(X)
    L = np.array([np.linalg.norm(X[v] - X[u]) for u, v, c in path]); cum = np.cumsum(L) - 0.5 * L
    # origine = segment le plus proche du nez (x_corps min)
    mid = np.array([(X[u] + X[v]) / 2 for u, v, c in path]); mxb, mzb = body_ard(mid)
    i0 = np.argmin(np.where(np.abs(mzb) < 0.2, mxb, 1e9))
    s = cum - cum[i0]; Ltot = L.sum()
    s = np.where(s > Ltot / 2, s - Ltot, np.where(s < -Ltot / 2, s + Ltot, s))
    j = np.argmin(np.abs(s - 0.5)); sg = 1.0 if mzb[j] > 0 else -1.0   # s > 0 cote z_corps > 0 (point d arret)
    s *= sg; o = np.argsort(s)
    out.write('# s/D x z Cp q Ch  (D=2.8, s>0 cote epaule au vent)\n')
    for k in o:
        u, v, c = path[k]
        out.write('%.6f %.6f %.6f %.6f %.6g %.6g\n' % (s[k] / 2.8, mid[k, 0], mid[k, 2], Cp[c], Q[c], Ch[c]))
else:
    x0 = None
    for y0 in (0.0, 0.3):
        X, comps, Cp, Q, Ch = cut(y0)
        if x0 is None: x0 = X[:, 0].min()
        print('PREX coupe y=%.1f : %d composantes (%s segments) ; x nez = %.5f' % (y0, len(comps), [len(c) for c in comps], x0))
        out.write('# y=%.1f : x-x_nez z Cp q Ch\n' % y0)
        for path in comps:
            for u, v, c in path:
                m = (X[u] + X[v]) / 2
                out.write('%.6f %.6f %.6f %.6g %.6g\n' % (m[0] - x0, m[2], Cp[c], Q[c], Ch[c]))
            out.write('\n')
        out.write('\n')
out.close()

# ---- cartes
if len(sys.argv) > 6 and sys.argv[6] == 'nomap': sys.exit(0)
v = GetActiveViewOrCreate('RenderView'); v.ViewSize = [1100, 900]; v.OrientationAxesVisibility = 0
v.UseColorPaletteForBackground = 0; v.Background = [1, 1, 1]; v.Background2 = [1, 1, 1]
q99 = float(__import__("os").environ.get("QMAX", np.percentile(q, 99)))  # QMAX : echelle de q fixee
for fld, rng, tit in (('Cp', (0, max(cp.max(), 0.1)), 'Cp'), ('q', (0, q99), 'q (W/m2)'), ('Ch', (0, q99 / qref), 'Ch')):
    r = Show(ch, v); ColorBy(r, ('CELLS', fld)); lut = GetColorTransferFunction(fld); lut.ApplyPreset('Turbo', True)
    lut.RescaleTransferFunction(*rng); lut.AutomaticRescaleRangeMode = 'Never'
    sb = GetScalarBar(lut, v); sb.Title = tit; sb.ComponentTitle = ''; sb.Visibility = 1
    sb.TitleColor = [0, 0, 0]; sb.LabelColor = [0, 0, 0]; sb.TitleFontSize = 22; sb.LabelFontSize = 18
    sb.WindowLocation = 'Any Location'; sb.Position = [0.86, 0.1]; sb.ScalarBarLength = 0.8
    Render(v)
    for vw, (pos, fp, up) in enumerate(
        [((6.5, -4.5, 1.8), (-0.8, 0, 0.45), (0, 0, 1)), ((-6.0, -5.0, 3.0), (-0.8, 0, 0.45), (0, 0, 1))] if kind == 'ARD' else
        [((-2.5, 6.5, -5.5), (2.0, 0, -0.2), (0, 0, 1)), ((-2.5, 6.5, 4.5), (2.0, 0, -0.2), (0, 0, 1))]):
        v.CameraPosition = pos; v.CameraFocalPoint = fp; v.CameraViewUp = up; v.CameraParallelProjection = 0; v.CameraViewAngle = 30
        SaveScreenshot('%s_%s_v%d.png' % (tag, fld, vw), v, ImageResolution=[1100, 900])
    sb.Visibility = 0; Hide(ch, v)
print('fini', flush=True)
