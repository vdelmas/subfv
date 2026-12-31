# pvpython h1.py <run> <k> <sortie.vtu> : hauteur de la 1re maille sur chaque face de paroi (max distance des noeuds de la maille au plan de la face)
import sys, glob, numpy as np
from paraview.simple import *
from paraview import servermanager as sm
from vtk.util.numpy_support import vtk_to_numpy as v2n, numpy_to_vtk as n2v
from scipy.spatial import cKDTree
R, K, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
W = sm.Fetch(MergeBlocks(Input=XMLPartitionedUnstructuredGridReader(FileName=['%s/coeffs_%s.pvtu' % (R, K)])))
wp = v2n(W.GetPoints().GetData()); nw = W.GetNumberOfCells()
wc = np.zeros((nw, 3)); wn = np.zeros((nw, 3)); wa = np.zeros(nw)
for i in range(nw):
    ids = W.GetCell(i).GetPointIds(); P = wp[[ids.GetId(j) for j in range(ids.GetNumberOfIds())]]
    wc[i] = P.mean(0); n = np.cross(P[1] - P[0], P[2] - P[0]); wa[i] = 0.5 * np.linalg.norm(n); wn[i] = n / np.linalg.norm(n)
fs = glob.glob('%s/*_output_%s.vtu' % (R, K))
rds = [XMLUnstructuredGridReader(FileName=f, CellArrayStatus=['Centroid', 'Temperature']) for f in fs]
V = sm.Fetch(MergeBlocks(Input=GroupDatasets(Input=rds)))
C = v2n(V.GetCellData().GetArray('Centroid')); T = v2n(V.GetCellData().GetArray('Temperature')); vp = v2n(V.GetPoints().GetData())
dist, idx = cKDTree(C).query(wc)
h = np.zeros(nw); dc = np.zeros(nw); nn = np.zeros(nw, int); typ = np.zeros(nw, int)
for i in range(nw):
    c = V.GetCell(int(idx[i])); ids = c.GetPointIds(); P = vp[[ids.GetId(j) for j in range(ids.GetNumberOfIds())]]
    s = (P - wc[i]) @ wn[i]; h[i] = np.abs(s).max(); dc[i] = abs((C[idx[i]] - wc[i]) @ wn[i]); nn[i] = len(P); typ[i] = c.GetCellType()
for n, a in (('h1', h), ('d_centre', dc), ('T1', T[idx]), ('cell_type', typ.astype(float)), ('area', wa)):
    x = n2v(np.ascontiguousarray(a)); x.SetName(n); W.GetCellData().AddArray(x)
from vtk import vtkXMLUnstructuredGridWriter
w = vtkXMLUnstructuredGridWriter(); w.SetFileName(OUT); w.SetInputData(W); w.Write()
q = v2n(W.GetCellData().GetArray('q'))
print('faces %d ; types de 1re maille %s' % (nw, dict(zip(*np.unique(typ, return_counts=True)))))
print('h1 : min %.3g q01 %.3g med %.3g q99 %.3g max %.3g' % (h.min(), *np.quantile(h, [.01, .5, .99]), h.max()))
print('h1 / (2 d_centre) : med %.3f q01 %.3f q99 %.3f' % tuple(np.quantile(h / (2 * dc), [.5, .01, .99])))
m = wc[:, 0] > -0.25
for lo, hi in ((0, .5e-6), (.5e-6, 1.5e-6), (1.5e-6, 2.5e-6), (2.5e-6, 5e-6), (5e-6, 1e-4), (1e-4, 1)):
    s = m & (h >= lo) & (h < hi)
    if s.sum(): print('bouclier h1 dans [%.2g, %.2g) : %6d faces, q med %.4g W/m2, q min %.4g max %.4g' % (lo, hi, s.sum(), np.median(q[s]), q[s].min(), q[s].max()))
print('correlation bouclier log h1 / q : %.3f' % np.corrcoef(np.log(h[m]), q[m])[0, 1])
