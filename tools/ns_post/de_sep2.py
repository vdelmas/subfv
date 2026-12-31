# pvpython de_sep2.py <output.pvtu> <coeffs.pvtu> : plan y=0 extrados, -92<x<-70 mm : profils de paroi (distance exacte a la surface)
import sys, numpy as np, vtk
from paraview.simple import *
from paraview import servermanager as sm
from vtk.util.numpy_support import vtk_to_numpy as v2n
OUT, CO = sys.argv[1:3]
r = XMLPartitionedUnstructuredGridReader(FileName=[OUT]); r.CellArrayStatus = ['Centroid', 'Velocity', 'Temperature', 'Pressure']
d = sm.Fetch(MergeBlocks(Input=r)); cd = d.GetCellData()
C = v2n(cd.GetArray('Centroid')); U = v2n(cd.GetArray('Velocity')); T = v2n(cd.GetArray('Temperature')); Pr = v2n(cd.GetArray('Pressure'))
m = (abs(C[:, 1]) < 1e-3) & (C[:, 0] > -0.092) & (C[:, 0] < -0.070) & (C[:, 2] > 0.028) & (C[:, 2] < 0.05)
C, U, T, Pr = C[m], U[m], T[m], Pr[m]
w = sm.Fetch(MergeBlocks(Input=XMLPartitionedUnstructuredGridReader(FileName=[CO])))
g = vtk.vtkGeometryFilter(); g.SetInputData(w); g.Update(); tf = vtk.vtkTriangleFilter(); tf.SetInputData(g.GetOutput()); tf.Update()
loc = vtk.vtkCellLocator(); loc.SetDataSet(tf.GetOutput()); loc.BuildLocator()
cp = [0., 0., 0.]; cid = vtk.reference(0); sid = vtk.reference(0); d2 = vtk.reference(0.)
D = np.zeros(len(C))
for k in range(len(C)):
    loc.FindClosestPoint(C[k].tolist(), cp, cid, sid, d2); D[k] = np.sqrt(d2.get())
keep = D < 3e-3; C, U, T, Pr, D = C[keep], U[keep], T[keep], Pr[keep], D[keep]
rev = U[:, 0] < 0
print('%d mailles (|y|<1 mm, <3 mm de la paroi) ; %d a u_x<0' % (len(C), rev.sum()))
if rev.any(): print('  u_x<0 : x de %.2f a %.2f mm, hauteur max %.3f mm, u_x min %.1f m/s' % (C[rev, 0].min()*1e3, C[rev, 0].max()*1e3, D[rev].max()*1e3, U[rev, 0].min()))
print('  x (mm) | 1re maille : d (um) u_x T | u_x min a d<0,3 mm | h max u_x<0 (mm) | p/pinf 1re maille')
for a in np.arange(-92, -70, 0.5):
    b = (C[:, 0] >= a*1e-3) & (C[:, 0] < (a+0.5)*1e-3)
    if not b.any(): continue
    k = np.where(b)[0][np.argmin(D[b])]; b2 = b & (D < 3e-4)
    print('  %6.1f | %7.3f %7.1f %5.0f | %7.1f | %5.3f | %5.1f' % (a, D[k]*1e6, U[k, 0], T[k], U[b2, 0].min() if b2.any() else np.nan, D[b & rev].max()*1e3 if (b & rev).any() else 0, Pr[k]/1766.26))
