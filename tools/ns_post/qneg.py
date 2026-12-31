import sys, numpy as np
from paraview.simple import *
from paraview import servermanager as sm
from vtk.util.numpy_support import vtk_to_numpy as v2n
# localisation des faces a q<0 : histogramme en x, en y, et part sur le culot / les volets
cs = CellSize(Input=MergeBlocks(Input=XMLPartitionedUnstructuredGridReader(FileName=[sys.argv[1]]))); cs.ComputeArea = 1
d = sm.Fetch(CellCenters(Input=cs)); q = v2n(d.GetPointData().GetArray("q")); A = v2n(d.GetPointData().GetArray("Area")); X = v2n(d.GetPoints().GetData())
n = q < 0; print("q<0 : %d faces, aire %.4f m2, q min %.3g" % (n.sum(), A[n].sum(), q.min()))
for lo, hi in ((-1, 0.5), (0.5, 3.8), (3.8, 3.99), (3.99, 4.01), (4.01, 9)):
    m = n & (X[:, 0] >= lo) & (X[:, 0] < hi); print("  x %5.2f..%5.2f : %5d faces, aire %.4f m2, q min %.3g, z med %.3f, |y| med %.3f" % (lo, hi, m.sum(), A[m].sum(), q[m].min() if m.any() else 0, np.median(X[m, 2]) if m.any() else 0, np.median(abs(X[m, 1])) if m.any() else 0))
