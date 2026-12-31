import sys, numpy as np
from paraview.simple import *
from paraview import servermanager as sm
from vtk.util.numpy_support import vtk_to_numpy as v2n
# q moyen pondere par l aire : avant x<0.5, milieu 0.5<x<3.8 ; faces a q<0
cs = CellSize(Input=MergeBlocks(Input=XMLPartitionedUnstructuredGridReader(FileName=[sys.argv[1]]))); cs.ComputeArea = 1
d = sm.Fetch(CellCenters(Input=cs)); q = v2n(d.GetPointData().GetArray("q")); A = v2n(d.GetPointData().GetArray("Area")); X = v2n(d.GetPoints().GetData())
a = X[:, 0] < 0.5; m = (X[:, 0] >= 0.5) & (X[:, 0] < 3.8); n = q < 0
print("%s : q moy avant %.3f milieu %.3f MW/m2 ; q<0 : %d faces, aire %.4f m2, q min %.3g, x %.2f..%.2f, |y| med %.3f" % (sys.argv[1], (q[a] * A[a]).sum() / A[a].sum() / 1e6, (q[m] * A[m]).sum() / A[m].sum() / 1e6, n.sum(), A[n].sum(), q.min(), X[n, 0].min(), X[n, 0].max(), np.median(abs(X[n, 1]))), flush=True)
