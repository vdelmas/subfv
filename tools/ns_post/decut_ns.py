# coupe y=0 du double ellipsoide NS : x z Cp q (centres des segments) + stats de paroi ; pvbatch decut_ns.py <coeffs.pvtu> <sortie.dat>
import sys, numpy as np
from paraview.simple import *
from paraview import servermanager as sm
from vtk.util.numpy_support import vtk_to_numpy as v2n
r = MergeBlocks(Input=XMLPartitionedUnstructuredGridReader(FileName=[sys.argv[1]])); r.UpdatePipeline(); d = sm.Fetch(r)
q = v2n(d.GetCellData().GetArray("q")); cp = v2n(d.GetCellData().GetArray("Cp"))
print("STATS %s : %d faces ; q min/max %.4g / %.4g ; q<0 %d ; Cp max %.4f" % (sys.argv[1], len(q), q.min(), q.max(), (q < 0).sum(), cp.max()), flush=True)
sl = Slice(Input=r); sl.SliceType = "Plane"; sl.SliceType.Origin = [0, 0, 0]; sl.SliceType.Normal = [0, 1, 0]; sl.Triangulatetheslice = 0
c = CellCenters(Input=MergeBlocks(Input=sl)); c.UpdatePipeline(); g = sm.Fetch(c)
X = v2n(g.GetPoints().GetData()); pd = g.GetPointData(); Cp = v2n(pd.GetArray("Cp")); Q = v2n(pd.GetArray("q"))
k = X[:, 0] < 0.0570; X, Cp, Q = X[k], Cp[k], Q[k]; o = np.argsort(X[:, 0])
np.savetxt(sys.argv[2], np.c_[X[o, 0], X[o, 2], Cp[o], Q[o]], header="x z Cp q (y=0)", fmt="%.6g"); print(sys.argv[2], len(Cp))
