# tetras d un .mesh -> vtu avec ctype=4 ; usage : pvpython mesh2vtu.py in.mesh out.vtu
import sys, numpy as np, vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
L = open(sys.argv[1]).read().split('\n'); idx = {l.strip(): k for k, l in enumerate(L) if l.strip() in ('Vertices', 'Tetrahedra')}
k = idx['Vertices']; n = int(L[k + 1]); V = np.array(' '.join(L[k + 2:k + 2 + n]).split(), float).reshape(n, 4)[:, :3]
k = idx['Tetrahedra']; n = int(L[k + 1]); T = np.array(' '.join(L[k + 2:k + 2 + n]).split(), np.int64).reshape(n, 5)[:, :4] - 1
g = vtk.vtkUnstructuredGrid(); p = vtk.vtkPoints(); p.SetData(numpy_to_vtk(V, deep=1)); g.SetPoints(p)
ca = vtk.vtkCellArray(); ca.SetCells(n, numpy_to_vtkIdTypeArray(np.c_[np.full(n, 4), T].ravel(), deep=1)); g.SetCells(vtk.VTK_TETRA, ca)
a = numpy_to_vtk(np.full(n, 4, np.int32), deep=1); a.SetName('ctype'); g.GetCellData().AddArray(a)
w = vtk.vtkXMLUnstructuredGridWriter(); w.SetFileName(sys.argv[2]); w.SetInputData(g); w.Write(); print('ok', n)
