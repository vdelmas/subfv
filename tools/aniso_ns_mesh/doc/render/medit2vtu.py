# .mesh (medit) -> .vtu ; usage : pvpython medit2vtu.py in.mesh out.vtu [tri|tet] [ref_tri] [ntag]
# tri : triangles (de reference ref_tri si donnee, sinon ceux a moins de 3 m du corps) ; tet : tetras, champ 'origine' = 1 pour les ntag premiers
import sys, numpy as np, vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
fn, out, kind = sys.argv[1], sys.argv[2], sys.argv[3]
t = open(fn).read().split(); i = t.index('Vertices'); n = int(t[i+1]); V = np.array(t[i+2:i+2+4*n], float).reshape(n, 4)[:, :3]
g = vtk.vtkUnstructuredGrid(); p = vtk.vtkPoints(); p.SetData(numpy_to_vtk(V, deep=1)); g.SetPoints(p)
if kind == 'tri':
    j = t.index('Triangles'); m = int(t[j+1]); T = np.array(t[j+2:j+2+4*m], int).reshape(m, 4)
    if len(sys.argv) > 4 and sys.argv[4] != '-': T = T[T[:, 3] == int(sys.argv[4])]
    else: T = T[np.linalg.norm(V[T[:, :3]-1].mean(1) - np.array([-0.96, 0, 0.35]), axis=1) < 3]
    C = T[:, :3] - 1; ct, k = vtk.VTK_TRIANGLE, 3
else:
    j = t.index('Tetrahedra'); m = int(t[j+1]); T = np.array(t[j+2:j+2+5*m], int).reshape(m, 5); C = T[:, :4] - 1; ct, k = vtk.VTK_TETRA, 4
ca = vtk.vtkCellArray(); ca.SetCells(len(C), numpy_to_vtkIdTypeArray(np.c_[np.full(len(C), k), C].ravel().astype(np.int64), deep=1)); g.SetCells(ct, ca)
if kind == 'tri':
    e = np.stack([np.linalg.norm(V[C[:, a]] - V[C[:, (a + 1) % 3]], axis=1) for a in range(3)], 1)
    for nm, val in [('arete_max', e.max(1)), ('arete_min', e.min(1)), ('rapport', e.max(1) / e.min(1))]:
        a = numpy_to_vtk(val.copy(), deep=1); a.SetName(nm); g.GetCellData().AddArray(a)
if kind == 'tet':
    o = np.zeros(len(C), np.int32)
    if len(sys.argv) > 5: o[:int(sys.argv[5])] = 1
    X = V[C]; vol = np.abs(np.einsum('ij,ij->i', X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6
    L = np.max([np.linalg.norm(X[:, a] - X[:, b], axis=1) for a in range(4) for b in range(a + 1, 4)], 0)
    st = numpy_to_vtk(L**3 / (6 * np.sqrt(2) * vol), deep=1); st.SetName('etirement'); g.GetCellData().AddArray(st)
    a = numpy_to_vtk(o, deep=1); a.SetName('origine'); g.GetCellData().AddArray(a)
w = vtk.vtkXMLUnstructuredGridWriter(); w.SetFileName(out); w.SetInputData(g); w.SetDataModeToBinary(); w.Write(); print('ok', out, len(C))
