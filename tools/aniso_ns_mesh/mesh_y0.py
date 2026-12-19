# coupe y=0 du maillage, prismes en orange, tetras en bleu ; usage : pvbatch mesh_y0.py <vtu> <png> <xc> <zc> <demi-hauteur> [edges 0/1]
import sys
from paraview.simple import *
F, OUT, XC, ZC, HS = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
ED = len(sys.argv) < 7 or sys.argv[6] == '1'
r = XMLUnstructuredGridReader(FileName=[F])
v = CreateView('RenderView'); v.ViewSize = [1300, 1000]; v.OrientationAxesVisibility = 0; v.UseColorPaletteForBackground = 0; v.Background = [1, 1, 1]
d = Show(r, v); d.SetRepresentationType('Surface With Edges' if ED else 'Surface'); ColorBy(d, ('CELLS', 'ctype'))
l = GetColorTransferFunction('ctype'); l.InterpretValuesAsCategories = 1; l.Annotations = ['4', 'tet', '6', 'prism']
l.IndexedColors = [0.80, 0.87, 0.97, 0.99, 0.80, 0.60]; d.LookupTable = l
d.EdgeColor = [0.1, 0.1, 0.25]; d.LineWidth = 1.0; d.Ambient = 1.0; d.Diffuse = 0.0
Render(v); v.CameraParallelProjection = 1
v.CameraFocalPoint = [XC, 0.0, ZC]; v.CameraPosition = [XC, -20.0, ZC]; v.CameraViewUp = [0, 0, 1]; v.CameraParallelScale = HS
SaveScreenshot(OUT, v, ImageResolution=[1300, 1000]); print('ok', OUT)
