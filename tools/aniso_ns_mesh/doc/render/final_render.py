# coupe y=0 du maillage final (prismes orange, tetras bleus), paroi ARD noire, dessus de couche rouge ; usage : pvbatch final_render.py <y0.vtu> <png> <xc> <zc> <demi-hauteur>
import sys
from paraview.simple import *
F, OUT, XC, ZC, HS = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
v = CreateView('RenderView'); v.ViewSize = [1300, 1000]; v.OrientationAxesVisibility = 0; v.UseColorPaletteForBackground = 0; v.Background = [1, 1, 1]
r = XMLUnstructuredGridReader(FileName=[F]); d = Show(r, v); d.SetRepresentationType('Surface With Edges'); ColorBy(d, ('CELLS', 'ctype'))
l = GetColorTransferFunction('ctype'); l.InterpretValuesAsCategories = 1; l.Annotations = ['4', 'tet', '6', 'prism']; l.IndexedColors = [0.80, 0.87, 0.97, 0.99, 0.80, 0.60]; d.LookupTable = l
d.EdgeColor = [0.1, 0.1, 0.25]; d.Ambient = 1.0; d.Diffuse = 0.0
for fn, col in [('skin.vtu', [0, 0, 0]), ('top.vtu', [0.9, 0.1, 0.1])]:
    t = Slice(Input=XMLUnstructuredGridReader(FileName=[fn])); t.SliceType.Origin = [0, 0, 0]; t.SliceType.Normal = [0, 1, 0]
    t = Transform(Input=t); t.Transform.Translate = [0, -0.002, 0]
    dt = Show(t, v); dt.ColorArrayName = [None, '']; dt.AmbientColor = dt.DiffuseColor = col; dt.LineWidth = 4.0; dt.Ambient = 1.0; dt.Diffuse = 0.0
Render(v); v.CameraParallelProjection = 1; v.CameraFocalPoint = [XC, 0.0, ZC]; v.CameraPosition = [XC, -20.0, ZC]; v.CameraViewUp = [0, 0, 1]; v.CameraParallelScale = HS
SaveScreenshot(OUT, v, ImageResolution=[1300, 1000]); print('ok', OUT)
