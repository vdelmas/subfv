# coupe y=0 (mailles coupees, non triangulees), paroi ARD en noir, dessus de couche en rouge ; usage : pvbatch slice_render.py <vtu> <png> <xc> <zc> <demi-hauteur> <origine 0/1>
import sys
from paraview.simple import *
F, OUT, XC, ZC, HS, ORI = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6] == '1'
v = CreateView('RenderView'); v.ViewSize = [1200, 1000]; v.OrientationAxesVisibility = 0; v.UseColorPaletteForBackground = 0; v.Background = [1, 1, 1]
r = XMLUnstructuredGridReader(FileName=[F]); c = Clip(Input=r); c.ClipType = 'Box'; c.ClipType.Position = [XC - 1.3 * HS, -0.5, ZC - 1.1 * HS]; c.ClipType.Length = [2.6 * HS, 1.0, 2.2 * HS]; c.Invert = 1; c.Crinkleclip = 1
s = Slice(Input=c); s.SliceType.Origin = [0, 0, 0]; s.SliceType.Normal = [0, 1, 0]; s.Triangulatetheslice = 0
d = Show(s, v); d.SetRepresentationType('Surface With Edges'); d.EdgeColor = [0.1, 0.1, 0.25]; d.Ambient = 1.0; d.Diffuse = 0.0
if ORI:
    ColorBy(d, ('CELLS', 'origine')); l = GetColorTransferFunction('origine'); l.InterpretValuesAsCategories = 1
    l.Annotations = ['0', 'gmsh', '1', 'it5']; l.IndexedColors = [0.75, 0.93, 0.75, 0.80, 0.87, 0.97]; d.LookupTable = l
else:
    d.AmbientColor = d.DiffuseColor = [0.80, 0.87, 0.97]
for fn, col in [('skin.vtu', [0, 0, 0]), ('top.vtu', [0.9, 0.1, 0.1])]:
    t = Slice(Input=XMLUnstructuredGridReader(FileName=[fn])); t.SliceType.Origin = [0, 0, 0]; t.SliceType.Normal = [0, 1, 0]
    t = Transform(Input=t); t.Transform.Translate = [0, -0.002, 0]
    dt = Show(t, v); dt.ColorArrayName = [None, '']; dt.AmbientColor = dt.DiffuseColor = col; dt.LineWidth = 4.0; dt.Ambient = 1.0; dt.Diffuse = 0.0
if False:
    t = Slice(Input=XMLUnstructuredGridReader(FileName=[sys.argv[7]])); t.SliceType.Origin = [0, 0, 0]; t.SliceType.Normal = [0, 1, 0]
    t = Transform(Input=t); t.Transform.Translate = [0, -0.002, 0]
    dt = Show(t, v); dt.ColorArrayName = [None, '']; dt.AmbientColor = dt.DiffuseColor = [0.85, 0.1, 0.1]; dt.LineWidth = 3.0; dt.Ambient = 1.0; dt.Diffuse = 0.0
Render(v); v.CameraParallelProjection = 1
v.CameraFocalPoint = [XC, 0.0, ZC]; v.CameraPosition = [XC, -20.0, ZC]; v.CameraViewUp = [0, 0, 1]; v.CameraParallelScale = HS
SaveScreenshot(OUT, v, ImageResolution=[1200, 1000]); print('ok', OUT)
