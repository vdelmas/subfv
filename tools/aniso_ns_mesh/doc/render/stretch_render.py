# coupe y=0 coloree par l etirement l_max^3/(6 sqrt2 V) (log 1-30), dessus de couche (rouge), paroi (noir), choc it5 (magenta)
# usage : pvbatch stretch_render.py <vtu> <png> <xc> <zc> <demi-hauteur> <aretes 0/1> <barre 0/1> [cadre xc zc demi-hauteur]
import sys
from paraview.simple import *
F, OUT, XC, ZC, HS, ED, BAR = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6] == '1', sys.argv[7] == '1'
v = CreateView('RenderView'); v.ViewSize = [1200, 1000]; v.OrientationAxesVisibility = 0; v.UseColorPaletteForBackground = 0; v.Background = [1, 1, 1]
r = XMLUnstructuredGridReader(FileName=[F]); c = Clip(Input=r); c.ClipType = 'Box'; c.ClipType.Position = [XC - 1.3 * HS, -0.5, ZC - 1.1 * HS]; c.ClipType.Length = [2.6 * HS, 1.0, 2.2 * HS]; c.Invert = 1; c.Crinkleclip = 1
s = Slice(Input=c); s.SliceType.Origin = [0, 0, 0]; s.SliceType.Normal = [0, 1, 0]; s.Triangulatetheslice = 0
d = Show(s, v); d.SetRepresentationType('Surface With Edges' if ED else 'Surface'); d.EdgeColor = [0.15, 0.15, 0.15]; d.Ambient = 1.0; d.Diffuse = 0.0
ColorBy(d, ('CELLS', 'etirement')); l = GetColorTransferFunction('etirement'); l.ApplyPreset('Viridis', True); l.UseLogScale = 1; l.AutomaticRescaleRangeMode = 'Never'; l.RescaleTransferFunction(1.0, 30.0); d.LookupTable = l
if BAR:
    d.SetScalarBarVisibility(v, True); b = GetScalarBar(l, v); b.Title = 'etirement'; b.ComponentTitle = ''; b.TitleColor = b.LabelColor = [0, 0, 0]; b.TitleFontSize = 22; b.LabelFontSize = 18
    b.WindowLocation = 'Any Location'; b.Position = [0.88, 0.05]; b.ScalarBarLength = 0.4
def line(src, col, w, dashed=False):
    t = Slice(Input=src); t.SliceType.Origin = [0, 0, 0]; t.SliceType.Normal = [0, 1, 0]
    dt = Show(t, v); dt.ColorArrayName = [None, '']; dt.AmbientColor = dt.DiffuseColor = col; dt.LineWidth = w; dt.Ambient = 1.0; dt.Diffuse = 0.0; dt.RenderLinesAsTubes = 0
line(XMLUnstructuredGridReader(FileName=['top.vtu']), [0.9, 0.1, 0.1], 4.0)
line(XMLUnstructuredGridReader(FileName=['skin.vtu']), [0, 0, 0], 4.0)
sh = XMLPolyDataReader(FileName=['shock_it5.vtp']); ds = Show(sh, v); ds.ColorArrayName = [None, '']; ds.AmbientColor = ds.DiffuseColor = [1.0, 0.0, 1.0]; ds.LineWidth = 4.0; ds.Ambient = 1.0; ds.Diffuse = 0.0
if len(sys.argv) > 10:
    bx, bz, bh = float(sys.argv[8]), float(sys.argv[9]), float(sys.argv[10]); w = bh * 1.2
    pl = PolyLineSource(); pl.Points = [bx - w, -0.01, bz - bh, bx + w, -0.01, bz - bh, bx + w, -0.01, bz + bh, bx - w, -0.01, bz + bh]; pl.Closed = 1
    dp = Show(pl, v); dp.ColorArrayName = [None, '']; dp.AmbientColor = dp.DiffuseColor = [0, 0, 0]; dp.LineWidth = 3.0; dp.Ambient = 1.0; dp.Diffuse = 0.0
Render(v); v.CameraParallelProjection = 1
v.CameraFocalPoint = [XC, 0.0, ZC]; v.CameraPosition = [XC, -20.0, ZC]; v.CameraViewUp = [0, 0, 1]; v.CameraParallelScale = HS
SaveScreenshot(OUT, v, ImageResolution=[1200, 1000]); print('ok', OUT)
