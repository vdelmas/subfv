# peau coloree par une grandeur de triangle (log) ; usage : pvbatch size_render.py <vtu> <png> <champ> <min> <max> <vue avant|arriere>
import sys
from paraview.simple import *
F, OUT, FLD, A, B, VUE = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
v = CreateView('RenderView'); v.ViewSize = [1200, 1000]; v.OrientationAxesVisibility = 0; v.UseColorPaletteForBackground = 0; v.Background = [1, 1, 1]
r = XMLUnstructuredGridReader(FileName=[F]); d = Show(r, v); ColorBy(d, ('CELLS', FLD)); l = GetColorTransferFunction(FLD); l.ApplyPreset('Viridis', True)
l.UseLogScale = 1; l.AutomaticRescaleRangeMode = 'Never'; l.RescaleTransferFunction(A, B); d.LookupTable = l
d.SetScalarBarVisibility(v, True); sb = GetScalarBar(l, v); sb.Title = FLD + ' (m)' if FLD != 'rapport' else 'rapport max/min'; sb.ComponentTitle = ''; sb.TitleColor = sb.LabelColor = [0, 0, 0]; sb.TitleFontSize = 20; sb.LabelFontSize = 16
Render(v); v.CameraParallelProjection = 1; v.CameraViewUp = [0, 0, 1]; v.CameraFocalPoint = [-0.7, 0, 0.3]; v.CameraParallelScale = 1.7
v.CameraPosition = [4.5, -4.0, 2.2] if VUE == 'avant' else [-5.5, -3.5, 1.5]
SaveScreenshot(OUT, v, ImageResolution=[1200, 1000]); print('ok', OUT)
