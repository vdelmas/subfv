# peau en surface avec aretes ; usage : pvbatch surf_render.py <vtu> <png> <global|epaule>
import sys
from paraview.simple import *
F, OUT, M = sys.argv[1], sys.argv[2], sys.argv[3]
v = CreateView('RenderView'); v.ViewSize = [1200, 1000]; v.OrientationAxesVisibility = 0; v.UseColorPaletteForBackground = 0; v.Background = [1, 1, 1]
r = XMLUnstructuredGridReader(FileName=[F]); d = Show(r, v); d.SetRepresentationType('Surface With Edges'); d.ColorArrayName = [None, '']
d.AmbientColor = d.DiffuseColor = [0.85, 0.88, 0.95]; d.EdgeColor = [0.1, 0.1, 0.3]
Render(v)
if M == 'global':
    v.CameraFocalPoint = [-0.7, 0, 0.3]; v.CameraPosition = [4.5, -4.0, 2.2]; v.CameraViewUp = [0, 0, 1]; v.CameraParallelProjection = 1; v.CameraParallelScale = 1.9
else:  # epaule du bouclier, cote z>0, vue de l amont legerement de cote
    v.CameraFocalPoint = [0.068, 0.0, 1.459]; v.CameraPosition = [0.668, -0.4, 3.459]; v.CameraViewUp = [0, 0, 1]; v.CameraParallelProjection = 1; v.CameraParallelScale = 0.05
SaveScreenshot(OUT, v, ImageResolution=[1200, 1000]); print('ok', OUT)
