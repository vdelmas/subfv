# pvbatch surfzoom.py <coeffs.pvtu> <tag> <rhoinf> <vinf> : zoom PREX sur les charnieres des volets, Cp et q (QMAX), inferno sans barre
# cartes de surface Cp / q seules, palette inferno sans barre (QMAX en W/m2) (ARD : y=0, abscisse s ; PREX : y=0 et y=0.3, abscisse x)
import sys, math
import numpy as np
from paraview.simple import *
from paraview import servermanager as sm
from vtk.util.numpy_support import vtk_to_numpy as v2n

f, tag, rinf, vinf = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
qref = 0.5 * rinf * vinf**3
rd = XMLPartitionedUnstructuredGridReader(FileName=[f])
mb = MergeBlocks(Input=rd)
ch = Calculator(Input=mb, AttributeType='Cell Data', ResultArrayName='Ch', Function='q/%.12g' % qref)
ch.UpdatePipeline()
v = GetActiveViewOrCreate("RenderView"); v.ViewSize = [1400, 900]; v.OrientationAxesVisibility = 0
v.UseColorPaletteForBackground = 0; v.Background = [1, 1, 1]; v.Background2 = [1, 1, 1]
QM = float(__import__("os").environ["QMAX"])
views = [((2.2, -2.4, -2.6), (4.05, 0.0, -0.72)), ((3.2, -1.3, -1.6), (3.95, -0.32, -0.70))]
for fld, rng in (("Cp", (0, 2.0)), ("q", (0, QM))):
    r = Show(ch, v); r.Ambient = 1.0; r.Diffuse = 0.0; r.Specular = 0.0; ColorBy(r, ("CELLS", fld)); lut = GetColorTransferFunction(fld); lut.ApplyPreset("Inferno", True)
    lut.RescaleTransferFunction(*rng); lut.AutomaticRescaleRangeMode = "Never"; r.SetScalarBarVisibility(v, False)
    Render(v)
    for vw, (pos, fp) in enumerate(views):
        v.CameraPosition = pos; v.CameraFocalPoint = fp; v.CameraViewUp = (0, 0, 1); v.CameraParallelProjection = 0; v.CameraViewAngle = 30
        SaveScreenshot("%s_%s_z%d.png" % (tag, fld, vw), v, ImageResolution=[1400, 900])
    Hide(ch, v)
print("fini", flush=True)
