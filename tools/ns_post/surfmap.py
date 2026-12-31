# pvbatch surfcut.py <coeffs.pvtu> <ARD|PREX> <tag> <rhoinf> <vinf>
# cartes de surface Cp / q seules, palette inferno sans barre (QMAX en W/m2) (ARD : y=0, abscisse s ; PREX : y=0 et y=0.3, abscisse x)
import sys, math
import numpy as np
from paraview.simple import *
from paraview import servermanager as sm
from vtk.util.numpy_support import vtk_to_numpy as v2n

f, kind, tag, rinf, vinf = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
qref = 0.5 * rinf * vinf**3
rd = XMLPartitionedUnstructuredGridReader(FileName=[f])
mb = MergeBlocks(Input=rd)
ch = Calculator(Input=mb, AttributeType='Cell Data', ResultArrayName='Ch', Function='q/%.12g' % qref)
ch.UpdatePipeline()
d = sm.Fetch(ch)
q = v2n(d.GetCellData().GetArray('q')); cp = v2n(d.GetCellData().GetArray('Cp'))
print('%s : %d faces de paroi ; q min/max %.4g / %.4g W/m2 ; q<0 : %d faces ; Cp max %.4f ; Ch max %.4g ; qref %.6g'
      % (tag, d.GetNumberOfCells(), q.min(), q.max(), (q < 0).sum(), cp.max(), q.max() / qref, qref), flush=True)

# ---- cartes
if len(sys.argv) > 6 and sys.argv[6] == 'nomap': sys.exit(0)
v = GetActiveViewOrCreate('RenderView'); v.ViewSize = [1100, 900]; v.OrientationAxesVisibility = 0
v.UseColorPaletteForBackground = 0; v.Background = [1, 1, 1]; v.Background2 = [1, 1, 1]
QM = float(__import__("os").environ["QMAX"])  # echelle de q (W/m2), fixee
for fld, rng in (('Cp', (0, 2.0)), ('q', (0, QM))):  # palette du document (inferno), barre de couleur a part (gnuplot)
    r = Show(ch, v); r.Ambient = 1.0; r.Diffuse = 0.0; r.Specular = 0.0; ColorBy(r, ('CELLS', fld)); lut = GetColorTransferFunction(fld); lut.ApplyPreset('Inferno', True)
    lut.RescaleTransferFunction(*rng); lut.AutomaticRescaleRangeMode = 'Never'; r.SetScalarBarVisibility(v, False)
    Render(v)
    for vw, (pos, fp, up) in enumerate(
        [((6.5, -4.5, 1.8), (-0.8, 0, 0.45), (0, 0, 1)), ((-6.0, -5.0, 3.0), (-0.8, 0, 0.45), (0, 0, 1))] if kind == 'ARD' else
        [((-2.5, 6.5, -5.5), (2.0, 0, -0.2), (0, 0, 1)), ((-2.5, 6.5, 4.5), (2.0, 0, -0.2), (0, 0, 1))]):
        v.CameraPosition = pos; v.CameraFocalPoint = fp; v.CameraViewUp = up; v.CameraParallelProjection = 0; v.CameraViewAngle = 30
        SaveScreenshot('%s_%s_v%d.png' % (tag, fld, vw), v, ImageResolution=[1100, 900])
    Hide(ch, v)
print('fini', flush=True)
