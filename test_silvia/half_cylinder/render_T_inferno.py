# Temperature of the final state, style of tex_ard_prex_adapt: Inferno, fixed
# range 200-30000 K, flat cell colours, white background, no colour bar.
# Usage: pvbatch render_T_inferno.py <run_dir> [<run_dir> ...]
import sys
from paraview.simple import *

TMIN, TMAX = 200.0, 30000.0
W, H = 1300, 670

for run in sys.argv[1:]:
    reader = XMLPartitionedUnstructuredGridReader(FileName=[f"{run}/output_-1.pvtu"])
    view = CreateView("RenderView")
    view.ViewSize = [W, H]
    view.OrientationAxesVisibility = 0
    view.UseColorPaletteForBackground = 0
    view.Background = [1, 1, 1]
    view.Background2 = [1, 1, 1]
    view.CameraParallelProjection = 1

    disp = Show(reader, view)
    ColorBy(disp, ("CELLS", "T"))
    disp.DisableLighting = 1
    lut = GetColorTransferFunction("T")
    lut.ApplyPreset("Inferno", True)
    lut.AutomaticRescaleRangeMode = "Never"
    lut.RescaleTransferFunction(TMIN, TMAX)
    disp.SetScalarBarVisibility(view, False)
    Render(view)
    # Camera after Render (Render resets it); free stream (from -x) on top
    view.CameraFocalPoint = [-1.25, 0.0, 0.0]
    view.CameraPosition = [-1.25, 0.0, 10.0]
    view.CameraViewUp = [-1.0, 0.0, 0.0]
    view.CameraParallelScale = 1.30
    SaveScreenshot(f"{run}/T_inferno.png", view, ImageResolution=[W, H])
    print("saved", f"{run}/T_inferno.png")
    Delete(reader)
    Delete(view)
