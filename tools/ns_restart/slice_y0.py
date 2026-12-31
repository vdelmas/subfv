# pvpython slice_y0.py <run> <k> <sortie.vtu> : coupe y=0 (p, T, Mach) d'une sortie multi-rangs
import sys, glob
from paraview.simple import *
R, K, OUT = sys.argv[1:4]
fs = glob.glob('%s/*_output_%s.vtu' % (R, K)); print(len(fs), 'fichiers', flush=True)
rds = [XMLUnstructuredGridReader(FileName=f, CellArrayStatus=['Pressure', 'Temperature', 'Mach']) for f in fs]
m = MergeBlocks(Input=GroupDatasets(Input=rds))
sl = Slice(Input=m); sl.SliceType = 'Plane'; sl.SliceType.Origin = [0, 0, 0]; sl.SliceType.Normal = [0, 1, 0]; sl.Triangulatetheslice = 0
SaveData(OUT, proxy=MergeBlocks(Input=sl), CellDataArrays=['Pressure', 'Temperature', 'Mach'])
print('ok', OUT, flush=True)
