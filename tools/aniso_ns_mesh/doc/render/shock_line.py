# ligne de choc d it5 (Euler) en y=0 : iso p = (p_inf + p_max)/2 ; usage : pvpython shock_line.py <glob output it5> <out.vtp>
import sys, glob
from paraview.simple import *
rds = [XMLUnstructuredGridReader(FileName=[f], CellArrayStatus=['Pressure']) for f in sorted(glob.glob(sys.argv[1]))]
s = Slice(Input=MergeBlocks(Input=GroupDatasets(Input=rds))); s.SliceType.Origin = [0, 0, 0]; s.SliceType.Normal = [0, 1, 0]
p = CellDatatoPointData(Input=s); p.UpdatePipeline(); pm = p.PointData['Pressure'].GetRange()[1]
c = Contour(Input=p); c.ContourBy = ['POINTS', 'Pressure']; c.Isosurfaces = [0.5 * (10.234 + pm)]
SaveData(sys.argv[2], proxy=c); print('ok iso p =', 0.5 * (10.234 + pm))
