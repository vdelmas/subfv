import sys
from paraview.simple import *
r = XMLUnstructuredGridReader(FileName=[sys.argv[1]]); s = Slice(Input=r); s.SliceType.Origin = [0, 0, 0]; s.SliceType.Normal = [0, 1, 0]; s.Triangulatetheslice = 0
c = Clip(Input=s); c.ClipType = 'Box'; c.ClipType.Position = [-1.5, -1, -0.5]; c.ClipType.Length = [3.0, 2, 3.0]; c.Invert = 1; c.Crinkleclip = 0
SaveData(sys.argv[2], proxy=c)
