// 50 m x 1 m channel for 1D Riemann problems, native 2D (gmsh -2 -format cgns)
If (!Exists(quad))
  quad = 1;
EndIf
If (!Exists(nx))
  nx = 500;
EndIf
Point(1) = {0, 0, 0, 1.0};
If (quad)
  Extrude {50, 0, 0} { Point{1}; Layers{nx}; Recombine; }
  Extrude {0, 1, 0} { Curve{1}; Layers{nx/100}; Recombine; }
Else
  Extrude {50, 0, 0} { Point{1}; Layers{nx}; }
  Extrude {0, 1, 0} { Curve{1}; Layers{nx/100}; }
EndIf
left() = Curve In BoundingBox{-1e-6, -1, -1, 1e-6, 2, 1};
right() = Curve In BoundingBox{50 - 1e-6, -1, -1, 50 + 1e-6, 2, 1};
Physical Curve("left") = left();
Physical Curve("right") = right();
Physical Curve("wall") = {1, 2};
Physical Surface("water") = {5};
