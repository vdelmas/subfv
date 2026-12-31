// 2D channel with an island, exported as a cell_dim = 2 CGNS (gmsh -2 -format cgns)
lc = 0.05;
If (!Exists(quad))
  quad = 0;
EndIf
Point(1) = {0, 0, 0, lc}; Point(2) = {2, 0, 0, lc}; Point(3) = {2, 1, 0, lc}; Point(4) = {0, 1, 0, lc};
Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
Point(5) = {1.2, 0.5, 0, lc/2};
Point(6) = {1.35, 0.5, 0, lc/2}; Point(7) = {1.2, 0.65, 0, lc/2};
Point(8) = {1.05, 0.5, 0, lc/2}; Point(9) = {1.2, 0.35, 0, lc/2};
Circle(5) = {6, 5, 7}; Circle(6) = {7, 5, 8}; Circle(7) = {8, 5, 9}; Circle(8) = {9, 5, 6};
Curve Loop(1) = {1, 2, 3, 4}; Curve Loop(2) = {5, 6, 7, 8};
Plane Surface(1) = {1, 2};
If (quad)
  Recombine Surface {1};
EndIf
Physical Curve("wall") = {1, 3};
Physical Curve("inlet") = {4};
Physical Curve("outlet") = {2};
Physical Curve("island") = {5, 6, 7, 8};
Physical Surface("fluid") = {1};
