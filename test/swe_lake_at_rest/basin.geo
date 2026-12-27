// 2D basin whose node z is a bathymetry (ruled surface, z bilinear, warped)
lc = 0.05;
Point(1) = {0, 0, 0.0, lc}; Point(2) = {2, 0, 0.6, lc}; Point(3) = {2, 1, 0.2, lc}; Point(4) = {0, 1, -0.3, lc};
Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Surface(1) = {1};
Physical Curve("wall") = {1, 2, 3, 4};
Physical Surface("water") = {1};
