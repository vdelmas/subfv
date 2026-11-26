// Unit cube [0,1]^3 in hexahedra (n x n x n); n from the command line:
//   gmsh -3 cube_hex.geo -setnumber n 10 -o cube_hex.msh
DefineConstant[ n = {10, Name "n"} ];

Point(1) = {0, 0, 0};
l[] = Extrude {1, 0, 0} { Point{1}; Layers{n}; };
s[] = Extrude {0, 1, 0} { Line{l[1]}; Layers{n}; Recombine; };
v[] = Extrude {0, 0, 1} { Surface{s[1]}; Layers{n}; Recombine; };

eps = 1e-6;
Physical Surface("xmin") = Surface In BoundingBox{-eps, -eps, -eps, eps, 1+eps, 1+eps};
Physical Surface("xmax") = Surface In BoundingBox{1-eps, -eps, -eps, 1+eps, 1+eps, 1+eps};
Physical Surface("ymin") = Surface In BoundingBox{-eps, -eps, -eps, 1+eps, eps, 1+eps};
Physical Surface("ymax") = Surface In BoundingBox{-eps, 1-eps, -eps, 1+eps, 1+eps, 1+eps};
Physical Surface("zmin") = Surface In BoundingBox{-eps, -eps, -eps, 1+eps, 1+eps, eps};
Physical Surface("zmax") = Surface In BoundingBox{-eps, -eps, 1-eps, 1+eps, 1+eps, 1+eps};
Physical Volume("fluid") = {v[1]};
