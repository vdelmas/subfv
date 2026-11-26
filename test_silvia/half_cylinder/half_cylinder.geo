// Half-cylinder flow domain used by the Euler half-cylinder cases.
// mesh_quad=1 creates quadrilaterals (hexahedra after extrusion);
// mesh_quad=0 creates triangles (prisms after extrusion).
DefineConstant[ mesh_quad = {1, Name "mesh_quad"} ];
Mesh.MshFileVersion = 4.1;

nrad = 30;
nang = 30;
dz = 1.e-3;
Point(1) = {-1, 0, 0, 1.0};

// Radial segment from the cylinder (r=1) to the outer radius (r=2.5).
If (mesh_quad == 1)
  Extrude {-1.5, 0, 0} { Point{1}; Layers{nrad}; Recombine; }
  Extrude {{0, 0, 1}, {0, 0, 0}, Pi/2} { Curve{1}; Layers{nang}; Recombine; }
  Extrude {{0, 0, 1}, {0, 0, 0}, -Pi/2} { Curve{1}; Layers{nang}; Recombine; }
Else
  Extrude {-1.5, 0, 0} { Point{1}; Layers{nrad}; }
  Extrude {{0, 0, 1}, {0, 0, 0}, Pi/2} { Curve{1}; Layers{nang}; }
  Extrude {{0, 0, 1}, {0, 0, 0}, -Pi/2} { Curve{1}; Layers{nang}; }
EndIf

// One thin layer in z; the triangular base mesh extrudes to prisms.
Extrude {0, 0, dz} { Surface{9}; Surface{5}; Layers{1}; Recombine; }

Physical Surface("in_surf", 54) = {22, 44};
Physical Surface("cyl_surf", 55) = {52, 30};
Physical Surface("out_surf", 56) = {26, 48};
Physical Volume("fluid") = {1, 2};
