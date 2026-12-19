// volume tetra + pyramides (Delaunay)  entre la peau (surface 2, fixe) et la sphere (surface 1) d un msh discret
DefineConstant[ SURF = "top_surf.msh" ];
DefineConstant[ HW = 0.02 ];
DefineConstant[ GRAD = 0.15 ];
Merge StrCat(SURF);
Surface Loop(1) = {1, 2};
Volume(1) = {1};
Physical Volume("fluid") = {1};
Field[1] = Distance;
Field[1].SurfacesList = {2};
Field[2] = MathEval;
Field[2].F = Sprintf("%g + %g*F1", HW, GRAD);
Background Field = 2;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeMax = 3.0;
Mesh.Algorithm3D = 10;
Mesh.Optimize = 1;
Mesh.MshFileVersion = 4.1;
