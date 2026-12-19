// ARD (profil du script Salome ARD2_nobl_study.py) dans une sphere R = 8 m, tetraedres purs.
// Nez en x = 0, axe vers -x, incidence 20 deg (rotation autour de y) ; ecoulement selon -x.
// A priori : gmsh -3 ard_sphere_tet.geo -o maillage/it0/ard_tet.msh
// Adapte   : gmsh -3 ard_sphere_tet.geo -setstring POS <fichier .pos> -o ...
DefineConstant[ POS = "" ];
DefineConstant[ HW = 0.02 ];    // a priori : taille a la paroi (m)
DefineConstant[ GRAD = 0.15 ];  // a priori : croissance avec la distance
SetFactory("OpenCASCADE");

// profil (x, r) dans le plan y = 0
Point(1) = {0, 0, 0};
Point(2) = {3.36, 0, 0};                                        // centre de la calotte
Point(3) = {0.2679219484395623, 0, 1.31478261437327};
Point(4) = {0.3967585316076586, 0, 1.26};                       // centre de l epaule (R 0.14)
Point(5) = {0.4730079955760281, 0, 1.377413880118733};
Point(6) = {1.580192278067245, 0, 0.6584};
Point(7) = {1.580192278067245, 0, 0.507584};
Point(8) = {1.925426669462999, 0, 0.434202164794676};
Point(9) = {2.040192278067245, 0, 0.3596725071291451};
Point(10) = {2.040192278067245, 0, 0};
Circle(1) = {1, 2, 3};
Circle(2) = {3, 4, 5};
Line(3) = {5, 6};
Line(4) = {6, 7};
Line(5) = {7, 8};
Line(6) = {8, 9};
Line(7) = {9, 10};
Line(8) = {10, 1};
Curve Loop(1) = {1:8};
Plane Surface(1) = {1};
body() = Extrude{ {1, 0, 0}, {0, 0, 0}, 2*Pi }{ Surface{1}; };
Recursive Delete{ Surface{1}; }
Rotate{ {0, 0, 1}, {0, 0, 0}, Pi }{ Volume{body(1)}; }
Rotate{ {0, 1, 0}, {0, 0, 0}, 20*Pi/180 }{ Volume{body(1)}; }

R = 8;
Sphere(1000) = {-0.96, 0, 0.35, R};
BooleanDifference{ Volume{1000}; Delete; }{ Volume{body(1)}; Delete; }

all_s() = Surface{:};
wall_s() = Surface In BoundingBox{-3, -2, -2, 1, 2, 2.5};
side_s() = all_s();
side_s() -= wall_s();
Physical Volume("fluid") = {Volume{:}};
Physical Surface("side_surf") = {side_s()};
Physical Surface("wall_surf") = {wall_s()};

If (StrLen(POS) == 0)
  Field[1] = Distance;
  Field[1].SurfacesList = {wall_s()};
  Field[1].Sampling = 40;
  Field[2] = MathEval;
  Field[2].F = Sprintf("%g + %g*F1", HW, GRAD);
Else
  Merge StrCat(POS);
  Field[2] = PostView;
  Field[2].ViewIndex = 0;
EndIf
Background Field = 2;

Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromCurvature = 24;   // epaule R 0.14 : >= 24 elements par tour
Mesh.MeshSizeMax = 3.0;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 10;   // HXT
Mesh.Optimize = 1;
Mesh.MshFileVersion = 4.1;
