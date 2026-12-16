// Spherical shell for the probe test (test/probe_test.jl, "immersed sphere"): a sphere of radius a
// (the probe, group Top) inside a fixed sphere of radius b (group Bottom); element size h_in at the
// inner sphere, growing linearly to h_out at the outer one.
SetFactory("OpenCASCADE");
a = 5.0;
b = 25.0;
h_in = 1.0;
h_out = 5.0;
Sphere(1) = {0, 0, 0, b};
Sphere(2) = {0, 0, 0, a};
BooleanDifference(3) = { Volume{1}; Delete; }{ Volume{2}; Delete; };
inner() = Surface In BoundingBox{-1.01 * a, -1.01 * a, -1.01 * a, 1.01 * a, 1.01 * a, 1.01 * a};
outer() = Boundary{ Volume{3}; };
outer() -= inner();
Physical Surface("Top") = {inner()};
Physical Surface("Bottom") = {outer()};
Physical Volume("Volume") = {3};
Field[1] = Distance;
Field[1].SurfacesList = {inner()};
Field[1].Sampling = 200;
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = h_in;
Field[2].SizeMax = h_out;
Field[2].DistMin = 0;
Field[2].DistMax = b - a;
Background Field = 2;
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;
Mesh.SecondOrderLinear = 0;
