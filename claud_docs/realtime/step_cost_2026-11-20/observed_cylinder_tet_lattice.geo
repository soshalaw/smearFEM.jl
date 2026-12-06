// [not decided] Squeeze-flow mesh of an observed specimen under a flat top plate: volume inside the closed
// surface from smearFEM's `observed_cylinder_meshes` (surface.msh: entity 1 = cap on the table,
// 2 … n_lat + 1 = the lateral surface's patches, n_lat + 2 = top face on the plate; shared nodes).
// Groups as the Gmsh cylinder templates.
elem_size = 3.0;
uniform_size = 0;   // [not decided] 1: size from elem_size only, as the template cylinders
n_lat = 1;   // patches of the lateral surface: > 1 when split at sharp edges ([not decided] feature_angle)
Merge "surface.msh";
CreateTopology;
CreateGeometry;
Surface Loop(1) = {1:n_lat + 2};
Volume(1) = {1};
Include "lattice.geo";
Physical Surface("Bottom") = {1};
Physical Surface("Lateral") = {2:n_lat + 1};
Physical Surface("Top") = {n_lat + 2};
// one group per lateral patch: an FE node on two or more of them is on a sharp edge ([not decided] conform)
For i In {1:n_lat}
  Physical Surface(Sprintf("Patch%g", i)) = {i + 1};
EndFor
Physical Volume("Volume") = {1};
Mesh.MeshSizeMax = elem_size;
Mesh.MeshSizeMin = elem_size / 4;
// on by default: sizes from the fine marching-cubes triangles, which refine the mesh past elem_size
// and stop it coarsening above ~8 mm
Mesh.MeshSizeExtendFromBoundary = 1 - uniform_size;
Mesh.MeshSizeFromPoints = 1 - uniform_size;
// mid-edge nodes on straight edges: curved onto the reparametrized surface they fold P2 tets
Mesh.SecondOrderLinear = 1;
