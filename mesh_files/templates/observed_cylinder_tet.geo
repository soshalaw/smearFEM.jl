// [not decided] Squeeze-flow mesh of an observed specimen under a flat top plate: volume inside the closed
// surface from smearFEM's `observed_cylinder_meshes` (surface.msh: entity 1 = cap on the table,
// 2 = lateral surface, 3 = top face on the plate; shared nodes). Groups as the Gmsh cylinder templates.
elem_size = 3.0;
uniform_size = 0;   // [not decided] 1: size from elem_size only, as the template cylinders
Merge "surface.msh";
CreateTopology;
CreateGeometry;
Surface Loop(1) = {1, 2, 3};
Volume(1) = {1};
Physical Surface("Bottom") = {1};
Physical Surface("Lateral") = {2};
Physical Surface("Top") = {3};
Physical Volume("Volume") = {1};
Mesh.MeshSizeMax = elem_size;
Mesh.MeshSizeMin = elem_size / 4;
// on by default: sizes from the fine marching-cubes triangles, which refine the mesh past elem_size
// and stop it coarsening above ~8 mm
Mesh.MeshSizeExtendFromBoundary = 1 - uniform_size;
Mesh.MeshSizeFromPoints = 1 - uniform_size;
// mid-edge nodes on straight edges: curved onto the reparametrized surface they fold P2 tets
Mesh.SecondOrderLinear = 1;
