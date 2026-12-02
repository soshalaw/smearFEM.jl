# Writes the files write_scene wrote for two_steps() before it took point/cell fields and a series name
# (commit 9bbf4f8): the reference of the byte-for-byte test in test/write_scene_test.jl. Run on that commit;
# <out_dir>/vtkFiles/ was copied to reference/ (a folder named vtkFiles is gitignored).
# usage: julia --project=<repo> make_fixture.jl <out_dir>
using smearFEM
include(joinpath(@__DIR__, "two_tets.jl"))
nodes, IEN, p = two_steps()
write_scene(ARGS[1], nodes, IEN, 3, p; element_shape=:Tet, basis_order=2)
