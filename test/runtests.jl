using smearFEM
using Test
using Aqua

@testset "smearFEM.jl" begin
    include("qa.jl")
    include("fem_test.jl")
    include("mesh_templates_test.jl")
    # also the guard against the simplex quadrature weights drifting out of step with the
    # master element `_basis_tet`/`_basis_tri` assume, which silently stiffens every Tet solve
    include("linear_elasticity_test.jl")
    include("mesh_observed_test.jl")
    include("squeeze_system_test.jl")
    include("probe_test.jl")
    include("probe_stress_test.jl")
    include("probe_fingers_test.jl")
    include("gripper_letters_test.jl")
    include("stokes_test.jl")
    include("field_crossings_test.jl")
    include("cost_functions_test.jl")
    include("stokes_optimization_test.jl")
    include("tikhonov_test.jl")
    include("fit_model_3d_test.jl")
    include("volume_correspondences_test.jl")
    include("node_normals_test.jl")
    include("node_surface_matching_test.jl")
    include("volume_fill_test.jl")
    include("write_scene_test.jl")
    include("move_to_trash_test.jl")
    include("sliver_flips_test.jl")
    include("gmsh_interior_test.jl")
    include("interior_stiffening_test.jl")
end
