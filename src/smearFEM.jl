module smearFEM

using LinearAlgebra

# Performance optimization: enable multi-threaded BLAS at module load time
BLAS.set_num_threads(Threads.nthreads())

"""
    AbstractMeshgrid

Supertype for all mesh containers. Every subtype carries `volume_element_shape::Symbol` and
`basis_order::Int` as two independent fields, never a combined "Q2"-style string.
"""
abstract type AbstractMeshgrid end

# abstract type model end
# Meshes.jl
export AbstractMeshgrid, MeshgridLine, MeshgridDisk, MeshgridSquare, MeshgridCuboid, MeshgridCylinder,
       MeshgridObserved
export LinearElasticity, lame_parameters, Stokes # models.jl
export AbstractGeometry, Cylinder, Cuboid, Disk, Square, Segment, ObservedCylinder, ndim # geometries.jl
export SqueezeFlow, shear_active # scenarios.jl
export EnvConditions, Conditions # types.jl

export meshgrid_cylinder, meshgrid_cuboid, meshgrid_square, meshgrid_disk, meshgrid_line # Meshes.jl
export reset_mesh!, update_initial_state! # Meshes.jl
# fem.jl
export gaussian_quadrature, basis_function, get_quadrature, BasisFunctionCache,
       get_volume_basis_functions, get_surface_basis_functions
export reset_model!, update_model! # models.jl
# fem/PostProcess.jl
export fit_curve, extract_borders, project_to, back_project, ∇π, get_height, project_to_camera_frame

export simulate # solver/elastic_squeeze.jl, solver/stokes_solver.jl
export project_contours, assemble_system_A, assemble_system_B, mesh_volume, mesh_quality # solver/stokes_solver.jl
export simulate_single_tstep_stokes, stokes_single_step_force, write_sim_data # solver/run_example.jl
export write_gt_data # solver/run_example.jl
export def_problem, set_model # solver/stokes_setup.jl
export AbstractProbe, FlatProbe, SphereProbe, EllipsoidProbe, RoundedBoxProbe, probe_level_set, probe_gradient,
       probe_hessian, probe_normal, indent_mesh!, contact_faces, ProbeContact # solver/probe.jl
export simulate_probe, simulate_probes # solver/probe_system.jl
export volume_update! # solver/volume_update.jl
export fit_model # optimization/smearOptimize.jl
export set_time_window, estimate_window, predict_window # optimization/window_estimation.jl
export ContourCost, ClosestPointCost, ChamferCost, GatedClosestPointCost, NormalSearchCost, contour_cost,
       match_points,
       closest_point # optimization/cost_functions.jl (closest_point: deprecated alias of contour_cost)

# io.jl
export rearrange, read_csv, sorted_csv_files, write_vtk, write_scene, write_point_series, write_csv,
       write_json, write_data, write_2d_data, read_h5, read_json, read_perception_data, get_time_windows,
       set_file, move_to_trash, write_stokes_scene
# io/perception_link.jl
export PerceptionGrid, PerceptionStep, PerceptionLink, read_perception_steps, open_perception_link,
       next_step!, close_link, sample_field
export zero_crossings # io/field_crossings.jl
export volume_correspondences # optimization/volume_correspondences.jl
export StickState # optimization/sticking.jl
export improve_slivers! # optimization/sliver_flips.jl
export retetrahedralize_interior! # optimization/gmsh_interior.jl
export mesh_from_field, observed_cylinder_meshes # fem/meshes/mesh_observed.jl
export contact_join_steps, contact_surface, write_contact_series # io/contact_output.jl
export plot_mesh, animate_fields, plate_frames, bottom_plate_frame, set_plot, set_subplot, set_plot_from_config # plotting.jl

export mat_nan_inf_check, write_time_log, dataframe_2_vec, get_c_mat, get_camera_matrix # utils.jl

# config.jl
export get_data_dir, get_mesh_dir, get_scratch_dir, resolve_data_path, resolve_mesh_path,
       create_output_dir, show_config

# analysis/pointcloud_metrics.jl
export hausdorff_distance_kdtree, directed_hausdorff_kdtree, chamfer_distance_kdtree,
       chamfer_sq_distance_kdtree, closest_point_distance_kdtree, compare_pt_clouds

include("fem/models.jl")
include("fem/fem.jl")
include("fem/meshes/Meshes.jl")
include("fem/meshes/mesh_faces.jl")   # after the mesh generators (_HEX_LOCAL_NODES), before io and solvers
include("fem/PostProcess.jl")
include("fem/types.jl")
include("fem/scenarios.jl")

include("io/plotting.jl")
include("io/io.jl")
include("io/gmsh_utils.jl")
include("io/perception_link.jl")
include("io/field_crossings.jl")
include("fem/meshes/mesh_observed.jl")   # after io/perception_link.jl: uses PerceptionGrid

include("solver/sparse_lu.jl")
include("solver/elastic_system.jl")
include("solver/elastic_squeeze.jl")
include("solver/volume_update.jl")
include("fem/geometries.jl")   # after io/perception_link.jl: ObservedCylinder holds a PerceptionGrid
include("solver/stokes_solver.jl")
include("solver/squeeze_system.jl")
include("solver/shape_sensitivity.jl")
include("solver/stokes_setup.jl")
include("solver/probe.jl")
include("solver/probe_system.jl")
include("io/contact_output.jl")   # after probe_system.jl: _contact_pool
include("solver/probe_sensitivity.jl")
include("solver/run_example.jl")

include("optimization/cost_functions.jl")
include("optimization/node_surface_matching.jl")
include("optimization/node_normals.jl")
include("optimization/smearOptimize.jl")
include("optimization/volume_correspondences.jl")
include("optimization/sticking.jl")
include("optimization/volume_fill.jl")
include("optimization/interior_remesh.jl")
include("optimization/curved_edges.jl")
include("optimization/sliver_flips.jl")
include("optimization/gmsh_interior.jl")
include("optimization/window_estimation.jl")

include("config.jl")
include("utils.jl")

include("analysis/pointcloud_metrics.jl")

# Automatically route package logging to stderr so progress output on stdout
# (sent via the package progress manager) isn't clobbered by Julia log lines.
# This runs when the module is loaded. If you prefer manual control, remove
# or comment out this call.
try
	setup_stderr_logger()
catch e
	@warn "Failed to configure logger: $(e.msg)"
end


end # module smearFEM
