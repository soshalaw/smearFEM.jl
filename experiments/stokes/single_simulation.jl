using smearFEM
using Dates
using Plots, Plots.PlotMeasures
using LaTeXStrings
using StatsPlots
using JSON
using HDF5: h5open, attributes


"""
    const_vel(r, h, element_shape_u, basis_order_u, nDof_u, element_shape_p, basis_order_p, nDof_p, element_shape_x, basis_order_x, ne, camera_matrix, obj_pose, z_angle_list)

Run one force-controlled squeeze of a cylinder at constant viscosity and write the simulation
data, rendered from every angle in `z_angle_list`.

# Arguments
- `r::Float64`, `h::Float64`: Cylinder radius and height, in mm.
- `element_shape_u`, `basis_order_u`, `nDof_u`: Velocity mesh.
- `element_shape_p`, `basis_order_p`, `nDof_p`: Pressure mesh.
- `element_shape_x`, `basis_order_x`: Geometry mesh.
- `ne::Int`: Element size passed to the mesher.
- `camera_matrix::AbstractMatrix{Float64}`: Camera intrinsics.
- `obj_pose::Vector{Float64}`: Camera position relative to the object.
- `z_angle_list::Vector{Float64}`: Viewing angles to render, in degrees.
- `β::Float64`, `F_ext::Float64`: Slip coefficient and squeezing force (kg·mm/s²).
- `sim_time::Float64`, `t_steps::Float64`: Duration and time step, in s.
- `filepath`: Output directory; default `sim_experiments/single_simulation/.../test_sim`.

# Returns
- `nothing`: Results are written to `filepath`.
"""
function const_vel(r::Float64, h::Float64,
                    element_shape_u::Symbol, basis_order_u::Int, nDof_u::Int,
                    element_shape_p::Symbol, basis_order_p::Int, nDof_p::Int,
                    element_shape_x::Symbol, basis_order_x::Int, ne::Int,
                    camera_matrix::AbstractMatrix{Float64}, obj_pose::Vector{Float64}, z_angle_list::Vector{Float64};
                    β::Float64=100.0, F_ext::Float64=9518.61, sim_time::Float64=5.0, t_steps::Float64=2.5e-3,
                    filepath::String=resolve_data_path("sim_experiments/single_simulation/FEM/Stokes/force/constant/test_sim"))

    control::String = "force"
    viscosity_type::String = "constant"
    β_gt = β
    η_gt = 100.0
    F::Vector{Float64} = -F_ext * ones(Float64, round(Int, sim_time / t_steps))

    steps = round(Int, sim_time/t_steps)  

    model, scene = def_problem(Cylinder(r, h), ne, η_gt,
                               element_shape_u, basis_order_u, nDof_u,
                               element_shape_p, basis_order_p, nDof_p,
                               element_shape_x, basis_order_x,
                               β_gt, F, control, viscosity_type, sim_time, t_steps)

    write_sim_data(model, scene, camera_matrix, obj_pose, z_angle_list, filepath)
end

# Paper 1's six slip cases (4TU ground truth): β and the force that gives each the same squeeze.
const PAPER1_SLIP = [(β=0.01, F=8341.05), (β=10.0, F=9126.09), (β=50.0, F=9371.415),
                     (β=100.0, F=9518.61), (β=500.0, F=9714.87), (β=1000.0, F=9813.0)]

"""
    paper1_slip(; element_shape=:Tet, nz=6, sim_time=20.0, t_steps=0.1, cases=PAPER1_SLIP)

Plate runs (`simulate`, contact on the top faces) of paper 1's slip cases on the r 25 × h 40
cylinder, η = 100, constant viscosity, one folder per β under
`sim_experiments/single_simulation/FEM/Stokes/force/constant/paper1_slip/<shape>2_nz<nz>/simtime_<T>/`.

# Arguments
- `element_shape::Symbol`, `nz::Int`: Gmsh mesh (P2/P1) and its element count along the height.
- `sim_time::Float64`, `t_steps::Float64`: Duration and time step, in s.
- `cases`: (β, F) pairs.

# Returns
- `String`: The folder holding the `beta_<β>` runs.
"""
function paper1_slip(; element_shape::Symbol=:Tet, nz::Int=6, sim_time::Float64=20.0, t_steps::Float64=0.1,
                     cases=PAPER1_SLIP)
    root = resolve_data_path("sim_experiments/single_simulation/FEM/Stokes/force/constant/paper1_slip/" *
                             "$(element_shape)2_nz$nz/simtime_$sim_time")
    for c in cases
        @info "Paper-1 slip case β = $(c.β), F = $(c.F)"
        const_vel(25.0, 40.0, element_shape, 2, 3, element_shape, 1, 1, element_shape, 2, nz,
                  get_camera_matrix(), [150.0, 0.0, 20.0], [0.0];
                  β=c.β, F_ext=c.F, sim_time, t_steps, filepath=joinpath(root, "beta_$(c.β)"))
    end
    return root
end

"""
    const_vel(lx, ly, lz, element_shape_u, basis_order_u, nDof_u, element_shape_p, basis_order_p, nDof_p, element_shape_x, basis_order_x, ne, camera_matrix, obj_pose, z_angle_list; edge_radius=nothing)

Cuboid counterpart of the cylinder method, run at bulk viscosity rather than constant. Writes
to the same output directory, so whichever method runs last wins.

# Arguments
- `lx::Float64`, `ly::Float64`, `lz::Float64`: Box dimensions, in mm; compression is along `lz`.
- `edge_radius::Union{Float64,Nothing}`: Fillet radius on the vertical edges, `nothing` if sharp.
- All other arguments: as the cylinder method.

# Returns
- `nothing`: Results are written under `sim_experiments/single_simulation/`.
"""
function const_vel(lx::Float64, ly::Float64, lz::Float64,
                    element_shape_u::Symbol, basis_order_u::Int, nDof_u::Int,
                    element_shape_p::Symbol, basis_order_p::Int, nDof_p::Int,
                    element_shape_x::Symbol, basis_order_x::Int, ne::Int,
                    camera_matrix::AbstractMatrix{Float64}, obj_pose::Vector{Float64}, z_angle_list::Vector{Float64};
                    edge_radius::Union{Float64,Nothing}=nothing)

    control::String = "force"
    viscosity_type::String = "bulk_viscosity"
    sim_time::Float64 = 10.0
    t_steps::Float64 = 100.0
    β_gt = 100.0
    η_gt = 100.0
    F_ext = 9518.61
    F::Vector{Float64} = -F_ext * ones(Float64, round(Int, sim_time / t_steps))

    model, scene = def_problem(Cuboid(lx, ly, lz, edge_radius), ne, η_gt,
                               element_shape_u, basis_order_u, nDof_u,
                               element_shape_p, basis_order_p, nDof_p,
                               element_shape_x, basis_order_x,
                               β_gt, F, control, viscosity_type, sim_time, t_steps)

    filepath = resolve_data_path("sim_experiments/single_simulation/FEM/Stokes/$control/$viscosity_type/test_sim")
    write_sim_data(model, scene, camera_matrix, obj_pose, z_angle_list, filepath)
end

"""
    observed(field_h5, elem_size, sim_dir, camera_matrix, obj_pose, z_angle_list; conform=false)

[not decided] A synthetic squeeze run (force control, bulk viscosity: η(t), β, the force and the
time grid of `sim_dir/sim_params.json`, e.g. Carreau/5) on the mesh built from perception's fused
field at t = 0 (`ObservedCylinder`, step 0 of a `reconstruct_bag.py --save-field` file). The mesh
is centred on its axis first, since the camera looks at (0, 0, h/2).

# Arguments
- `field_h5::String`: Perception's field file.
- `elem_size::Float64`: Target element size, in mm.
- `sim_dir::String`: The run's sim data dir.
- `camera_matrix`, `obj_pose`, `z_angle_list`: As the cylinder method.
- `conform::Bool`: [not decided] Boundary nodes on the observations, sharp edges included
  (`observed_cylinder_meshes`); the results folder gets `_conform`.

# Returns
- `nothing`: Results are written under `sim_experiments/single_simulation/`.
"""
function observed(field_h5::String, elem_size::Float64, sim_dir::String,
                  camera_matrix::AbstractMatrix{Float64}, obj_pose::Vector{Float64},
                  z_angle_list::Vector{Float64}; conform::Bool=false)
    sp = JSON.parsefile(joinpath(sim_dir, "sim_params.json"))
    data = read_perception_steps(field_h5)
    table_z = h5open(f -> 1e3 * read(attributes(f)["table_z"]), field_h5)   # m -> mm
    geom = ObservedCylinder(data.steps[1].phi, data.grid, table_z, mktempdir(), false, false, conform,
                            data.steps[1].free)
    model = set_model(geom, elem_size, Float64.(sp["η"]), :Tet, 2, 3, :Tet, 1, 1, :Tet, 2)
    X = model.mesh_x.NodeList
    centre = [(minimum(X[k, :]) + maximum(X[k, :])) / 2 for k in 1:2]
    for mesh in (model.mesh_x, model.mesh_u, model.mesh_p)
        mesh.NodeList[1:2, :] .-= centre
        update_initial_state!(mesh, mesh.NodeList)
    end
    q_tp, q_side, q_btm, C_uc = smearFEM.set_boundary_cond(model)
    scene = SqueezeFlow([Float64(sp["β"][1])], [q_tp, q_btm, q_side], C_uc, "force",
                        Float64(sp["simulation_time"]), Float64(sp["time_steps"]), "bulk_viscosity",
                        Float64.(sp["cParam"]))

    label = "observed_$(splitext(basename(field_h5))[1])_e$(elem_size)$(conform ? "_conform" : "")"
    filepath = resolve_data_path("sim_experiments/single_simulation/FEM/Stokes/force/bulk_viscosity/$label")
    write_sim_data(model, scene, camera_matrix, obj_pose, z_angle_list, filepath)
end

"""
    main()

Run the single-simulation example — currently the cuboid case; the cylinder call is kept
commented beneath it.
"""
function main()
    element_shape_x::Symbol = :Hex
    basis_order_x::Int = 2
    element_shape_u::Symbol = :Hex
    basis_order_u::Int = 2
    element_shape_p::Symbol = :Hex
    basis_order_p::Int = 1
    nDof_p::Int = 1
    nDof_u::Int = 3
    ne::Int = 6

    r::Float64 = 25.0  # radius of the cylinder in mm
    h::Float64 = 40.0  # height of the cylinder in mm

    camera_matrix = get_camera_matrix()
    obj_pose = [150.0, 0.0, 20.0]
    z_angle_list = [0.0, 30.0, 60.0]

    lx::Float64 = 50.0
    ly::Float64 = 50.0
    lz::Float64 = 40.0
    edge_radius::Float64 = 3.0

    # const_vel(lx, ly, lz, element_shape_u, basis_order_u, nDof_u, element_shape_p, basis_order_p,
    #           nDof_p, element_shape_x, basis_order_x, ne, camera_matrix, obj_pose, z_angle_list;
    #           edge_radius=edge_radius)

    const_vel(r, h, element_shape_u, basis_order_u, nDof_u, element_shape_p, basis_order_p,
              nDof_p, element_shape_x, basis_order_x, ne, camera_matrix, obj_pose, z_angle_list)
end

# `julia ... single_simulation.jl` runs `main`;
# `julia ... single_simulation.jl observed <field.h5> <elem_size mm> <sim data dir> [conform]` runs `observed`;
# `julia ... single_simulation.jl paper1_slip [sim_time s]` runs `paper1_slip`.
if abspath(PROGRAM_FILE) == @__FILE__
    if get(ARGS, 1, "") == "paper1_slip"
        paper1_slip(; sim_time=parse(Float64, get(ARGS, 2, "20.0")))
    elseif get(ARGS, 1, "") == "observed"
        observed(ARGS[2], parse(Float64, ARGS[3]), ARGS[4], get_camera_matrix(), [150.0, 0.0, 20.0], [0.0];
                 conform=get(ARGS, 5, "") == "conform")
    else
        main()
    end
end
