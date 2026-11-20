# Accuracy gate for the step-cost work: the Carreau/5 conformed squeeze (no lattice).
#   julia --project=. --threads=auto accuracy_check.jl record <file>   store model, scene and outputs
#   julia --project=. --threads=auto accuracy_check.jl compare <file>  rerun on the stored model, exit 1 if too far
# The model is stored too: Gmsh output can change with the folder, and a different mesh would hide real changes.
using smearFEM, JSON, HDF5, LinearAlgebra, Serialization, Printf

const FIELD = "/home/soshala/SMEAR-PhD/smear-modules/smearPerception/output/mesh_init/carreau5_drop_nocut_d0.5.h5"
const SIM_DIR = "/home/soshala/SMEAR-PhD/SMEAR-DataFiles/_keep_carreau5/ground_truth/sim_data/Carreau/5/data"
const ELEM = 6.667
const GT_H_END = parse(Float64, last(readlines(joinpath(SIM_DIR, "h.csv"))))

# bars: worst relative difference allowed
const TOL_POSITIONS = 1e-8
const TOL_SENSITIVITIES = 1e-6
const TOL_PLATE = 1e-8

# as `squeeze_model(conform=true, lattice=false)` in timing.jl, with the repo's ObservedCylinder
function squeeze_model()
    sp = JSON.parsefile(joinpath(SIM_DIR, "sim_params.json"))
    data = read_perception_steps(FIELD)
    table_z = h5open(f -> 1e3 * read(attributes(f)["table_z"]), FIELD)
    geom = ObservedCylinder(data.steps[1].phi, data.grid, table_z, mktempdir(), false, false, true,
                            data.steps[1].free)
    model = set_model(geom, ELEM, Float64.(sp["η"]), :Tet, 2, 3, :Tet, 1, 1, :Tet, 2)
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
    return model, scene
end

run_simulation(model, scene) = simulate(model, scene, Conditions(); sensitivities=true)

h_end(model, out) = model.mesh_x.h + sum(out[1])

# norm(x - y) / norm(y); the initial sensitivities are exactly zero, so there the difference itself counts
relative_difference(x, y) = iszero(norm(y)) ? norm(x - y) : norm(x - y) / norm(y)

# worst over time steps
worst_relative_difference(a, b) = maximum(relative_difference(x, y) for (x, y) in zip(a, b))

function record(file)
    model, scene = squeeze_model()
    stored_model = deepcopy(model)   # before simulate changes the mesh
    t = @elapsed out = run_simulation(model, scene)
    serialize(file, (; model=stored_model, scene, out))
    @printf("recorded %s: %d P2 nodes, h(end) %.6f mm, GT %.6f mm, h(end) - GT %+.3f mm, run %.1f s\n",
            file, model.mesh_u.nNodes, h_end(model, out), GT_H_END, h_end(model, out) - GT_H_END, t)
end

function compare(file)
    ref = deserialize(file)
    out = run_simulation(ref.model, ref.scene)
    # zip would silently compare only the common prefix
    sizes_match = length(out) == length(ref.out) && length(out[4]) == length(ref.out[4]) &&
                  length(out[7]) == length(ref.out[7])
    if !sizes_match
        println("FAILED: output lengths differ from the reference (outputs $(length(out)) vs $(length(ref.out)), ",
                "positions $(length(out[4])) vs $(length(ref.out[4])), sensitivities $(length(out[7])) vs $(length(ref.out[7])))")
        exit(1)
    end
    d_pos = worst_relative_difference(out[4], ref.out[4])
    d_sens = worst_relative_difference(out[7], ref.out[7])
    d_plate = relative_difference(out[1], ref.out[1])
    h_new, h_ref = h_end(ref.model, out), h_end(ref.model, ref.out)
    @printf("worst relative difference: positions %.3e (bar %.0e), sensitivities %.3e (bar %.0e), plate displacement %.3e (bar %.0e)\n",
            d_pos, TOL_POSITIONS, d_sens, TOL_SENSITIVITIES, d_plate, TOL_PLATE)
    @printf("h(end) - GT: new %+.6f mm, reference %+.6f mm\n", h_new - GT_H_END, h_ref - GT_H_END)
    failed = String[]
    !(d_pos <= TOL_POSITIONS) && push!(failed, "positions")
    !(d_sens <= TOL_SENSITIVITIES) && push!(failed, "sensitivities")
    !(d_plate <= TOL_PLATE) && push!(failed, "plate displacement")
    if !isempty(failed)
        println("FAILED: ", join(failed, ", "))
        exit(1)
    end
    println("OK")
end

mode, file = ARGS
mode == "record" ? record(file) : mode == "compare" ? compare(file) : error("mode must be record or compare")
