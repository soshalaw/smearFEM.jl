# 50 Hz check with the lattice on the Carreau/5 squeeze (scratch; the repo is not edited).
# observed_cylinder_meshes has no lattice yet: this session loads a copy of it with the lattice added
# (as mesh_from_field does it) and a copy of its template with `Include "lattice.geo"`.
# Per-step time: a stamp in _quality_summary, which simulate calls once before the loop and once per step.
using smearFEM, JSON, HDF5, Statistics, Printf

const HERE = @__DIR__
const FIELD = "/home/soshala/SMEAR-PhD/smear-modules/smearPerception/output/mesh_init/carreau5_drop_nocut_d0.5.h5"
const SIM_DIR = "/home/soshala/SMEAR-PhD/SMEAR-DataFiles/_keep_carreau5/ground_truth/sim_data/Carreau/5/data"
const ELEM = 6.667
const GT_H_END = parse(Float64, last(readlines(joinpath(SIM_DIR, "h.csv"))))

replace_once(s, p) = (count(p.first, s) == 1 || error("not exactly one: $(p.first)"); replace(s, p))

# the cylinder template with the lattice include, as observed_tet.geo
repo = pkgdir(smearFEM)
geo = read(joinpath(repo, "mesh_files/templates/observed_cylinder_tet.geo"), String)
template = joinpath(HERE, "observed_cylinder_tet_lattice.geo")
write(template, replace_once(geo, "Volume(1) = {1};" => "Volume(1) = {1};\nInclude \"lattice.geo\";"))

# observed_cylinder_meshes with the lattice, from the repo's current source
src = read(joinpath(repo, "src/fem/meshes/mesh_observed.jl"), String)
first_ = findfirst("function observed_cylinder_meshes(", src).start
last_ = findnext("\nend\n", src, first_).stop
f = src[first_:last_]
f = replace_once(f, "free::Union{Nothing,AbstractArray{<:Integer,3}}=nothing)" =>
                    "free::Union{Nothing,AbstractArray{<:Integer,3}}=nothing, lattice::Bool=LATTICE[])")
f = replace_once(f, "uniform_size |= conform\n" => "uniform_size |= conform | lattice\n")
f = replace_once(f, "_write_surface_msh(joinpath(out_dir, \"surface.msh\"), V, T, entity_of)\n" =>
    "_write_surface_msh(joinpath(out_dir, \"surface.msh\"), V, T, entity_of)\n" *
    "    _write_lattice_geo(joinpath(out_dir, \"lattice.geo\"), lattice ? _lattice_points(field, coords, V, T, elem_size) : zeros(3, 0))\n")
f = replace_once(f, "_template_path(\"observed_cylinder_tet.geo\")" => repr(template))
Core.eval(smearFEM, :(const LATTICE = Ref(false)))
Core.eval(smearFEM, :(const STAMPS = UInt64[]))
Core.eval(smearFEM, Meta.parse(f))
Core.eval(smearFEM, :(_quality_summary(q) = (push!(STAMPS, time_ns());
    (min_mean_ratio=minimum(q.mean_ratio), median_mean_ratio=median(q.mean_ratio),
     min_scaled_jacobian=minimum(q.scaled_jacobian)))))

# the driver's `observed` (single_simulation.jl) up to the scene, without write_sim_data
function squeeze_model(; conform, lattice)
    smearFEM.LATTICE[] = lattice
    sp = JSON.parsefile(joinpath(SIM_DIR, "sim_params.json"))
    data = read_perception_steps(FIELD)
    table_z = h5open(f -> 1e3 * read(attributes(f)["table_z"]), FIELD)
    geom = ObservedCylinder(data.steps[1].phi, data.grid, table_z, mktempdir(), false, false, conform,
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

function timed_run(model, scene)
    empty!(smearFEM.STAMPS)
    GC.gc()
    stats = @timed simulate(model, scene, Conditions(); sensitivities=false)
    ms = diff(Float64.(smearFEM.STAMPS)) / 1e6
    output, quality = stats.value[1], stats.value[9]
    # output: the plate's displacement per step
    return (; ms, gc=stats.gctime, h_end=model.mesh_x.h + sum(output), worst=minimum(q.min_mean_ratio for q in quality))
end

using Pardiso, LinearAlgebra, SparseArrays
med(f; n=40) = (f(); median([@elapsed(f()) for _ in 1:n]) * 1e3)
model, scene = squeeze_model(; conform=true, lattice=false)
simulate(model, scene, Conditions(); sensitivities=true)
sys = smearFEM._cached_squeeze_system(model, scene)
cache = smearFEM.StokesBasisCache(model)
n = size(sys.K, 1)
b, c, x, y, r = randn(n), randn(n), zeros(n), zeros(n), zeros(n)
f = sys.lu
@printf("threads %d, MKL threads %d | n %d, nnz(K) %d, Pardiso factor nnz %d, Gauss points %d\n", Threads.nthreads(),
        Pardiso.get_nprocs_mkl(), n, nnz(sys.K), get_iparm(f.ps, 18), length(cache.bf_volume[7]))
B2, X2 = hcat(b, c), zeros(n, 2)
pair2() = (copyto!(view(X2, :, 1), b); set_phase!(f.ps, Pardiso.SOLVE_ITERATIVE_REFINE); pardiso(f.ps, X2, f.A, B2))
for (name, g) in (("factorize", () -> smearFEM._factorize!(f, sys.K)),
                  ("solve, 1 rhs", () -> smearFEM._solve!(x, f, b)),
                  ("solve pair (2 calls)", () -> smearFEM._solve_pair!(x, y, f, b, c)),
                  ("solve, 2 rhs in 1 call", pair2),
                  ("residual K'x", () -> smearFEM._residual!(r, sys.K, b, x)),
                  ("dKdβ * z", () -> mul!(r, sys.dKdβ, x, -1.0, 0.0)),
                  ("assemble", () -> smearFEM._assemble_squeeze_system!(sys, model, cache, 66.5, 10.0)),
                  ("mesh_volume", () -> mesh_volume(model, cache)),
                  ("mesh_quality", () -> mesh_quality(model, cache)))
    g(); a = @allocated g()
    @printf("  %-24s %7.2f ms  %8.1f kB allocated\n", name, med(g; n=name == "factorize" ? 10 : 40), a / 1e3)
end
