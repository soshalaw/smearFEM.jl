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

# simulate with a stamp between its phases (scratch copy of the repo's source)
ssrc = read(joinpath(repo, "src/solver/stokes_solver.jl"), String)
a0 = findfirst("function simulate(mdl::Stokes, scene::SqueezeFlow, conditions::Conditions;", ssrc).start
s = ssrc[a0:findnext("\nend\n", ssrc, a0).stop]
s = replace_once(s, "    for t in time\n" => "    for t in time\n        _T0 = time_ns(); _G0 = Base.gc_time_ns(); _B0 = Base.gc_bytes()\n")
s = replace_once(s, "        iter == 1 && _refactor!(sys)\n" => "        iter == 1 && _refactor!(sys)\n        _TA = time_ns()\n")
s = replace_once(s, "            _lagged_solve!(sys, z, rhs_z, w, rhs_w!)\n" => "            _R = _lagged_solve!(sys, z, rhs_z, w, rhs_w!)\n")
s = replace_once(s, "            _lagged_solve!(sys, z, rhs_z)\n" => "            _R = _lagged_solve!(sys, z, rhs_z)\n")
s = replace_once(s, "        _scale_unknowns!(_push_history!(z_hist, z)[1], sys, η_t^(1 - a), η_t^(-a))\n" =>
                    "        _scale_unknowns!(_push_history!(z_hist, z)[1], sys, η_t^(1 - a), η_t^(-a))\n        _TS = time_ns()\n")
s = replace_once(s, "        mdl.mesh_x.NodeList = nodeList_cached\n" => "        _TP = time_ns()\n        mdl.mesh_x.NodeList = nodeList_cached\n")
s = replace_once(s, "        push!(quality, _quality_summary(mesh_quality(mdl, cache)))\n" =>
                    "        push!(quality, _quality_summary(mesh_quality(mdl, cache)))\n        _TD = time_ns()\n")
s = replace_once(s, "        iter += 1\n" => "        push!(PHASES, (assemble=(_TA-_T0)/1e6, solve=(_TS-_TA)/1e6, post=(_TP-_TS)/1e6, diagnostics=(_TD-_TP)/1e6, store=(time_ns()-_TD)/1e6, total=(time_ns()-_T0)/1e6, gc=(Base.gc_time_ns()-_G0)/1e6, MB=(Base.gc_bytes()-_B0)/1e6, rounds=_R, since=sys.steps_since_factor, bg=hasfield(typeof(sys), :background_refactors) ? sys.background_refactors : 0, pend=hasfield(typeof(sys), :pending) && sys.pending !== nothing))\n        iter += 1\n")
Core.eval(smearFEM, :(const PHASES = Any[]))
Core.eval(smearFEM, Meta.parse(s))

println("threads $(Threads.nthreads())")
for (conform, lattice) in ((true, false),)
    model, scene = squeeze_model(; conform, lattice)
    simulate(model, scene, Conditions(); sensitivities=true)   # compile
    sys = smearFEM._cached_squeeze_system(model, scene)
    counters() = hasfield(typeof(sys), :sync_refactors) ? (sys.sync_refactors, sys.background_refactors) : (missing, missing)
    empty!(smearFEM.PHASES); GC.gc()
    c0 = counters()
    simulate(model, scene, Conditions(); sensitivities=true)
    c1 = counters()
    P = smearFEM.PHASES[2:end]   # step 1: first factorization
    tot = sum(p.total for p in P)
    @printf("\n%s, %d P2 nodes, sensitivities on, steps 2-%d: total median %.1f ms, mean %.1f\n", conform ? "conform" : "plain", model.mesh_u.nNodes, length(P) + 1, median(p.total for p in P), tot / length(P))
    for k in (:assemble, :solve, :post, :diagnostics, :store, :gc)
        x = [getfield(p, k) for p in P]
        @printf("  %-12s median %6.2f mean %6.2f max %6.1f ms  (%4.1f %% of the time)\n", k, median(x), mean(x), maximum(x), 100sum(x) / tot)
    end
    re = [p.since <= 1 for p in P]
    # steps that start from a fresh factorization (synchronous): none with the background replacement
    any(re) ? @printf("  refactor steps %d: total median %.1f ms (solve %.1f); others: total median %.1f (solve %.1f)\n", count(re),
            median(p.total for p in P[re]), median(p.solve for p in P[re]), median(p.total for p in P[.!re]), median(p.solve for p in P[.!re])) :
              println("  refactor steps (since <= 1): none")
    r = [p.rounds for p in P]
    @printf("  refinement rounds per step: median %.0f, mean %.1f, max %d | allocated %.2f MB/step | steps with GC %d (%.0f ms in all)\n",
            median(r), mean(r), maximum(r), mean(p.MB for p in P), count(p.gc > 0 for p in P), sum(p.gc for p in P))
    slow = [i + 1 for (i, p) in enumerate(P) if p.total > 33]
    @printf("  steps > 33 ms: %d, of them refactor %d, GC %d\n", length(slow), count(i -> P[i-1].since <= 1, slow), count(i -> P[i-1].gc > 0, slow))
    # added for the before/after run (also runs on the old code)
    tot_ms = [p.total for p in P]
    @printf("  p95 %.1f ms, max %.1f ms | steps > 20 ms: %d, > 33 ms: %d\n", quantile(tot_ms, 0.95), maximum(tot_ms), count(>(20), tot_ms), count(>(33), tot_ms))
    if ismissing(c1[1])
        println("  refactorizations: no counters in this code (every stale one is synchronous)")
    else
        @printf("  refactorizations in the timed run (deltas): sync %d, background swaps %d\n", c1[1] - c0[1], c1[2] - c0[2])
        bgprev = [i == 1 ? c0[2] : P[i-1].bg for i in eachindex(P)]
        swap = [P[i].bg > bgprev[i] for i in eachindex(P)]
        @printf("  swap steps %d: total median %.1f ms (solve %.1f, max solve %.1f); other steps: total median %.1f (solve %.1f)\n", count(swap),
                median(p.total for p in P[swap]), median(p.solve for p in P[swap]), maximum(p.solve for p in P[swap]),
                median(p.total for p in P[.!swap]), median(p.solve for p in P[.!swap]))
        pend = [p.pend for p in P]
        @printf("  steps with a task pending at their end: %d; of them with GC %d (%.1f ms in all), total median %.1f ms, max %.1f\n", count(pend),
                count(p.gc > 0 for p in P[pend]), sum(p.gc for p in P[pend]), median(p.total for p in P[pend]), maximum(p.total for p in P[pend]))
        @printf("  steps > 33 ms: of them swap %d, pending %d\n", count(i -> swap[i-1], slow), count(i -> pend[i-1], slow))
    end
end
