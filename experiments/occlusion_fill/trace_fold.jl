# Which nodes make a fold in the fill (surface or interior, corner or mid-node)? Replays stl_fill.jl's press A
# (the indentor in contact) with the monitor on up to step N - 1, then runs step N with the monitor off. For each
# element that is bad after that raw step it reverts one node at a time to its place before the step: the nodes
# whose revert makes the element valid at all 14 points are its culprits. One line per bad element.
#
# usage: julia -O3 --threads=auto --project=<repo> trace_fold.jl <field.h5> <indentor_samples.csv>
#        <trajectory.csv> <mesh_dir> <N> [matched|curved]
include(joinpath(@__DIR__, "stl_fill.jl"))

"""
    trace_step(mesh, field, steps, probe_samples, N; edges=:matched) -> NamedTuple

Replays steps 2…N-1 of `steps` (`trajectory_steps`) with the monitor on, then step N with it off. Returns the
mesh, its nodes before and after step N, and that step's raw `volume_update!` result `r`.
"""
function trace_step(mesh, grid, steps, probe_samples, N::Int; edges::Symbol=:matched)
    λ, μ = lame_parameters(1.0, 0.3)
    mdl = LinearElasticity(; mesh=deepcopy(mesh), λ, μ)
    fill_step!(step; quality_threshold) =
        volume_update!(mdl, (; phi=step.phi, grid); gate=GATE, probe=(; probe_samples..., pose=step.probe_pose),
                       contact=step.contact == 1, match=MATCH, partial_patch=PARTIAL_PATCH, quality_threshold,
                       edges)
    for step in steps[2:N-1]
        fill_step!(step; quality_threshold=QUALITY_FLOOR)
    end
    X_before = copy(mdl.mesh.NodeList)
    r = fill_step!(steps[N]; quality_threshold=nothing)
    return (; mesh=mdl.mesh, X_before, X_after=copy(mdl.mesh.NodeList), r, step=steps[N])
end

# The worst mean ratio of element e at the 14 sample points `Gs`, as `_element_quality!` takes it.
function worst_ratio(Y, IEN, e, Gs, o)
    return minimum(Gs) do G
        d, f = smearFEM._jacobian_det_norm(Y, IEN, e, G)
        o * sign(d) * 3 * abs(d)^(2 / 3) / f
    end
end

"""
    culprits(t, probe_world) -> Vector{NamedTuple}

For each bad element after the raw step `t` (`trace_step`): its worst ratio before and after, and for each of its
10 nodes the role (`:corner`/`:mid`, `:surface`/`:interior`), the step's move and its distance to the probe
sphere's centre, and whether reverting that node alone makes the element valid.
"""
function culprits(t, probe_centre)
    IEN = t.mesh.IEN
    Gq, Gs = get_volume_basis_functions(t.mesh)[2], smearFEM._tet2_jacobian_gradients()
    o = smearFEM._orientation(t.X_before, IEN, Gq)
    q_before = smearFEM._element_quality!(zeros(size(IEN, 2)), nothing, t.X_before, IEN, Gq, Gs, o)
    bad = smearFEM._bad_elements(t.X_after, IEN, Gq, Gs, o, q_before, QUALITY_FLOOR).bad
    boundary = falses(size(t.X_after, 2))
    for f in smearFEM._boundary_faces(t.mesh)
        boundary[f.nodes] .= true
    end
    out = NamedTuple[]
    for e in bad
        per_node = map(enumerate(IEN[:, e])) do (k, a)
            Y = copy(t.X_after)
            Y[:, a] = t.X_before[:, a]
            (; node=a, role=k <= 4 ? :corner : :mid, where_=boundary[a] ? :surface : :interior,
             move=norm(t.X_after[:, a] - t.X_before[:, a]),
             to_probe=norm(t.X_after[:, a] - probe_centre),
             revert_fixes=worst_ratio(Y, IEN, e, Gs, o) > 0)
        end
        push!(out, (; element=e, before=worst_ratio(t.X_before, IEN, e, Gs, o),
                    after=worst_ratio(t.X_after, IEN, e, Gs, o), nodes=per_node))
    end
    return out
end

function trace_main(args)
    length(args) in (5, 6) || error("usage: trace_fold.jl <field.h5> <indentor_samples.csv> <trajectory.csv> " *
                                    "<mesh_dir> <N> [matched|curved]")
    field_path, samples_path, trajectory_path, mesh_dir = args[1:4]
    N = parse(Int, args[5])
    edges = Symbol(length(args) == 6 ? args[6] : "matched")
    field, probe_samples = read_stl_field(field_path), read_probe_samples(samples_path)
    r = median(norm.(eachcol(probe_samples.points)))
    steps = trajectory_steps(field, read_trajectory(trajectory_path), r)
    mesh = read_saved_mesh(mesh_dir, field.phi, field.grid; elem_size=ELEM_SIZE)
    t = trace_step(mesh, field.grid, steps, probe_samples, N; edges)
    centre = t.step.probe_pose[1:3, 4]
    @info "step $N: sphere centre $(round.(centre, digits=2)), r $(round(r, digits=2)) mm, " *
          "contact $(t.step.contact), top of the dough z = $(round(maximum(t.X_before[3, :]), digits=2))"
    for c in culprits(t, centre)
        println("element $(c.element): worst ratio $(round(c.before, digits=3)) -> $(round(c.after, digits=3))")
        for n in c.nodes
            println("    node $(n.node) $(n.role) $(n.where_): moved $(round(n.move, digits=3)) mm, " *
                    "$(round(n.to_probe, digits=2)) mm from the centre" * (n.revert_fixes ? "  <- revert fixes it" : ""))
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && trace_main(ARGS)
