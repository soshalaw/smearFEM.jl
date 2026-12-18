# Follows ONE element (by its original id, as classify_inversions.jl numbers them) through chosen steps and says
# which stage first inverts its corner tet: start of step, raw fill (monitor off), monitor + interior remesh,
# `improve_slivers!`. Per stage: corner o*det, worst ratio at the 14 points, the 10 node positions, and which single
# node reverted to its place at the previous stage makes it valid (culprit). Also whether a flip replaced the element or
# a neighbour, and, for the steps in `diag_steps`, why the interior remesh cannot fix it (smoothing attempts of its
# interior corners, a grid search of one corner's position).
#
# usage: julia -O3 --threads=auto --project=<repo> trace_element.jl <field.h5> <indentor_samples.csv>
#        <trajectory.csv> <mesh_dir> <out_dir> <element_id> <trace_steps, e.g. 83,84,85,86> [diag_steps, e.g. 86,90,120]
#        [--slivers=D] [--edges=curved|matched]
include(joinpath(@__DIR__, "classify_inversions.jl"))

# One replayed step on `mdl` (monitor + remesh, then `improve_slivers!`): ids (identity per element) are carried over.
# `before_flips(mdl, r)` is called between the two, with the element's index in that mesh.
function replay_step!(mdl, step, grid, probe_samples, ids, next_id; edges, slivers, before_flips=(mdl, r) -> nothing)
    r = volume_update!(mdl, (; phi=step.phi, grid); gate=GATE, probe=(; probe_samples..., pose=step.probe_pose),
                       contact=step.contact == 1, match=MATCH, partial_patch=PARTIAL_PATCH,
                       quality_threshold=QUALITY_FLOOR, edges)
    before_flips(mdl, r)
    flips = isnothing(slivers) ? nothing : improve_slivers!(mdl; threshold=slivers)
    if !isnothing(flips) && !isnothing(flips.elem_map)
        new_ids = similar(ids, length(flips.elem_map))
        for (i, origin) in enumerate(flips.elem_map)
            length(origin) == 1 ? (new_ids[i] = ids[origin[1]]) : (new_ids[i] = (next_id += 1))
        end
        ids = new_ids
    end
    return (; r, flips, ids, next_id)
end

# Corner o*det, worst ratio at the 14 points, and the 10 node positions of element e of mesh (X, IEN).
function element_state(X, IEN, e, Gs, o)
    corner = o * smearFEM._jacobian_det_norm(X, IEN, e, smearFEM._CORNER_GRADIENTS)[1]
    return (; corner, worst=worst_ratio(X, IEN, e, Gs, o), pos=X[:, IEN[:, e]])
end

# Single-node revert test: nodes of element e whose revert to `X_prev` (same numbering as X) makes it valid.
function revert_culprits(X, X_prev, IEN, e, Gs, o)
    map(enumerate(IEN[:, e])) do (k, a)
        Y = copy(X)
        Y[:, a] = X_prev[:, a]
        (; node=a, slot=k, move=norm(X[:, a] - X_prev[:, a]),
           fixes_corner=o * smearFEM._jacobian_det_norm(Y, IEN, e, smearFEM._CORNER_GRADIENTS)[1] > 0,
           fixes_14=worst_ratio(Y, IEN, e, Gs, o) > 0)
    end
end

function print_stage(label, st, prev, IEN, e, X, X_prev, Gs, o, surface)
    println("  [$label] corner o*det = $(round(st.corner, digits=2)), worst14 = $(round(st.worst, digits=4))")
    prev === nothing && return
    for c in revert_culprits(X, X_prev, IEN, e, Gs, o)
        c.move > 1e-9 || continue
        println("      node $(c.node) (slot $(c.slot), $(c.slot <= 4 ? "corner" : "mid"), " *
                "$(surface[c.node] ? "surface" : "interior")): moved $(round(c.move, digits=4)) mm" *
                (c.fixes_corner ? "  <- reverting it makes the corner tet valid" : "") *
                (c.fixes_14 ? "  <- reverting it makes all 14 points valid" : ""))
    end
end

# Why the interior remesh cannot fix element e (mesh X, IEN as left by the monitor): for each interior corner the
# smoothing attempts as `_smooth_node!` makes them, and a grid of positions of that one corner.
function diagnose_remesh(X, IEN, e, Gs, o, surface; half_width=1.0, n_grid=11)
    out = NamedTuple[]
    for a in IEN[1:4, e]
        surface[a] && continue
        elems = [k for k in axes(IEN, 2) if a in view(IEN, 1:4, k)]
        ring = unique(b for k in elems for b in view(IEN, 1:4, k) if b != a)
        cq(Y) = [smearFEM._corner_quality(Y, IEN, k, o) for k in elems]
        q0 = cq(X)
        target = sum(b -> X[:, b], ring) / length(ring)
        tries = map((1.0, 0.5)) do ω
            Y = copy(X)
            Y[:, a] = X[:, a] + ω * (target - X[:, a])
            q = cq(Y)
            (; ω, worst_after=minimum(q), limiting=elems[argmin(q)], e_corner=smearFEM._corner_quality(Y, IEN, e, o))
        end
        # grid around the node, in units of its shortest edge to the ring
        h = half_width * minimum(norm(X[:, b] - X[:, a]) for b in ring)
        offsets = range(-h, h; length=n_grid)
        best_min, best_e, best_pt, e_valid, n_better = -Inf, -Inf, zeros(3), 0, 0
        Y = copy(X)
        for dx in offsets, dy in offsets, dz in offsets
            Y[:, a] = X[:, a] + [dx, dy, dz]
            q = cq(Y)
            qe = smearFEM._corner_quality(Y, IEN, e, o)
            qe > 0 && (e_valid += 1)
            minimum(q) > minimum(q0) && (n_better += 1)
            if minimum(q) > best_min
                best_min, best_e, best_pt = minimum(q), qe, [dx, dy, dz]
            end
        end
        push!(out, (; node=a, n_elems=length(elems), ring=length(ring), ring_surface=count(b -> surface[b], ring),
                    worst_now=minimum(q0), limiting_now=elems[argmin(q0)], e_corner_now=smearFEM._corner_quality(X, IEN, e, o),
                    tries, h, e_valid_points=e_valid, n_points=n_grid^3, points_better_than_now=n_better,
                    best_min=best_min, best_e_corner=best_e, best_offset=best_pt))
    end
    return out
end

"""
    trace_element(mesh, grid, steps, probe_samples, id, trace_steps, diag_steps; edges, slivers, out_dir) -> rows

Replays as `classify_replay`, instruments `trace_steps` stage by stage for the element `id`, and runs
`diagnose_remesh` after the monitor/remesh of every step in `diag_steps`. Returns the CSV rows (stage, state, positions).
"""
function trace_element(mesh, grid, steps, probe_samples, id, trace_steps, diag_steps; edges::Symbol=:curved, slivers=nothing)
    λ, μ = lame_parameters(1.0, 0.3)
    mdl = LinearElasticity(; mesh=deepcopy(mesh), λ, μ)
    Gq, Gs = get_volume_basis_functions(mdl.mesh)[2], smearFEM._tet2_jacobian_gradients()
    o = smearFEM._orientation(mdl.mesh.NodeList, mdl.mesh.IEN, Gq)
    ids, next_id = collect(1:mdl.mesh.ne), mdl.mesh.ne
    rows = NamedTuple[]
    surface_of(m) = (b = falses(m.nNodes); foreach(f -> b[f.nodes] .= true, smearFEM._boundary_faces(m)); b)
    for n in 2:maximum(vcat(trace_steps, diag_steps))
        step = steps[n]
        e0 = findfirst(==(id), ids)
        e0 === nothing && (println("step $n: element $id no longer exists (replaced by a flip)"); break)
        raw_X = Ref(zeros(3, 0))                          # nodes after the raw fill, for the stage-2 reverts
        if n in trace_steps
            println("== step $n (contact $(step.contact)), element $id = index $e0")
            surf0 = surface_of(mdl.mesh)
            X0, IEN0 = copy(mdl.mesh.NodeList), copy(mdl.mesh.IEN)
            s0 = element_state(X0, IEN0, e0, Gs, o)
            print_stage("start of step", s0, nothing, IEN0, e0, X0, nothing, Gs, o, surf0)
            raw = deepcopy(mdl)                      # raw fill: monitor off
            volume_update!(raw, (; phi=step.phi, grid); gate=GATE, probe=(; probe_samples..., pose=step.probe_pose),
                           contact=step.contact == 1, match=MATCH, partial_patch=PARTIAL_PATCH, quality_threshold=nothing, edges)
            raw_X[] = copy(raw.mesh.NodeList)
            s1 = element_state(raw.mesh.NodeList, IEN0, e0, Gs, o)
            print_stage("after the fill (monitor off)", s1, s0, IEN0, e0, raw.mesh.NodeList, X0, Gs, o, surf0)
            push!(rows, (; step=n, stage="start", s0.corner, s0.worst, pos=vec(s0.pos)))
            push!(rows, (; step=n, stage="raw_fill", s1.corner, s1.worst, pos=vec(s1.pos)))
        end
        pre_flip = Ref((IEN=zeros(Int, 0, 0), e=0))      # the mesh the flips start from
        hook = function (m, r)
            e1 = findfirst(==(id), ids)
            pre_flip[] = (IEN=copy(m.mesh.IEN), e=e1)
            if n in trace_steps
                s2 = element_state(m.mesh.NodeList, m.mesh.IEN, e1, Gs, o)
                print_stage("after monitor + remesh", s2, true, m.mesh.IEN, e1, m.mesh.NodeList, raw_X[], Gs, o, surface_of(m.mesh))
                nodes = m.mesh.IEN[:, e1]
                println("      monitor tripped=$(r.quality.tripped), element in bad set: $(e1 in r.quality.bad), " *
                        "remesh moved its nodes: $(sort(collect(intersect(nodes, isnothing(r.remesh) ? Int[] : r.remesh.moved)))), " *
                        "unresolved: $(isnothing(r.remesh) ? false : e1 in r.remesh.unresolved) " *
                        "(of $(isnothing(r.remesh) ? 0 : length(r.remesh.unresolved)))")
                push!(rows, (; step=n, stage="monitor_remesh", s2.corner, s2.worst, pos=vec(s2.pos)))
            end
            if n in diag_steps
                surf = surface_of(m.mesh)
                println("== diagnosis after monitor + remesh, step $n: element $id = index $e1, in monitor bad set " *
                        "$(e1 in r.quality.bad), unresolved $(isnothing(r.remesh) ? false : e1 in r.remesh.unresolved), " *
                        "corner o*det $(round(o * smearFEM._jacobian_det_norm(m.mesh.NodeList, m.mesh.IEN, e1, smearFEM._CORNER_GRADIENTS)[1], digits=2))")
                for d in diagnose_remesh(m.mesh.NodeList, m.mesh.IEN, e1, Gs, o, surf)
                    println("    interior corner $(d.node): $(d.n_elems) elements, ring $(d.ring) ($(d.ring_surface) on the surface); " *
                            "worst corner quality of its elements now $(round(d.worst_now, digits=4)) (element index $(d.limiting_now)), " *
                            "element's own corner quality $(round(d.e_corner_now, digits=4))")
                    for t in d.tries
                        println("        smoothing ω=$(t.ω): worst of its elements $(round(t.worst_after, digits=4)) (limiting $(t.limiting)), " *
                                "element's corner quality $(round(t.e_corner, digits=4))  -> " *
                                (t.worst_after > d.worst_now ? "accepted" : "refused (worst does not rise)"))
                    end
                    println("        grid ±$(round(d.h, digits=2)) mm ($(d.n_points) points): element's corner valid at $(d.e_valid_points), " *
                            "worst-of-elements above its current value at $(d.points_better_than_now); best worst-of-elements " *
                            "$(round(d.best_min, digits=4)) at offset $(round.(d.best_offset, digits=2)) with element corner quality " *
                            "$(round(d.best_e_corner, digits=4))")
                end
            end
        end
        res = replay_step!(mdl, step, grid, probe_samples, ids, next_id; edges, slivers, before_flips=hook)
        if n in trace_steps
            if !isnothing(res.flips) && !isnothing(res.flips.elem_map)
                fn = flip_neighbours(pre_flip[].IEN, res.flips.elem_map, pre_flip[].e)
                println("      flips this step: $(res.flips.flips); element itself replaced: $(fn.self_replaced); " *
                        "neighbours (share a node) $(fn.neighbours), replaced by a flip $(fn.neighbours_replaced)")
            else
                println("      flips this step: 0")
            end
            new_idx = findfirst(==(id), res.ids)
            if new_idx !== nothing
                s3 = element_state(mdl.mesh.NodeList, mdl.mesh.IEN, new_idx, Gs, o)
                print_stage("after improve_slivers!", s3, nothing, mdl.mesh.IEN, new_idx, mdl.mesh.NodeList, nothing, Gs, o, surface_of(mdl.mesh))
                push!(rows, (; step=n, stage="slivers", s3.corner, s3.worst, pos=vec(s3.pos)))
            end
        end
        ids, next_id = res.ids, res.next_id
    end
    return rows
end

# Did a flip in this step touch the element or one that shares a node with it? (Reported by `flip_neighbours`.)
function flip_neighbours(IEN_old, elem_map, e_old)
    nodes = Set(IEN_old[:, e_old])
    near = [k for k in axes(IEN_old, 2) if k != e_old && !isdisjoint(nodes, view(IEN_old, :, k))]
    replaced = Set(k for origin in elem_map if length(origin) > 1 for k in origin)
    return (; self_replaced=e_old in replaced, neighbours=length(near), neighbours_replaced=count(in(replaced), near))
end

function element_main(args)
    flags, args = filter(startswith("--"), args), filter(!startswith("--"), args)
    length(args) in (7, 8) || error("usage: trace_element.jl <field.h5> <indentor_samples.csv> <trajectory.csv> " *
                                    "<mesh_dir> <out_dir> <element_id> <trace_steps> [diag_steps] [--slivers=D] [--edges=curved]")
    opt(name, default) = (f = filter(startswith("--$name="), flags); isempty(f) ? default : split(only(f), "="; limit=2)[2])
    slivers = parse(Float64, opt("slivers", "0.2"))
    edges = Symbol(opt("edges", "curved"))
    field_path, samples_path, trajectory_path, mesh_dir, out_dir = args[1:5]
    id = parse(Int, args[6])
    steps_of(s) = parse.(Int, split(s, ","))
    trace_steps = steps_of(args[7])
    diag_steps = length(args) == 8 ? steps_of(args[8]) : Int[]
    field, probe_samples = read_stl_field(field_path), read_probe_samples(samples_path)
    r = median(norm.(eachcol(probe_samples.points)))
    steps = trajectory_steps(field, read_trajectory(trajectory_path), r)
    mesh = read_saved_mesh(mesh_dir, field.phi, field.grid; elem_size=ELEM_SIZE)
    rows = trace_element(mesh, field.grid, steps, probe_samples, id, trace_steps, diag_steps; edges, slivers)
    mkpath(out_dir)
    open(joinpath(out_dir, "element_$(id)_stages.csv"), "w") do io
        println(io, "step,stage,corner_o_det,worst14,", join(("n$(k)_$(c)" for k in 1:10 for c in "xyz"), ","))
        for r in rows
            println(io, join((r.step, r.stage, r.corner, r.worst, r.pos...), ","))
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && element_main(ARGS)
