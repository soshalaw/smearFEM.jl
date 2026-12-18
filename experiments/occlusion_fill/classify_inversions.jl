# Which elements are inverted at the 14 points after each step, and why? Replays every step as
# `trace_fold.jl ... all <edges> --slivers=D` does (monitor + interior remesh, then `improve_slivers!`) and sorts
# every inverted element (value <= 0 at the 14 points) into
#   A: its corner tet (straight edges) is inverted,
#   B: corner tet valid; its surface mid-nodes put on their chords make it valid (curved surface mid-nodes),
#   C: not B; its interior mid-nodes put on their chords also make it valid,
#   D: none of these.
# --remesh=gmsh: Gmsh re-tetrahedralises the interior when needed (every element is then new and gets a fresh id,
# `from_flip` marks it) in place of the flips; per_step gets remeshed, remesh_ms and n_invalid_after.
# Also per element: touches the surface (a boundary face / boundary edge / boundary node) and whether a flip made it.
#
# usage: julia -O3 --threads=auto --project=<repo> classify_inversions.jl <field.h5> <indentor_samples.csv>
#        <trajectory.csv> <mesh_dir> <out_dir> [matched|curved] [--slivers=D] [--remesh=gmsh]
#        [--stiffen=χ] [--measure=shape|global] [--no-limit] [--nu=ν]     (as in trace_fold.jl)
include(joinpath(@__DIR__, "trace_fold.jl"))

"""
    classify_element(Y, IEN, e, Gs, o, boundary) -> Symbol

`:A`, `:B`, `:C` or `:D` for an inverted element `e` of mesh `Y`, `IEN` (see the header); `boundary[a]`: node
`a` is on a boundary face.
"""
function classify_element(Y, IEN, e, Gs, o, boundary)
    o * smearFEM._jacobian_det_norm(Y, IEN, e, smearFEM._CORNER_GRADIENTS)[1] <= 0 && return :A
    worst_ratio(straightened(Y, IEN, e, boundary, b -> b), IEN, e, Gs, o) > 0 && return :B
    worst_ratio(straightened(Y, IEN, e, boundary, b -> !b), IEN, e, Gs, o) > 0 && return :C
    return :D
end

"""
    classify_replay(mesh, grid, steps, probe_samples; edges, slivers, remesh, stiffen, measure, no_limit, ν)
        -> (; per_step, per_element)

Replays steps 2…end and classifies every inverted element after each step. `per_element` rows carry `id`, the
element's identity across steps (kept through flips, new for an element a flip made) and `from_flip`. The
stiffening and limiter keywords and the extra `per_step` columns are those of `replay_all`.
"""
function classify_replay(mesh, grid, steps, probe_samples; edges::Symbol=:curved, slivers=nothing,
                         remesh::Symbol=:smooth, stiffen::Real=0.0, measure::Symbol=:shape, no_limit::Bool=false,
                         ν::Real=0.3)
    λ, μ = lame_parameters(1.0, ν)
    mdl = LinearElasticity(; mesh=deepcopy(mesh), λ, μ)
    Gq, Gs = get_volume_basis_functions(mdl.mesh)[2], smearFEM._tet2_jacobian_gradients()
    o = smearFEM._orientation(mdl.mesh.NodeList, mdl.mesh.IEN, Gq)
    ids, from_flip, next_id = collect(1:mdl.mesh.ne), falses(mdl.mesh.ne), mdl.mesh.ne
    per_step, per_element = NamedTuple[], NamedTuple[]
    remesh == :gmsh && retetrahedralize_interior!(LinearElasticity(; mesh=deepcopy(mdl.mesh), λ, μ))   # compile
    for n in 2:length(steps)
        step = steps[n]
        stiffness = stiffening_summary(mdl.mesh.NodeList, mdl.mesh.IEN, Gs, stiffen, measure)
        seconds = @elapsed r = volume_update!(mdl, (; phi=step.phi, grid); gate=GATE,
                           probe=(; probe_samples..., pose=step.probe_pose), contact=step.contact == 1, match=MATCH,
                           partial_patch=PARTIAL_PATCH, quality_threshold=QUALITY_FLOOR, edges, remesh, stiffen,
                           stiffen_measure=measure, curve_floor=no_limit ? nothing : 0.1)
        if !isnothing(r.topology)        # every element is new
            ids, from_flip = collect(next_id + 1:next_id + mdl.mesh.ne), trues(mdl.mesh.ne)
            next_id += mdl.mesh.ne
        end
        if !isnothing(slivers)
            flips = improve_slivers!(mdl; threshold=slivers)
            if !isnothing(flips.elem_map)
                new_ids, new_flag = similar(ids, length(flips.elem_map)), falses(length(flips.elem_map))
                for (i, origin) in enumerate(flips.elem_map)
                    if length(origin) == 1       # kept as it was
                        new_ids[i], new_flag[i] = ids[origin[1]], from_flip[origin[1]]
                    else
                        next_id += 1
                        new_ids[i], new_flag[i] = next_id, true
                    end
                end
                ids, from_flip = new_ids, new_flag
            end
        end
        X, IEN = mdl.mesh.NodeList, mdl.mesh.IEN
        qs = zeros(size(IEN, 2))
        smearFEM._element_quality!(zeros(size(IEN, 2)), qs, X, IEN, Gq, Gs, o)
        faces = smearFEM._boundary_faces(mdl.mesh)
        boundary = falses(size(X, 2))
        for f in faces
            boundary[f.nodes] .= true
        end
        face_element = Set(f.element for f in faces)
        bad = findall(!(>(0)), qs)
        rows = map(bad) do e
            class = classify_element(X, IEN, e, Gs, o, boundary)
            corner_det = o * smearFEM._jacobian_det_norm(X, IEN, e, smearFEM._CORNER_GRADIENTS)[1]
            (; step=n, element=e, id=ids[e], class, worst=qs[e], corner_o_det=corner_det,
               face=e in face_element, edge=any(boundary[IEN[im, e]] for (_, im, _) in smearFEM._TET_EDGES),
               node=any(boundary[IEN[:, e]]), from_flip=from_flip[e])
        end
        append!(per_element, rows)
        count_class(c) = count(r -> r.class == c, rows)
        push!(per_step, (; step=n, contact=step.contact, n_inverted=length(rows), n_A=count_class(:A),
                         n_B=count_class(:B), n_C=count_class(:C), n_D=count_class(:D),
                         n_touching_surface=count(r -> r.node, rows), n_from_flips=count(r -> r.from_flip, rows),
                         remeshed=Int(!isnothing(r.topology)), remesh_ms=round(1000r.topology_seconds, digits=1),
                         n_invalid_after=count(!(>(0)), smearFEM._bezier_ratios(X, IEN, o)), stiffness...,
                         fill_ms=round(1000 * (seconds - r.topology_seconds),
                                       digits=1)))
        @info "step $n: inverted $(length(rows)), A/B/C/D = $(count_class(:A))/$(count_class(:B))/$(count_class(:C))/$(count_class(:D))"
    end
    return (; per_step, per_element)
end

write_csv(path, rows) = open(path, "w") do io
    println(io, join(keys(rows[1]), ","))
    foreach(r -> println(io, join(values(r), ",")), rows)
end

function classify_main(args)
    flags, args = filter(startswith("--"), args), filter(!startswith("--"), args)
    length(args) in (5, 6) && all(known_flag, flags) ||
        error("usage: classify_inversions.jl <field.h5> <indentor_samples.csv> <trajectory.csv> <mesh_dir> " *
              "<out_dir> [matched|curved] [--slivers=D] [--remesh=gmsh] [--stiffen=χ] [--measure=shape|global] " *
              "[--no-limit] [--nu=ν]")
    slivers, remesh = flag_options(flags)
    fill = fill_options(flags)
    field_path, samples_path, trajectory_path, mesh_dir, out_dir = args[1:5]
    edges = Symbol(length(args) == 6 ? args[6] : "curved")
    field, probe_samples = read_stl_field(field_path), read_probe_samples(samples_path)
    r = median(norm.(eachcol(probe_samples.points)))
    steps = trajectory_steps(field, read_trajectory(trajectory_path), r)
    mesh = read_saved_mesh(mesh_dir, field.phi, field.grid; elem_size=ELEM_SIZE)
    res = classify_replay(mesh, field.grid, steps, probe_samples; edges, slivers, remesh, fill...)
    mkpath(out_dir)
    write_csv(joinpath(out_dir, "per_step.csv"), res.per_step)
    isempty(res.per_element) || write_csv(joinpath(out_dir, "per_element.csv"), res.per_element)
end

abspath(PROGRAM_FILE) == (@__FILE__) && classify_main(ARGS)
