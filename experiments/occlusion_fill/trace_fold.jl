# Which nodes make a fold in the fill (surface or interior, corner or mid-node)? Replays stl_fill.jl's press A
# (the indentor in contact) with the monitor on up to step N - 1, then runs step N with the monitor off. For each
# element that is bad after that raw step it reverts one node at a time to its place before the step: the nodes
# whose revert makes the element valid at all 14 points are its culprits. One line per bad element.
#
# usage: julia -O3 --threads=auto --project=<repo> trace_fold.jl <field.h5> <indentor_samples.csv>
#        <trajectory.csv> <mesh_dir> <N|all> [matched|curved] [--slivers=D] [--remesh=gmsh] [--stiffen=χ]
#        [--measure=shape|global] [--no-limit] [--nu=ν]
# N = all: replays every step with the monitor on and prints one CSV row per step. --slivers=D: after every
# `volume_update!` (not after raw step N of a single trace) `improve_slivers!` with threshold D; nodes and
# elements then change between steps, and a single trace reports the mesh as step N - 1 left it. --remesh=gmsh:
# `volume_update!(...; remesh=:gmsh)` in place of the monitor's smoothing, no `improve_slivers!` (columns remeshed,
# remesh_ms, n_invalid_after: elements whose Bézier bound of det J is not above 0). --stiffen=χ (default 0),
# --measure (default shape): `volume_update!`'s interior stiffening (columns scale_max, n_capped); --no-limit:
# `curve_floor=nothing` (no curving limiter); --nu=ν: Poisson's ratio (default 0.3). fill_ms = ms without the remesh.
include(joinpath(@__DIR__, "stl_fill.jl"))

"""
    trace_step(mesh, field, steps, probe_samples, N; edges=:matched, slivers=nothing, remesh=:smooth)
        -> NamedTuple

Replays steps 2…N-1 of `steps` (`trajectory_steps`) with the monitor on (and `improve_slivers!` with threshold
`slivers`, if given; `remesh` as in `volume_update!`), then step N with the monitor off and no flips. Returns the
mesh, its nodes before and after step N, and that step's raw `volume_update!` result `r`.
"""
function trace_step(mesh, grid, steps, probe_samples, N::Int; edges::Symbol=:matched, slivers=nothing,
                    remesh::Symbol=:smooth, stiffen::Real=0.0, measure::Symbol=:shape, no_limit::Bool=false,
                    ν::Real=0.3)
    λ, μ = lame_parameters(1.0, ν)
    mdl = LinearElasticity(; mesh=deepcopy(mesh), λ, μ)
    fill_step!(step; quality_threshold, remesh=:smooth) =
        volume_update!(mdl, (; phi=step.phi, grid); gate=GATE, probe=(; probe_samples..., pose=step.probe_pose),
                       contact=step.contact == 1, match=MATCH, partial_patch=PARTIAL_PATCH, quality_threshold,
                       edges, remesh, stiffen, stiffen_measure=measure, curve_floor=no_limit ? nothing : 0.1)
    for step in steps[2:N-1]
        fill_step!(step; quality_threshold=QUALITY_FLOOR, remesh)
        isnothing(slivers) || improve_slivers!(mdl; threshold=slivers)
    end
    X_before = copy(mdl.mesh.NodeList)
    r = fill_step!(steps[N]; quality_threshold=nothing)
    return (; mesh=mdl.mesh, X_before, X_after=copy(mdl.mesh.NodeList), r, step=steps[N])
end

# The drivers' flags: `--slivers=D` -> D (or nothing), `--remesh=gmsh` -> :gmsh (else :smooth). The sliver flips
# and the Gmsh remesh are alternatives.
function flag_options(flags)
    sliver_flag = filter(startswith("--slivers="), flags)
    slivers = isempty(sliver_flag) ? nothing : parse(Float64, split(last(sliver_flag), "="; limit=2)[2])
    remesh = "--remesh=gmsh" in flags ? :gmsh : :smooth
    remesh == :gmsh && !isnothing(slivers) && error("--remesh=gmsh and --slivers=D are alternatives")
    return slivers, remesh
end

# The fill options of the flags: `--stiffen=χ`, `--measure=shape|global`, `--no-limit`, `--nu=ν`, as the keywords
# of `trace_step`, `replay_all` and `classify_replay`.
function fill_options(flags)
    value(name, default) = (f = filter(startswith("--$name="), flags);
                            isempty(f) ? default : split(last(f), "="; limit=2)[2])
    return (; stiffen=parse(Float64, value("stiffen", "0")), measure=Symbol(value("measure", "shape")),
            no_limit="--no-limit" in flags, ν=parse(Float64, value("nu", "0.3")))
end

# Whether `flag` is one the drivers know.
known_flag(flag) = any(startswith(flag, p) for p in ("--slivers=", "--stiffen=", "--measure=", "--nu=")) ||
                   flag in ("--remesh=gmsh", "--no-limit")

# The largest stiffness factor of the interior solve at nodes `X` and how many elements sit at its cap, as
# `volume_update!` computes them at the step's start (it does not return them).
function stiffening_summary(X, IEN, Gs, stiffen, measure; cap=1e4)
    scale = smearFEM._stiffening_scale(X, IEN, Gs, stiffen; cap, measure)
    return (; scale_max=maximum(scale), n_capped=count(>=(cap), scale))
end

# Per-node values `A` on the mesh after a Gmsh remesh (`node_map`: old node -> new, 0 dropped): the kept nodes'
# columns where they went, NaN for the new nodes.
function carry_kept(A, node_map, n_new)
    B = fill(NaN, size(A, 1), n_new)
    for (old, new) in enumerate(node_map)
        new == 0 || (B[:, new] = A[:, old])
    end
    return B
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
        at_points = map(G -> (d_f = smearFEM._jacobian_det_norm(t.X_after, IEN, e, G);
                              o * sign(d_f[1]) * 3 * abs(d_f[1])^(2 / 3) / d_f[2]), Gs)
        push!(out, (; element=e, at_points, before=worst_ratio(t.X_before, IEN, e, Gs, o),
                    after=worst_ratio(t.X_after, IEN, e, Gs, o), nodes=per_node))
    end
    return out
end

"""
    straightened(Y, IEN, e, boundary, which) -> Matrix{Float64}

A copy of `Y` with the mid-nodes of element `e` put on their chords where `which(boundary[m])` holds
(`which = b -> b`: the surface mid-nodes, `b -> !b`: the interior ones). `boundary`: node on a boundary face.
"""
function straightened(Y, IEN, e, boundary, which)
    Z = copy(Y)
    for (ia, im, ib) in smearFEM._TET_EDGES
        m = IEN[im, e]
        which(boundary[m]) && (Z[:, m] = (Z[:, IEN[ia, e]] + Z[:, IEN[ib, e]]) / 2)
    end
    return Z
end

# The six nodes of a Tri6 face in barycentric (λ1, λ2, λ3): corners, then the mid-nodes of edges 12, 23, 31
const _TRI6_POINTS = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0), (0.5, 0.5, 0.0), (0.0, 0.5, 0.5),
                      (0.5, 0.0, 0.5))

# The Tri6 face's shape-function derivatives (6 × 2, with respect to λ2 and λ3) at barycentric point `l`.
function _tri6_gradients(l)
    l1, l2, l3 = l
    d1, d2, d3 = [-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]
    comb(a, da, b, db) = 4 .* (a .* db .+ b .* da)
    rows = [(4l1 - 1) .* d1, (4l2 - 1) .* d2, (4l3 - 1) .* d3, comb(l2, d2, l1, d1), comb(l3, d3, l2, d2),
            comb(l1, d1, l3, d3)]
    return reduce(hcat, rows)'
end

# The unnormalised surface normals of a Tri6 face at its six nodes, `P` the face's nodes (3 × 6).
function face_normals(P)
    return reduce(hcat, [cross(P * _tri6_gradients(l)[:, 1], P * _tri6_gradients(l)[:, 2]) for l in _TRI6_POINTS])
end

"""
    surface_flips(t) -> Vector{NamedTuple}

Every boundary face of the mesh with the smallest cosine between its normals before and after the raw step `t`,
taken at its six nodes (a negative cosine: the surface folded over there), and the face's element.
"""
function surface_flips(t)
    map(smearFEM._boundary_faces(t.mesh)) do f
        before, after = face_normals(t.X_before[:, f.nodes]), face_normals(t.X_after[:, f.nodes])
        cosines = [dot(before[:, k], after[:, k]) / (norm(before[:, k]) * norm(after[:, k])) for k in 1:6]
        (; element=f.element, nodes=f.nodes, min_cos=minimum(cosines))
    end
end

"""
    replay_all(mesh, grid, steps, probe_samples; edges=:matched, slivers=nothing, remesh=:smooth,
               stiffen=0.0, measure=:shape, no_limit=false, ν=0.3) -> Vector{NamedTuple}

Replays steps 2…end with the monitor and the interior remesh on and, per step, what the monitor and the remesh did
and what is inside out afterwards: elements at the 14 points (`inverted_14`) and at the quadrature points
(`inverted_q`), the surface faces whose normal turned past 90° (`faces_flipped`) or 45° (`faces_turned`) in the
step, and the smallest cosine. With `slivers` (a threshold) `improve_slivers!` follows each `volume_update!`;
`ms` times both, `flips` and `slivers_left` are columns, and the element arrays are made again each step.
With `remesh=:gmsh` the monitor is off and `volume_update!` re-tetrahedralises the interior when the worst mean
ratio is below 0.2 (`remeshed`, `remesh_ms`); `n_invalid_after` counts the elements the Bézier bound of det J
cannot certify, every step.
`stiffen`, `measure` as `volume_update!`'s `stiffen`, `stiffen_measure`; `no_limit`: `curve_floor=nothing`; `ν`:
Poisson's ratio. `scale_max`, `n_capped`: the stiffness factors' maximum and the elements at their cap, recomputed
at the step's start nodes; `fill_ms`: `ms` less the remesh.
"""
function replay_all(mesh, grid, steps, probe_samples; edges::Symbol=:matched, slivers=nothing,
                    remesh::Symbol=:smooth, stiffen::Real=0.0, measure::Symbol=:shape, no_limit::Bool=false,
                    ν::Real=0.3)
    λ, μ = lame_parameters(1.0, ν)
    mdl = LinearElasticity(; mesh=deepcopy(mesh), λ, μ)
    Gq, Gs = get_volume_basis_functions(mdl.mesh)[2], smearFEM._tet2_jacobian_gradients()
    o = smearFEM._orientation(mdl.mesh.NodeList, mdl.mesh.IEN, Gq)
    rows = NamedTuple[]
    # the first Gmsh call compiles: keep it out of the timed steps
    remesh == :gmsh && retetrahedralize_interior!(LinearElasticity(; mesh=deepcopy(mdl.mesh), λ, μ))
    for n in 2:length(steps)
        step = steps[n]
        X_before = copy(mdl.mesh.NodeList)
        stiffness = stiffening_summary(X_before, mdl.mesh.IEN, Gs, stiffen, measure)
        seconds = @elapsed begin
            r = volume_update!(mdl, (; phi=step.phi, grid); gate=GATE,
                               probe=(; probe_samples..., pose=step.probe_pose), contact=step.contact == 1,
                               match=MATCH, partial_patch=PARTIAL_PATCH, quality_threshold=QUALITY_FLOOR, edges,
                               remesh, stiffen, stiffen_measure=measure, curve_floor=no_limit ? nothing : 0.1)
            flips = isnothing(slivers) ? nothing : improve_slivers!(mdl; threshold=slivers)
        end
        isnothing(flips) || (X_before = smearFEM._remap_nodes(X_before, flips, mdl.mesh))
        isnothing(r.topology) || (X_before = carry_kept(X_before, r.topology.node_map, mdl.mesh.nNodes))
        IEN = mdl.mesh.IEN
        q, qs = zeros(size(IEN, 2)), zeros(size(IEN, 2))
        smearFEM._element_quality!(q, qs, mdl.mesh.NodeList, IEN, Gq, Gs, o)
        faces = surface_flips((; mesh=mdl.mesh, X_before, X_after=mdl.mesh.NodeList))
        push!(rows, (; step=n, contact=step.contact, monitor_bad=isnothing(r.quality) ? 0 : length(r.quality.bad),
                     tripped=!isnothing(r.quality) && r.quality.tripped, remesh_rounds=isnothing(r.remesh) ? 0 : r.remesh.rounds,
                     unresolved=isnothing(r.remesh) ? 0 : length(r.remesh.unresolved),
                     inverted_14=count(!(>(0)), qs), inverted_q=count(!(>(0)), q), worst_14=minimum(qs),
                     faces_flipped=count(f -> f.min_cos < 0, faces), faces_turned=count(f -> f.min_cos < 0.7, faces),
                     min_cos=minimum(f.min_cos for f in faces),
                     flips=isnothing(flips) ? 0 : flips.flips,
                     slivers_left=isnothing(flips) ? 0 : flips.slivers_left, remeshed=Int(!isnothing(r.topology)),
                     remesh_ms=round(1000r.topology_seconds, digits=1),
                     n_invalid_after=count(!(>(0)), smearFEM._bezier_ratios(mdl.mesh.NodeList, IEN, o)),
                     ms=round(1000seconds, digits=1), stiffness...,
                     fill_ms=round(1000 * (seconds - r.topology_seconds), digits=1)))
    end
    return rows
end

function trace_main(args)
    flags, args = filter(startswith("--"), args), filter(!startswith("--"), args)
    length(args) in (5, 6) && all(known_flag, flags) ||
        error("usage: trace_fold.jl <field.h5> <indentor_samples.csv> <trajectory.csv> <mesh_dir> <N|all> " *
              "[matched|curved] [--slivers=D] [--remesh=gmsh] [--stiffen=χ] [--measure=shape|global] " *
              "[--no-limit] [--nu=ν]")
    slivers, remesh = flag_options(flags)
    fill = fill_options(flags)
    field_path, samples_path, trajectory_path, mesh_dir = args[1:4]
    if args[5] == "all"
        edges = Symbol(length(args) == 6 ? args[6] : "matched")
        field, probe_samples = read_stl_field(field_path), read_probe_samples(samples_path)
        r = median(norm.(eachcol(probe_samples.points)))
        steps = trajectory_steps(field, read_trajectory(trajectory_path), r)
        mesh = read_saved_mesh(mesh_dir, field.phi, field.grid; elem_size=ELEM_SIZE)
        rows = replay_all(mesh, field.grid, steps, probe_samples; edges, slivers, remesh, fill...)
        println(join(keys(rows[1]), ","))
        foreach(row -> println(join(values(row), ",")), rows)
        return
    end
    N = parse(Int, args[5])
    edges = Symbol(length(args) == 6 ? args[6] : "matched")
    field, probe_samples = read_stl_field(field_path), read_probe_samples(samples_path)
    r = median(norm.(eachcol(probe_samples.points)))
    steps = trajectory_steps(field, read_trajectory(trajectory_path), r)
    mesh = read_saved_mesh(mesh_dir, field.phi, field.grid; elem_size=ELEM_SIZE)
    t = trace_step(mesh, field.grid, steps, probe_samples, N; edges, slivers, remesh, fill...)
    centre = t.step.probe_pose[1:3, 4]
    @info "step $N: sphere centre $(round.(centre, digits=2)), r $(round(r, digits=2)) mm, " *
          "contact $(t.step.contact), top of the dough z = $(round(maximum(t.X_before[3, :]), digits=2))"
    faces = surface_flips(t)
    flipped = filter(f -> f.min_cos < 0, faces)
    @info "surface faces: $(length(faces)), normals flipped (cos < 0 at a node): $(length(flipped)), " *
          "turned more than 45° (cos < 0.7): $(count(f -> f.min_cos < 0.7, faces)), " *
          "smallest cosine $(round(minimum(f.min_cos for f in faces), digits=3))"
    for c in culprits(t, centre)
        for f in filter(f -> f.element == c.element, faces)
            println("  surface face of element $(c.element), nodes $(f.nodes[1:3]): smallest normal cosine " *
                    "before/after $(round(f.min_cos, digits=3))")
        end
        println("element $(c.element): worst ratio $(round(c.before, digits=3)) -> $(round(c.after, digits=3)), " *
                "negative at sample points $(findall(<=(0), c.at_points)) of 14 (1-4 corners, 5-10 mid-edges, " *
                "11-14 quadrature)")
        for n in c.nodes
            println("    node $(n.node) $(n.role) $(n.where_): moved $(round(n.move, digits=3)) mm, " *
                    "$(round(n.to_probe, digits=2)) mm from the centre" * (n.revert_fixes ? "  <- revert fixes it" : ""))
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && trace_main(ARGS)
