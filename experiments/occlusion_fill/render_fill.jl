# The volume fill on the indentor render (owner's go, 2026-12-01): perception's reconstruction of
# smear-rendering's indentor run feeds the FE side. Step 0's φ_s is meshed (Gmsh, `mesh_from_field`, nodes
# conformed to the crossings unless --no-conform); no prediction: at every later step `volume_update!` (with
# its quality monitor) moves the mesh carried from the step before onto that step's observations. Run A takes
# perception's contact flag, run B forces it off. There is no ground truth (the rendered dough is rigid, the
# sphere passes into it): the runs show the fill's behaviour against what the cameras measured.
#
# usage: julia -O3 --threads=auto --project=<repo> render_fill.jl <recon.h5> <indentor_samples.csv>
#        <out_dir> [elem_size_mm] [--mesh=DIR] [--no-conform] [--edges=E] [--stick] [--slivers=D]
# recon.h5: smearPerception `reconstruct_bag.py --save-field --contact-threshold F`; indentor_samples.csv:
# smearPerception `tools/analysis/indentor_gt.py` (the indentor's vertices and outward normals, its frame,
# mm). --mesh: read the step-0 mesh a run made before in DIR instead of meshing again; --no-conform: leave
# the step-0 mesh's boundary nodes where Gmsh put them (conform fails on fields with thin sheets);
# --edges: `volume_update!`'s `edges`, matched (default) or curved; --stick: the owner's sticking
# rule (`StickState`): the dough the indentor touched follows it out until it is back where it was before
# contact; --slivers=D: `improve_slivers!` with threshold D after every `volume_update!` (Tet10 only; the
# elements and nodes then change from step to step, each step of the series has its own).
ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")   # GR without a display
using smearFEM, CSV, DataFrames, HDF5, LinearAlgebra, NearestNeighbors, Plots, Statistics
include("field_series.jl")   # write_field_series: φ_s beside the mesh series
include("sliver_fixture.jl") # sliver_slab: the warm-up of improve_slivers!

const SECTION_FRAMES = (3, 12, 19, 40, 54, 108)
const GATE = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)   # the probe's patch test, owner's start
# the search along the node normal, the estimation cost's too (reach and angle [not decided])
const MATCH = NormalSearchCost(; reach=10.0, max_angle_deg=5.0)
const PARTIAL_PATCH = 10.0
const QUALITY_FLOOR = 0.1    # the monitor's threshold, [not decided]
const BUDGET_MS = 100.0      # one perception step (10 Hz): the fill should take less [not decided]
const ELEM_SIZE = 6.667      # mm, the step-0 mesh's default element size
# Candidate nodes by how the fill placed them: v = 1 from a camera crossing, v = 1 from the indentor (contact
# only), v = 0.5, v = 0.
const GROUPS = ((:camera, "seen by the cameras", "#1b7837"), (:probe, "on the indentor", "#2166ac"),
                (:between, "in between", "#e08214"), (:unseen, "unseen", "#762a83"))

"""Probe surface samples and outward normals (3 × P each, mm, the probe's own frame) from `indentor_gt.py`."""
function read_probe_samples(path::AbstractString)
    t = CSV.read(path, DataFrame)
    return (; points=permutedims(Matrix{Float64}(t[:, [:x_mm, :y_mm, :z_mm]])),
            normals=permutedims(Matrix{Float64}(t[:, [:nx, :ny, :nz]])))
end

"""The table's height [mm]: the reconstruction's `table_z` attribute (the plate top in a render)."""
table_z_mm(path::AbstractString) = 1e3 * h5open(f -> read(attributes(f)["table_z"]), path)

"""
    to_surface(points, normals, x) -> Vector{Float64}

Distance [mm] from each column of `x` to the tangent plane of its nearest crossing (`points`, `normals`;
crossings with a NaN normal left out). Unlike the distance to the nearest crossing it has no floor from the
crossings' ~Δ spacing.
"""
function to_surface(points, normals, x)
    size(x, 2) == 0 && return Float64[]
    ok = vec(all(isfinite, normals; dims=1))
    P, N = Float64.(points[:, ok]), Float64.(normals[:, ok])
    nearest, _ = nn(KDTree(P), x)
    return [abs(dot(view(N, :, j), view(x, :, i) - view(P, :, j))) for (i, j) in enumerate(nearest)]
end

# v of each candidate from the cameras alone (no probe), as the fill's step 1 computes it on the current mesh.
function _camera_visibility(mesh, nodes, field)
    X = mesh.NodeList
    n̂ = smearFEM._boundary_normals(mesh, X, nodes)
    return first(smearFEM._visibility(GATE, MATCH, X[:, nodes], n̂, field, nothing, PARTIAL_PATCH))
end

# Under `edges=:curved` the mid-nodes (`mid`) are in no group: they follow their corners
# (v NaN) or the curving's own search (v 1), not the fill's matching. `mid` is all false under `:matched`.
_groups(v, camera_v, mid) = (; camera=(camera_v .== 1) .& .!mid, probe=(v .== 1) .& (camera_v .!= 1) .& .!mid,
                             between=(v .== 0.5) .& .!mid, unseen=(v .== 0) .& .!mid)

_median(x) = isempty(x) ? NaN : median(x)
_max(x) = isempty(x) ? NaN : maximum(x)
_p95(x) = isempty(x) ? NaN : quantile(x, 0.95)

"""
    step_measures(mdl, r, groups, step, X_before, probe, quality, seconds, contact) -> NamedTuple

One row of a run's table: the step's force and flags; the candidate nodes per group (`GROUPS`: how many, how
far they moved); how far the camera-matched nodes end from the measured surface (`to_surface`); how many
candidates end inside the indentor (NaN without a pose; mid-nodes the fill put on their chords counted
apart); the worst element and the elements inside out, at the quadrature points and at the monitor's 14 points
(`quality`, from `element_checks`), and the elements the Bézier check of det J cannot certify (an upper bound
on those inside out; the 14 points give a lower one); what the monitor, the remesh and, under `edges=:curved`, the curving's
limiter did; the flips of `improve_slivers!` (`flips`, a result of it, with `slivers_left`; `missing` without) and the
time of `volume_update!` and the flips together.
"""
function step_measures(mdl, r, groups, step, X_before, probe, quality, seconds, contact; flips=nothing)
    X = mdl.mesh.NodeList
    moved = vec(sqrt.(sum(abs2, X[:, r.nodes] - X_before[:, r.nodes]; dims=1)))
    gap = to_surface(step.points, step.normals, X[:, r.nodes[groups.camera]])
    world = smearFEM._probe_in_world(probe)
    chord = isnan.(r.v)
    in_probe(k) = isnothing(world) ? NaN :
                  Float64(count(smearFEM._inside_probe(world, X[:, r.nodes[k]]).inside))
    counts = NamedTuple(g => count(groups[g]) for (g, _, _) in GROUPS)
    move = NamedTuple(Symbol("moved_$(g)_$s") => f(moved[groups[g]])
                      for (g, _, _) in GROUPS for (s, f) in (("med", _median), ("max", _max)))
    return (; n=step.n,
            force_N=norm(step.wrench[1:3]) / 1e3,            # kg·mm/s² → N
            contact_perception=Int(step.contact),
            contact_used=Int(contact),
            counts...,
            move...,
            camera_to_surface_med=_median(gap), camera_to_surface_p95=_p95(gap),
            inside_indentor=in_probe(.!chord),
            inside_indentor_chords=in_probe(chord),
            worst_mean_ratio=minimum(quality.q),
            inverted=count(m -> !(m > 0), quality.q),       # NaN (non-finite nodes) counts too
            worst_mean_ratio_14=minimum(quality.q14),
            inverted_14=count(m -> !(m > 0), quality.q14),
            worst_bezier=minimum(quality.bezier),
            bezier_not_certified=count(m -> !(m > 0), quality.bezier),
            monitor_worst=r.quality.worst,
            monitor_bad=length(r.quality.bad),
            remesh_rounds=isnothing(r.remesh) ? 0 : r.remesh.rounds,
            remesh_moved=isnothing(r.remesh) ? 0 : length(r.remesh.moved),
            remesh_unresolved=isnothing(r.remesh) ? 0 : length(r.remesh.unresolved),
            curve_matched=isnothing(r.curve) ? missing : r.curve.matched,
            curve_acted=isnothing(r.curve) ? missing : length(r.curve.acted),
            curve_rounds=isnothing(r.curve) ? missing : r.curve.rounds,
            curve_flattened=isnothing(r.curve) ? missing : r.curve.flattened,
            curve_unresolved=isnothing(r.curve) ? missing : length(r.curve.unresolved),
            held=isnothing(r.stick) ? missing : r.stick.held,
            released=isnothing(r.stick) ? missing : r.stick.released,
            stick_moved_max=isnothing(r.stick) ? missing : r.stick.moved_max,
            flips=isnothing(flips) ? missing : flips.flips,
            slivers_left=isnothing(flips) ? missing : flips.slivers_left,
            ms=1e3 * seconds)
end

# Each element's mean ratio at the quadrature points (`q`, the check the runs had) and at the monitor's 14
# points (`q14`: corners, mid-edges, quadrature points), ≤ 0 = inside out; and its smallest Bézier coefficient
# of det J over its corner tet's (`bezier`, the curving limiter's measure), ≤ 0 = not certified.
element_checks(X, IEN, checks) = (; q=mesh_quality(X, IEN, checks.ΔN).mean_ratio,
                                  q14=mesh_quality(X, IEN, checks.Gs).mean_ratio,
                                  bezier=smearFEM._bezier_ratios(X, IEN, checks.o))

# The monitor's verdict per element of the mesh after the step: 0 fine, 1 bad after the step, 2 still bad after
# the remesh. The monitor spoke about the mesh as `volume_update!` left it (`ne_old` elements); `elem_map`
# (`improve_slivers!`) says which of those each element now is or replaces, and it takes their worst verdict.
function _guard(ne_old, monitor, remesh, elem_map=nothing)
    action = zeros(Int, ne_old)
    action[monitor.bad] .= 1
    isnothing(remesh) || (action[remesh.unresolved] .= 2)
    return isnothing(elem_map) ? action : [maximum(action[old]) for old in elem_map]
end

# One step of the ParaView series (`write_series`): the positions; point data v (NaN off the candidates), this
# step's move and the move since step 0; cell data the two checks and the monitor's verdict (`guard`, see
# `_guard`). The step keeps its own elements and candidates, which `improve_slivers!` changes.
function _scene_step(X, X_before, X0, nodes, v, quality, guard, IEN, stick=nothing)
    v_all = fill(NaN, size(X, 2))
    v_all[nodes] = v
    held = zeros(size(X, 2))                    # 1: held by the sticking rule after this step
    isnothing(stick) || isempty(stick.held) || (held[stick.held] .= 1.0)
    return (; X=copy(X), v=v_all, move=X - X_before, since_0=X - X0, held, quality..., guard, IEN=copy(IEN),
            nodes=copy(nodes))
end

# The step's elements inside out at either check (NaN counts as inside out), one row each.
_folds(n, quality) = [(; n, element=e, at_quadrature=!(quality.q[e] > 0), at_14=!(quality.q14[e] > 0))
                      for e in eachindex(quality.q) if !(quality.q[e] > 0 && quality.q14[e] > 0)]

# Untimed: the first call of volume_update! compiles it (seconds), so it runs once on a copy of the model,
# without and with contact, and every timed step is a steady one (run A and B alike).
function _warm_up(mdl, recon, probe_samples, edges, stick::Bool, slivers::Bool=false)
    pressed = something(findfirst(s -> s.contact == 1, recon.steps), 2)
    # with the rule, a second contact call holds nodes and so compiles the rule's moves too
    calls = ((recon.steps[2], false), (recon.steps[pressed], true), (recon.steps[pressed], true))
    state = stick ? StickState() : nothing
    for (step, contact) in (stick ? calls : calls[1:2])
        volume_update!(deepcopy(mdl), (; phi=step.phi, recon.grid); gate=GATE,
                       probe=(; probe_samples..., pose=step.probe_pose), contact, match=MATCH,
                       partial_patch=PARTIAL_PATCH, quality_threshold=QUALITY_FLOOR, edges, stick=state)
    end
    slivers && _warm_up_flips()
end

# The run's own first steps have no sliver, so the flip code is run once on a hand-made one (its own mesh and
# StickState): flips, the compaction, the remap of the rule's x0 and the quality recomputation compile here.
function _warm_up_flips()
    mdl = sliver_slab()
    stick = StickState()
    stick.x0, stick.held = copy(mdl.mesh.NodeList), falses(mdl.mesh.nNodes)
    flips = improve_slivers!(mdl; threshold=0.2, stick)
    flips.flips > 0 || error("the warm-up's sliver was not flipped: the compiled code is not the run's")
    smearFEM._remap_nodes(mdl.mesh.initial_state, flips, mdl.mesh)
    kinds = accepted_move_kinds()
    kinds == (:flip23, :flip32, :remove_edge) || error("the warm-up's moves were $kinds")
end

"""
    run_fill(mesh, recon; probe_samples, use_contact, frames=SECTION_FRAMES, edges=:matched, stick=false,
             slivers=nothing) -> (; rows, snapshots, scene, folds)

Carry `mesh` (step 0's, not changed) through every later step of `recon` (`read_perception_steps`) with
`volume_update!` (with `edges` as given); the contact flag is perception's when `use_contact`, else
off. With `slivers` (a threshold) `improve_slivers!` follows every `volume_update!`; the mesh's elements and
nodes then change from step to step: every per-node array is carried over to the new nodes, an added mid-node
starting at the mean of its corners', and the scene, the snapshots and the folds use each step's own mesh.
Stops at a step that inverts an element at its quadrature points or leaves a non-finite one (`@error`).
`snapshots[n]` keeps the nodes, candidates, groups, boundary faces, crossings and probe pose of the `frames`;
`scene` has one entry per step from step 0 (`_scene_step`, for `write_series`), `folds` the elements inside out
at either check (numbered in that step's mesh).
"""
function run_fill(mesh, recon; probe_samples, use_contact::Bool, frames=SECTION_FRAMES,
                  edges::Symbol=:matched, stick::Bool=false, slivers::Union{Nothing,Real}=nothing)
    λ, μ = lame_parameters(1.0, 0.3)
    mdl = LinearElasticity(; mesh=deepcopy(mesh), λ, μ)
    o = smearFEM._orientation(mdl.mesh.NodeList, mdl.mesh.IEN, get_volume_basis_functions(mdl.mesh)[2])
    checks = (; ΔN=BasisFunctionCache(mdl.mesh).ΔN, Gs=smearFEM._tet2_jacobian_gradients(), o)
    nodes = unique(vec(mdl.mesh.IEN_free))            # volume_update!'s default candidates, same order
    mid = edges == :matched ? falses(length(nodes)) : in.(nodes, Ref(Set(vec(mdl.mesh.IEN[5:10, :]))))
    _warm_up(mdl, recon, probe_samples, edges, stick, !isnothing(slivers))
    state = stick ? StickState() : nothing
    smearFEM._interior_solver(mdl, nodes; interior=:elastic, β_table=0.0)   # first factorization, untimed
    rows = NamedTuple[]
    snapshots = Dict{Int,NamedTuple}()
    X0 = copy(mdl.mesh.NodeList)
    quality = element_checks(X0, mdl.mesh.IEN, checks)
    scene = [_scene_step(X0, X0, X0, nodes, fill(NaN, length(nodes)), quality,
                         zeros(Int, size(mdl.mesh.IEN, 2)), mdl.mesh.IEN)]
    folds = _folds(recon.steps[1].n, quality)
    for step in recon.steps[2:end]
        X_before = copy(mdl.mesh.NodeList)
        field = (; phi=step.phi, recon.grid)
        camera_v = _camera_visibility(mdl.mesh, nodes, field)
        probe = (; probe_samples..., pose=step.probe_pose)
        contact = use_contact && step.contact == 1
        ne_old = size(mdl.mesh.IEN, 2)
        seconds = @elapsed begin
            r = volume_update!(mdl, field; gate=GATE, probe, contact, match=MATCH, partial_patch=PARTIAL_PATCH,
                               quality_threshold=QUALITY_FLOOR, edges, stick=state)
            flips = isnothing(slivers) ? nothing : improve_slivers!(mdl; threshold=slivers, stick=state)
        end
        r.nodes == nodes || error("volume_update! took other candidates than the free surface")
        changed = !isnothing(flips) && !isnothing(flips.node_map)
        if changed        # the nodes keep their order: boundary nodes are never dropped
            X_before = smearFEM._remap_nodes(X_before, flips, mdl.mesh)
            X0 = smearFEM._remap_nodes(X0, flips, mdl.mesh)
            nodes = flips.node_map[nodes]
            r = merge(r, (; nodes))
        end
        groups = _groups(r.v, camera_v, mid)
        quality = element_checks(mdl.mesh.NodeList, mdl.mesh.IEN, checks)
        row = step_measures(mdl, r, groups, step, X_before, probe, quality, seconds, contact; flips)
        push!(rows, row)
        guard = _guard(ne_old, r.quality, r.remesh, changed ? flips.elem_map : nothing)
        push!(scene, _scene_step(mdl.mesh.NodeList, X_before, X0, nodes, r.v, quality, guard, mdl.mesh.IEN, state))
        append!(folds, _folds(step.n, quality))
        step.n in frames && (snapshots[step.n] = (; X=copy(mdl.mesh.NodeList), r.nodes, groups,
                                                    faces=hcat(mdl.mesh.IEN_free, mdl.mesh.IEN_bottom),
                                                    points=copy(step.points), pose=copy(step.probe_pose)))
        if row.inverted > 0
            @error "step $(step.n): $(row.inverted) elements inverted or not finite " *
                   "(worst mean ratio $(row.worst_mean_ratio)); run stopped"
            break
        end
    end
    folds = isempty(folds) ? DataFrame(n=Int[], element=Int[], at_quadrature=Bool[], at_14=Bool[]) :
                             DataFrame(folds)
    return (; rows=DataFrame(rows), snapshots, scene, folds)
end

"""
    write_series(dir, scene, steps)

A run's ParaView series in `dir/vtkFiles/`: `fill.pvd` (the mesh per step, `scene` from `run_fill`: each step with
its own elements, which `improve_slivers!` changes; its cell field `element` numbers them) and
`crossings.pvd` (the same steps' zero crossings and normals). Open them with `fill_view.py`; `main` adds
`phi.pvd` (`write_field_series`).
"""
function write_series(dir, scene, steps)
    shown = steps[eachindex(scene)]                   # a stopped run has fewer steps than the recording
    # the series' time is the index from 0; fill_view.py's --step must be the n of run_<A|B>.csv and folds
    [s.n for s in shown] == 0:(length(shown) - 1) ||
        throw(ArgumentError("the steps are not numbered 0, 1, 2, …: the series' times would not be their n"))
    write_scene(dir, [s.X for s in scene], [s.IEN for s in scene], 3, nothing; element_shape=:Tet, basis_order=2, name="fill",
                point_fields=(; v=[s.v for s in scene], move=[s.move for s in scene],
                              move_since_0=[s.since_0 for s in scene], held=[s.held for s in scene]),
                cell_fields=(; mean_ratio=[s.q for s in scene], mean_ratio_14=[s.q14 for s in scene],
                             bezier=[s.bezier for s in scene], guard=[s.guard for s in scene],
                             element=[collect(axes(s.IEN, 2)) for s in scene]))
    write_point_series(dir, [s.points for s in shown], [s.normals for s in shown])
end

"""
    step0_report(mesh; floor=QUALITY_FLOOR) -> NamedTuple

The step-0 mesh's elements below the monitor's `floor` (mean ratio at the quadrature points) and its surface
slivers: elements with all four corners on the boundary, which cannot follow a move of the surface (element
1766 of the 3415-node mesh, 0.13, made the old guard hold its neighbour back until it folded).
"""
function step0_report(mesh; floor=QUALITY_FLOOR)
    q = mesh_quality(mesh.NodeList, mesh.IEN, BasisFunctionCache(mesh).ΔN).mean_ratio
    on_boundary = falses(mesh.nNodes)
    on_boundary[vec(mesh.IEN_free)] .= true
    on_boundary[vec(mesh.IEN_bottom)] .= true
    flat = [e for e in axes(mesh.IEN, 2) if all(on_boundary[mesh.IEN[1:4, e]])]
    low = findall(m -> !(m >= floor), q)              # NaN (non-finite nodes) counts too
    worst(es) = isempty(es) ? "none" :
                "worst $(round(minimum(q[es]), digits=3)) (element $(es[argmin(q[es])]))"
    @info "step-0 mesh: $(length(low)) elements below the floor $floor, $(worst(low)); $(length(flat)) " *
          "with all four corners on the surface, $(worst(flat))"
    return (; below_floor=low, surface_slivers=flat, quality=q)
end

"""
    timing_summary(ms; budget=BUDGET_MS) -> NamedTuple

Time per step against the budget of one perception step: the first step and the median, 95th percentile and
maximum over all steps, and how many steps took longer than `budget` ms (`run_fill` compiles and factorizes
before its timed loop, so the first step is a steady one too).
"""
timing_summary(ms; budget=BUDGET_MS) =
    (; steps=length(ms), first_ms=first(ms), median_ms=median(ms), p95_ms=quantile(ms, 0.95),
     max_ms=maximum(ms), over_budget=count(>(budget), ms), budget_ms=budget)

# Where the plane x = x_c cuts the faces (corner nodes, rows 1:3 of the face connectivity): segments in
# (y, z), NaN-separated for one plot series.
function _section_segments(X, faces, x_c)
    y, z = Float64[], Float64[]
    for f in axes(faces, 2)
        corners = faces[1:3, f]
        cut = Vector{Float64}[]
        for (i, j) in ((1, 2), (2, 3), (3, 1))
            a, b = X[:, corners[i]], X[:, corners[j]]
            (a[1] - x_c) * (b[1] - x_c) < 0 || continue
            t = (x_c - a[1]) / (b[1] - a[1])
            push!(cut, a + t * (b - a))
        end
        length(cut) == 2 || continue
        append!(y, [cut[1][2], cut[2][2], NaN])
        append!(z, [cut[1][3], cut[2][3], NaN])
    end
    return (; y, z)
end

"""
    plot_section(snap, probe_samples, x_c; title, path, slab, near=2.0)

Cross-section x = `x_c` of one step: the mesh's boundary after the update (`snap.faces`), the measured crossings and the
indentor's samples within `slab` mm of the plane, the candidate nodes within `near` mm of it by group.
"""
function plot_section(snap, probe_samples, x_c; title, path, slab, near=2.0)
    plt = plot(; aspect_ratio=:equal, xlabel="y [mm]", ylabel="z [mm]", title, legend=:outerbottom,
               legend_column=3, size=(700, 680), titlefontsize=10)
    s = _section_segments(snap.X, snap.faces, x_c)
    plot!(plt, s.y, s.z; color=:black, lw=1, label="mesh boundary after the update")
    keep = abs.(snap.points[1, :] .- x_c) .< slab
    scatter!(plt, snap.points[2, keep], snap.points[3, keep]; ms=1.5, msw=0, color=:gray55,
             label="measured crossings")
    probe = snap.pose[1:3, 1:3] * probe_samples.points .+ snap.pose[1:3, 4]
    keep = abs.(probe[1, :] .- x_c) .< slab
    scatter!(plt, probe[2, keep], probe[3, keep]; ms=1.5, msw=0, color="#92c5de", label="indentor")
    for (g, label, colour) in GROUPS
        nodes = snap.nodes[snap.groups[g] .& (abs.(snap.X[1, snap.nodes] .- x_c) .< near)]
        scatter!(plt, snap.X[2, nodes], snap.X[3, nodes]; ms=3, msw=0, color=colour, label="nodes $label")
    end
    savefig(plt, path)
    return path
end

"""
    plot_steps(runs, path)

The runs' tables over the steps (`runs`: name => DataFrame): force, node counts per group, how far nodes
moved, camera-matched nodes to the measured surface, nodes inside the indentor, worst element, time. PDF and
PNG.
"""
function plot_steps(runs, path)
    longest = argmax(nrow, last.(runs))          # the force does not depend on the run
    style = Dict(name => (i == 1 ? :solid : :dash) for (i, (name, _)) in enumerate(runs))
    panel(ylabel) = plot(; xlabel="step", ylabel, legend=:outertopright, guidefontsize=8, legendfontsize=7)
    force = panel("|F| [N]")
    plot!(force, longest.n, longest.force_N; color=:black, label="force (k = 1 N/mm: = overlap mm)")
    counts, moved, gap, inside, quality, time = (panel(l) for l in
        ("nodes", "moved median [mm]", "to the surface [mm]", "inside indentor", "worst mean ratio", "ms"))
    for (name, t) in runs, (g, label, colour) in GROUPS
        plot!(counts, t.n, t[!, g]; color=colour, ls=style[name], label="$name $label")
        plot!(moved, t.n, t[!, "moved_$(g)_med"]; color=colour, ls=style[name], label="$name $label")
    end
    for (name, t) in runs
        plot!(gap, t.n, t.camera_to_surface_med; color=:black, ls=style[name], label="$name median")
        plot!(gap, t.n, t.camera_to_surface_p95; color=:gray50, ls=style[name], label="$name p95")
        plot!(inside, t.n, t.inside_indentor; color="#2166ac", ls=style[name], label=name)
        plot!(quality, t.n, t.worst_mean_ratio; color=:black, ls=style[name], label=name)
        plot!(time, t.n, t.ms; color=:black, ls=style[name], label=name)
    end
    plt = plot(force, counts, moved, gap, inside, quality, time; layout=(7, 1), size=(900, 1700),
               left_margin=5Plots.mm)
    savefig(plt, path * ".pdf")
    savefig(plt, path * ".png")
    return path
end

"""
    read_saved_mesh(dir, phi, grid; elem_size, conform=true) -> MeshgridObserved

The mesh `mesh_from_field(phi, grid; conform, elem_size, out_dir=dir)` made before, read from its
`observed.msh` instead of meshed again (Gmsh's mesh can depend on the folder). The file holds the mesh before
conform, so with `conform` its boundary nodes go onto `phi`'s crossings again, as in `mesh_from_field`.
"""
function read_saved_mesh(dir, phi, grid; elem_size, conform=true)
    path = joinpath(dir, "observed.msh")
    isfile(path) || error("no observed.msh in $dir")
    # a copy of mesh_from_field's read-and-conform tail (src/fem/meshes/mesh_observed.jl): keep them in step
    n_free = count(l -> occursin("\"Patch", l), eachline(path))
    NodeList, IEN, faces, nNodes, sets, ne = smearFEM._get_mesh_data(path; mesh_order=2, mesh_dim=3,
        body_group="Volume", body_dim=3, face_groups=["Bottom", "Free", ["Patch$i" for i in 1:n_free]...],
        node_set_groups=["Bottom", "Free"])
    conform && smearFEM._conform_to_observations!(NodeList, IEN, faces[3:end], unique(vec(faces[1])),
                                                  zero_crossings(phi, grid)...; delta=grid.delta)
    return MeshgridObserved(NodeList=NodeList, IEN=IEN, IEN_bottom=faces[1], IEN_free=faces[2],
        ID=smearFEM._dof_ids(3, nNodes), basis_order=2, nNodes=nNodes, ne=ne, bottom_nodes=sets[1],
        free_nodes=sets[2], effect_elem_sze=Float64(elem_size))
end

const RENDER_USAGE = "usage: render_fill.jl <recon.h5> <indentor_samples.csv> <out_dir> [elem_size_mm] " *
                     "[--mesh=DIR] [--no-conform] [--edges=E] [--stick] [--slivers=D]"

function main(args)
    flags, positional = filter(startswith("--"), args), filter(!startswith("--"), args)
    known(f) = f in ("--no-conform", "--stick") ||
               any(startswith(f, "--$o=") for o in ("mesh", "edges", "slivers"))
    all(known, flags) && length(positional) in (3, 4) || error(RENDER_USAGE)
    option(name) = (i = findlast(startswith("--$name="), flags);
                    isnothing(i) ? nothing : split(flags[i], '='; limit=2)[2])
    mesh_dir, conform = option("mesh"), !("--no-conform" in flags)
    edges = Symbol(something(option("edges"), "matched"))
    edges in (:matched, :curved) ||
        error("--edges must be matched or curved, got $edges")
    slivers = isnothing(option("slivers")) ? nothing : parse(Float64, option("slivers"))
    recon_path, samples_path, out_dir = positional[1:3]
    elem_size = length(positional) == 4 ? parse(Float64, positional[4]) : ELEM_SIZE
    mkpath(out_dir)
    recon = read_perception_steps(recon_path)
    probe_samples = read_probe_samples(samples_path)
    table_z = table_z_mm(recon_path)
    s0, s1 = recon.steps[1], recon.steps[2]
    shift = to_surface(s0.points, s0.normals, Float64.(s1.points))
    t_mesh = @elapsed mesh = if isnothing(mesh_dir)
        mesh_from_field(s0, recon.grid; table_z, elem_size, conform,
                        out_dir=mkpath(joinpath(out_dir, "mesh")))
    else
        read_saved_mesh(mesh_dir, s0.phi, recon.grid; elem_size, conform)
    end
    @info "step-0 mesh$(isnothing(mesh_dir) ? "" : " read from $mesh_dir"), conform $conform, " *
          "edges $edges, stick $("--stick" in flags), slivers $slivers: " *
          "$(mesh.nNodes) nodes, $(size(mesh.IEN, 2)) elements, $(round(t_mesh, digits=1)) s"
    step0_report(mesh)
    base = mesh.NodeList[1, unique(vec(mesh.IEN_bottom))]
    x_c = (minimum(base) + maximum(base)) / 2     # through the middle of the dough's footprint
    runs = Pair{String,DataFrame}[]
    timing = NamedTuple[]
    for (name, use_contact) in (("A", true), ("B", false))
        res = run_fill(mesh, recon; probe_samples, use_contact, edges, stick="--stick" in flags, slivers)
        CSV.write(joinpath(out_dir, "run_$name.csv"), res.rows)
        CSV.write(joinpath(out_dir, "folds_$name.csv"), res.folds)
        write_series(joinpath(out_dir, "series_$name"), res.scene, recon.steps)
        write_field_series(joinpath(out_dir, "series_$name"), recon; steps=length(res.scene))
        flag = use_contact ? "contact from perception" : "contact forced off"
        for (n, snap) in sort(collect(res.snapshots); by=first)
            plot_section(snap, probe_samples, x_c; slab=0.5 * recon.grid.delta,
                         title="run $name ($flag), step $n, x = $(round(x_c, digits=1)) mm",
                         path=joinpath(out_dir, "section_$(name)_$(lpad(n, 3, '0')).png"))
        end
        r1 = first(res.rows)
        mm(x) = round(x, digits=3)
        @info "run $name step 1 check: camera-matched nodes moved median $(mm(r1.moved_camera_med)), max " *
              "$(mm(r1.moved_camera_max)) mm; step 1's crossings to step 0's surface: median " *
              "$(mm(median(shift))), p95 $(mm(quantile(shift, 0.95))) mm"
        t = timing_summary(res.rows.ms)
        push!(timing, (; run=name, t...))
        ms(x) = round(x, digits=1)
        @info "run $name: $(t.steps) steps; ms per step: first $(ms(t.first_ms)), median " *
              "$(ms(t.median_ms)), p95 $(ms(t.p95_ms)), max $(ms(t.max_ms)); $(t.over_budget) over " *
              "$(t.budget_ms) ms"
        push!(runs, name => res.rows)
    end
    CSV.write(joinpath(out_dir, "timing.csv"), DataFrame(timing))
    plot_steps(runs, joinpath(out_dir, "steps"))
    return runs
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
