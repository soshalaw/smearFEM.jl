# Prototype: move an interior corner by a linear program instead of Laplacian smoothing (connectivity unchanged).
# With its neighbours held, the determinant of each corner tet around node `a` is affine in a's position, so the
# nodes that keep every tet valid form a convex polyhedron; the LP picks the point whose smallest tet height is
# largest (Freitag & Plassmann 2000). `use_lp_smoothing!()` swaps it in for smearFEM._smooth_node!.
#
# usage (replays every step with the LP, CSV on stdout; JuMP and HiGHS live in lp_env, not in the package):
#   JULIA_LOAD_PATH="@:<this dir>/lp_env:@stdlib" julia -O3 --threads=auto --project=<repo> lp_untangle.jl
#       <field.h5> <indentor_samples.csv> <trajectory.csv> <mesh_dir> <N|all|monitored=N> [matched|curved]
using JuMP, HiGHS
include(joinpath(@__DIR__, "trace_fold.jl"))

const LP_RADIUS = 2.0     # mm, box round the node: keeps the LP bounded and the move local

corner_det(Y, IEN, e) = smearFEM._jacobian_det_norm(Y, IEN, e, smearFEM._CORNER_GRADIENTS)[1]

# Orientation-signed corner-tet determinant of element e as an affine function of node a: (d0, g) with
# d(x) = d0 + g·(x - x0). Exact, so three finite-difference evaluations are enough.
function affine_det(Y, a, e, IEN)
    x0 = Y[:, a]
    d0 = corner_det(Y, IEN, e)
    g = map(1:3) do k
        Y[k, a] = x0[k] + 1.0
        d = corner_det(Y, IEN, e)
        Y[k, a] = x0[k]
        d - d0
    end
    return d0, g
end

"""
    lp_best_point(Y, a, elems, IEN, o; radius=LP_RADIUS) -> (; dx, t)

The shift `dx` of corner `a` (inside a box of ±`radius`) that maximises the smallest height `t`, over its tets
`elems`, above their opposite faces (height = o·det / |∇det|); `t` > 0: a valid place for `a` exists with its
neighbours held. `nothing` if the solver does not return an optimum.
"""
function lp_best_point(Y::Matrix{Float64}, a::Int, elems::Vector{Int}, IEN::AbstractMatrix{Int}, o::Float64;
                       radius::Real=LP_RADIUS)
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, -radius <= dx[1:3] <= radius)
    @variable(model, t)
    for e in elems
        d0, g = affine_det(Y, a, e, IEN)
        @constraint(model, o * (d0 + sum(g .* dx)) / sqrt(sum(abs2, g)) >= t)
    end
    @objective(model, Max, t)
    optimize!(model)
    termination_status(model) == OPTIMAL || return nothing
    return (; dx=value.(dx), t=value(t))
end

"""
    lp_move_node!(Y, a, elems, IEN, o; radius=LP_RADIUS) -> Bool

Moves corner `a` of `Y` to `lp_best_point`, only if the worst corner-tet mean ratio of `elems` rises, as
`_smooth_node!` does. True if it moved.
"""
function lp_move_node!(Y::Matrix{Float64}, a::Int, elems::Vector{Int}, IEN::AbstractMatrix{Int}, o::Float64;
                       radius::Real=LP_RADIUS)
    best = lp_best_point(Y, a, elems, IEN, o; radius)
    isnothing(best) && return false
    x0 = Y[:, a]
    worst() = minimum(e -> smearFEM._corner_quality(Y, IEN, e, o), elems)
    before = worst()
    Y[:, a] = x0 + best.dx
    worst() > before && return true
    Y[:, a] = x0
    return false
end

"""
    lp_report(t; radius=6.0)

For each bad element after the raw step `t` (`trace_step`) and each of its interior corners: how many elements
the corner has, its smallest height now, and the best the LP can reach with the neighbours held (t* <= 0: no valid
place for that node alone).
"""
function lp_report(t; radius::Real=6.0)
    IEN = t.mesh.IEN
    Gq, Gs = get_volume_basis_functions(t.mesh)[2], smearFEM._tet2_jacobian_gradients()
    o = smearFEM._orientation(t.X_before, IEN, Gq)
    q_before = smearFEM._element_quality!(zeros(size(IEN, 2)), nothing, t.X_before, IEN, Gq, Gs, o)
    bad = smearFEM._bad_elements(t.X_after, IEN, Gq, Gs, o, q_before, QUALITY_FLOOR).bad
    boundary = falses(size(t.X_after, 2))
    for f in smearFEM._boundary_faces(t.mesh)
        boundary[f.nodes] .= true
    end
    for e in bad
        interior = filter(a -> !boundary[a], IEN[1:4, e])
        negative = findall(G -> (d_f = smearFEM._jacobian_det_norm(t.X_after, IEN, e, G); o * d_f[1] <= 0), Gs)
        line = "element $e: $(4 - length(interior)) surface corners, ratio at the 14 points " *
               "$(round(worst_ratio(t.X_after, IEN, e, Gs, o), digits=3)) (negative at $negative; 1-4 corners, 5-10 " *
               "mid-edges), its corner tet (straight edges) $(round(smearFEM._corner_quality(t.X_after, IEN, e, o), digits=3))"
        # Which mid-nodes bend it: straighten the interior ones, or the surface ones, and check the 14 points again
        straight(which) = (Y = copy(t.X_after);
                           for (ia, im, ib) in smearFEM._TET_EDGES
                               m = IEN[im, e]
                               which(boundary[m]) && (Y[:, m] = (Y[:, IEN[ia, e]] + Y[:, IEN[ib, e]]) / 2)
                           end;
                           round(worst_ratio(Y, IEN, e, Gs, o), digits=3))
        line *= "; interior mid-nodes straight: $(straight(b -> !b)), surface mid-nodes straight: $(straight(b -> b))"
        for a in interior
            Y = copy(t.X_after)
            els = [k for k in axes(IEN, 2) if a in view(IEN, 1:4, k)]
            now = minimum(k -> o * corner_det(Y, IEN, k) / sqrt(sum(abs2, affine_det(Y, a, k, IEN)[2])), els)
            best = lp_best_point(Y, a, els, IEN, o; radius)
            ratio_now = minimum(k -> smearFEM._corner_quality(Y, IEN, k, o), els)
            if !isnothing(best)
                Y[:, a] += best.dx
                ratio_moved = minimum(k -> smearFEM._corner_quality(Y, IEN, k, o), els)
                accept = ratio_moved > ratio_now ? "accepted" : "REFUSED by the mean-ratio rule"
                line *= "; [corner $a: worst mean ratio $(round(ratio_now, digits=3)) -> $(round(ratio_moved, digits=3)), $accept]"
            end
            line *= "; interior corner $a ($(length(els)) elements): height now $(round(now, digits=3)) mm, " *
                    "LP best " * (isnothing(best) ? "none" : "$(round(best.t, digits=3)) mm after a $(round(norm(best.dx), digits=2)) mm move")
        end
        println(line)
    end
end

# Replaces the Laplacian move; same signature as smearFEM._smooth_node! (the ring is not needed).
function use_lp_smoothing!()
    Core.eval(smearFEM, :(_smooth_node!(Y::Matrix{Float64}, a::Int, elems::Vector{Int}, ring::Vector{Int},
                                       IEN::AbstractMatrix{Int}, o::Float64) =
        $(@__MODULE__).lp_move_node!(Y, a, elems, IEN, o)))
end

"""
    trace_step_monitored(mesh, grid, steps, probe_samples, N; edges, slivers=nothing) -> NamedTuple

Replays steps 2…N with the monitor and the remesh on, step N included. Like `trace_step` (mesh, X_before, X_after,
step) plus the step's `volume_update!` result `r`; `X_after` is the mesh after the remesh. With `slivers`
(a threshold) `improve_slivers!` follows every step and `X_before` is carried to the new nodes (`r` keeps the
numbering from before the flips).
"""
function trace_step_monitored(mesh, grid, steps, probe_samples, N::Int; edges::Symbol=:matched, slivers=nothing)
    λ, μ = lame_parameters(1.0, 0.3)
    mdl = LinearElasticity(; mesh=deepcopy(mesh), λ, μ)
    local X_before, r
    for step in steps[2:N]
        X_before = copy(mdl.mesh.NodeList)
        r = volume_update!(mdl, (; phi=step.phi, grid); gate=GATE, probe=(; probe_samples..., pose=step.probe_pose),
                           contact=step.contact == 1, match=MATCH, partial_patch=PARTIAL_PATCH,
                           quality_threshold=QUALITY_FLOOR, edges)
        isnothing(slivers) && continue
        flips = improve_slivers!(mdl; threshold=slivers)
        X_before = smearFEM._remap_nodes(X_before, flips, mdl.mesh)
    end
    return (; mesh=mdl.mesh, X_before, X_after=copy(mdl.mesh.NodeList), r, step=steps[N])
end

if abspath(PROGRAM_FILE) == @__FILE__
    use_lp_smoothing!()
    flags = filter(startswith("--slivers="), ARGS)
    args = filter(!startswith("--"), ARGS)
    slivers = isempty(flags) ? nothing : parse(Float64, split(last(flags), "=")[2])
    # <N> traces step N (monitor off there) and reports what the LP can do for its bad elements; `all` replays
    if args[5] == "all"
        Base.invokelatest(trace_main, ARGS)    # new world age: sees the swapped method
    elseif startswith(args[5], "monitored=")   # monitored=N: step N with the LP rounds on too
        field, probe_samples = read_stl_field(args[1]), read_probe_samples(args[2])
        r = median(norm.(eachcol(probe_samples.points)))
        steps = trajectory_steps(field, read_trajectory(args[3]), r)
        mesh = read_saved_mesh(args[4], field.phi, field.grid; elem_size=ELEM_SIZE)
        edges = Symbol(length(args) == 6 ? args[6] : "matched")
        N = parse(Int, split(args[5], "=")[2])
        t = Base.invokelatest(trace_step_monitored, mesh, field.grid, steps, probe_samples, N; edges, slivers)
        rm = t.r.remesh
        println("step $N: monitor bad $(length(t.r.quality.bad)), remesh " *
                (isnothing(rm) ? "not tripped" : "rounds $(rm.rounds), moved $(length(rm.moved)) nodes, unresolved $(length(rm.unresolved))"))
        println("--- LP report (after the rounds)")
        Base.invokelatest(lp_report, t)
    else
        Base.invokelatest(trace_main, ARGS)
        field, probe_samples = read_stl_field(args[1]), read_probe_samples(args[2])
        r = median(norm.(eachcol(probe_samples.points)))
        steps = trajectory_steps(field, read_trajectory(args[3]), r)
        mesh = read_saved_mesh(args[4], field.phi, field.grid; elem_size=ELEM_SIZE)
        edges = Symbol(length(args) == 6 ? args[6] : "matched")
        println("--- LP report")
        Base.invokelatest(lp_report, Base.invokelatest(trace_step, mesh, field.grid, steps, probe_samples,
                                                       parse(Int, args[5]); edges, slivers))
    end
end
