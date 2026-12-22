# The planner of the gripper-letters demo: one pinch at a time, chosen by the FE model. Candidates (angle,
# offset, closing) are ranked by a kinematic pre-score from the top-view shadow alone, the best K are run on a
# coarse model of the current shape, and the one with the best predicted IoU is executed on the finer plant.
# `sculpt` repeats that until no candidate improves the match by `min_gain`. Needs gripper.jl and outline.jl.

"""
    candidates(sh, raster, centre; θs=0:22.5:157.5, ds=(2.0, 4.0, 6.0), s_step=4.0) -> Vector{PinchAction}

The pinches to consider for the shadow `sh`: every angle in θs, every closing in ds, and offsets s (from
`centre` along e⊥) on a grid of `s_step` over the shadow's extent along e⊥.
"""
function candidates(sh::BitMatrix, raster::Raster, centre::AbstractVector; θs=0:22.5:157.5,
                    ds=(2.0, 4.0, 6.0), s_step=4.0)
    xs, ys = _centres(raster)
    idx = findall(sh)
    out = PinchAction[]
    for θ in θs
        n = (-sind(θ), cosd(θ))
        proj = [(xs[I[1]] - centre[1]) * n[1] + (ys[I[2]] - centre[2]) * n[2] for I in idx]
        lo, hi = extrema(proj)
        for k in ceil(Int, lo / s_step):floor(Int, hi / s_step), d in ds
            push!(out, PinchAction(Float64(θ), k * s_step + 0.0, Float64(d)))
        end
    end
    return out
end

"""
    prescore(a, sh, target_mask, raster, g, centre) -> Float64

The kinematic score of pinch `a` from the shadow alone: each finger sweeps a band of half-width `g.width/2`
around the line, from the shadow's first pixel along ±e inward by d; score = (swept pixels of the shadow
outside the target − swept pixels of the target) × h² (mm²).
"""
function prescore(a::PinchAction, sh::BitMatrix, target_mask::BitMatrix, raster::Raster, g::Gripper,
                  centre::AbstractVector)
    xs, ys = _centres(raster)
    e, n = (cosd(a.θ), sind(a.θ)), (-sind(a.θ), cosd(a.θ))
    band = Tuple{Float64, Int, Int}[]
    for j in axes(sh, 2), i in axes(sh, 1)
        u, v = xs[i] - centre[1], ys[j] - centre[2]
        abs(u * n[1] + v * n[2] - a.s) <= g.width / 2 && push!(band, (u * e[1] + v * e[2], i, j))
    end
    ts = [t for (t, i, j) in band if sh[i, j]]
    isempty(ts) && return -Inf
    tA, tB = extrema(ts)
    score = 0
    for (t, i, j) in band
        (t <= tA + a.d || t >= tB - a.d) || continue
        score += (sh[i, j] && !target_mask[i, j]) - target_mask[i, j]
    end
    return score * raster.h^2
end

_iou_to(sh, target::Symbol, raster) = match_score(sh, target, raster)[1]
_iou_to(sh, target::BitMatrix, raster) = match_score(sh, target, raster)[1]

# The target as a mask aligned with the shadow (a letter at its best shift; a mask as it is).
function _target_mask(target::Symbol, sh, raster)
    _, shift, scale = match_score(sh, target, raster)
    return letter_mask(target, raster; shift, scale)
end
_target_mask(target::BitMatrix, sh, raster) = target

function _snapshot(m::Stokes)
    return (copy(m.mesh_u.initial_state), copy(m.mesh_p.initial_state), copy(m.mesh_x.initial_state))
end
function _restore!(m::Stokes, s)
    update_initial_state!(m.mesh_u, s[1])
    update_initial_state!(m.mesh_p, s[2])
    update_initial_state!(m.mesh_x, s[3])
    return m
end

"""
    evaluate(model, a, g, centre, target, raster; elem_size=4.0, Δ=1.0, stop_quality=0.15, max_remesh=4)
        -> NamedTuple

Run pinch `a` on `model` (remeshing while deforming at `elem_size`, Δ, at most `max_remesh` times) and score
the end shape against the target (a letter `Symbol` or a mask on `raster`). Returns `(; iou, res, ok)`; a
pinch that cannot be placed, folds past the remeshes or throws is `ok = false`. `model` is left in its stored
state.
The remesh limit is low on purpose: a pinch the coarse model cannot follow (a finger edge cutting through
faces between nodes keeps overrunning interior nodes, remesh after remesh) is dropped fast.
"""
function evaluate(model::Stokes, a::PinchAction, g::Gripper, centre::AbstractVector, target, raster::Raster;
                  elem_size=4.0, Δ=1.0, stop_quality=0.15, max_remesh=4)
    snap = _snapshot(model)
    try
        r = run_pinch(model, g, a, centre; stop_quality, elem_size, Δ, max_remesh)
        r === nothing && return (; iou=NaN, res=nothing, ok=false)
        iou = _iou_to(shadow(r.model, r.frames[end], raster), target, raster)
        return (; iou, res=r, ok=isfinite(iou) && !r.res.folded)
    catch err
        err isa InterruptException && rethrow()
        @warn "candidate θ $(a.θ)° s $(a.s) d $(a.d) failed: $(sprint(showerror, err))"
        return (; iou=NaN, res=nothing, ok=false)
    finally
        _restore!(model, snap)
    end
end

"""
    plan_pinch(plant, Xplant, target, g; planner_elem=4.0, Δ=1.0, K=12, raster=body_raster(Xplant),
               exclude=Set()) -> (best, log)

Choose the next pinch for the plant at shape Xplant: remesh the shape once at planner resolution, pre-score
every candidate, run the best K on that model and return `best = (; θ, s, d, action, centre, iou_pred)` (the
best predicted IoU with the target, a letter `Symbol` or a mask on `raster`) and one log row per evaluated
candidate (`θ, s, d, prescore, rank_pre, iou_pred, ok`). `best` is `nothing` when no candidate ran.
Candidates whose `(θ, s, d)` is in `exclude` are left out.
"""
function plan_pinch(plant::Stokes, Xplant::AbstractMatrix, target, g::Gripper; planner_elem=4.0, Δ=1.0, K=12,
                    eval_remesh=4, cand=(;), per_angle=typemax(Int),
                    raster::Raster=body_raster(Xplant), exclude=Set())
    sh = shadow(plant, Xplant, raster)
    centre = mask_centroid(sh, raster)
    tmask = _target_mask(target, sh, raster)
    cs = [c for c in candidates(sh, raster, centre; cand...) if (c.θ, c.s, c.d) ∉ exclude]
    scores = [prescore(c, sh, tmask, raster, g, centre) for c in cs]
    order = sortperm(scores; rev=true)
    # at most per_angle candidates per closing direction: on a fine grid the best pre-scores are the same
    # pinch at neighbouring offsets, and K of them would try one idea K times
    taken = Dict{Float64, Int}()
    order = filter(k -> (taken[cs[k].θ] = get(taken, cs[k].θ, 0) + 1) <= per_angle, order)
    log = NamedTuple[]
    # Gmsh's in-process mesher can fail on a shape (seen: no table face on a dented A); try a finer field once
    model = nothing
    for δ in (Δ, 0.8Δ)
        try
            model = remesh(plant, Xplant; elem_size=planner_elem, Δ=δ)
            break
        catch err
            err isa InterruptException && rethrow()
            @warn "planner remesh at Δ $δ failed: $(sprint(showerror, err))"
        end
    end
    model === nothing && return nothing, log
    best = nothing
    for (rank, k) in enumerate(order[1:min(K, length(order))])
        a = cs[k]
        ev = evaluate(model, a, g, centre, target, raster; elem_size=planner_elem, Δ, max_remesh=eval_remesh)
        push!(log, (; θ=a.θ, s=a.s, d=a.d, prescore=scores[k], rank_pre=rank, iou_pred=ev.iou, ok=ev.ok))
        @info "candidate $rank: θ $(a.θ)° s $(a.s) d $(a.d): prescore $(round(scores[k], digits=1)) mm², " *
              "predicted IoU $(round(ev.iou, digits=4))$(ev.ok ? "" : " (failed)")"
        if ev.ok && (best === nothing || ev.iou > best.iou_pred)
            best = (; θ=a.θ, s=a.s, d=a.d, action=a, centre, iou_pred=ev.iou)
        end
    end
    return best, log
end

"""
    sculpt(letter; plant_elem=3.0, plant_Δ=0.5, planner_elem=4.0, planner_Δ=1.0, K=12, max_pinches=10,
           min_gain=0.005, g=Gripper()) -> (history, plant)

Pinch a fresh cube into `letter`: plan each pinch on a coarse model of the plant's shape (`plan_pinch`),
execute it on the plant (`run_pinch`, remeshing while deforming) and commit the result, until no candidate
improves the predicted IoU by `min_gain` or after `max_pinches`. `history` has one NamedTuple per executed
pinch (action, centre, IoU before / predicted / achieved, forces, the run and the planner log); `plant` is the
final model.
"""
function sculpt(letter::Symbol; plant_elem=3.0, plant_Δ=0.5, planner_elem=4.0, planner_Δ=1.0, K=12,
                max_pinches=10, min_gain=0.005, g::Gripper=Gripper(), eval_remesh=4, cand=(;),
                per_angle=typemax(Int))
    plant = cube_model(elem_size=plant_elem, Δ=plant_Δ)
    history = NamedTuple[]
    exclude = Set{NTuple{3, Float64}}()            # actions that failed on the plant at its current shape
    i = 0
    while i < max_pinches
        X = copy(plant.mesh_x.initial_state)
        raster = body_raster(X)
        iou0 = _iou_to(shadow(plant, X, raster), letter, raster)
        best, log = plan_pinch(plant, X, letter, g; planner_elem, Δ=planner_Δ, K, raster, exclude,
                               eval_remesh, cand, per_angle)
        if best === nothing || best.iou_pred - iou0 < min_gain
            @info "$letter: stop after $i pinches (IoU $(round(iou0, digits=4)); best predicted " *
                  "$(best === nothing ? "none" : round(best.iou_pred, digits=4)))"
            break
        end
        snap = _snapshot(plant)
        r = nothing
        t = @elapsed try
            r = run_pinch(plant, g, best.action, best.centre; stop_quality=0.15, elem_size=plant_elem,
                          Δ=plant_Δ)
        catch err
            err isa InterruptException && rethrow()
            @warn "$letter: the plant failed θ $(best.θ)° s $(best.s) d $(best.d): $(sprint(showerror, err))"
        end
        if r === nothing
            _restore!(plant, snap)
            push!(exclude, (best.θ, best.s, best.d))
            length(exclude) > 3 && (@warn "$letter: stop, four planned pinches failed on the plant"; break)
            continue
        end
        i += 1
        empty!(exclude)
        plant = r.model
        commit_shape!(plant, r.frames[end])
        Xe = plant.mesh_x.initial_state
        iou = _iou_to(shadow(plant, Xe, body_raster(Xe)), letter, body_raster(Xe))
        F = [r.res.force[:, o, end] for o in 1:2]
        push!(history, (; action=r.action, centre=best.centre, iou_before=iou0, iou_pred=best.iou_pred,
                        iou_achieved=iou, force_A=F[1], force_B=F[2], remeshes=r.remeshes, run=r, log,
                        wall=t))
        @info "$letter pinch $i: θ $(r.action.θ)° s $(r.action.s) d $(r.action.d): " *
              "IoU $(round(iou0, digits=4)) → " *
              "predicted $(round(best.iou_pred, digits=4)), achieved $(round(iou, digits=4)) " *
              "($(r.remeshes) remeshes, $(round(t, digits=1)) s)"
    end
    return history, plant
end
