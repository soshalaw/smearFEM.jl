# The gripper-letters demo: a two-finger gripper (two rounded-cuboid probes, velocity control) pinches a 40 mm
# cube of Stokes material on the table into a letter seen from above. Spec:
# claud_docs/specs/2026-12-18-gripper-letters-design.md. This file: the cube model and the pinch scenario.

using smearFEM
using LinearAlgebra
include(joinpath(@__DIR__, "..", "field_models.jl"))
include(joinpath(@__DIR__, "remesh.jl"))

"""
    cube_model(; L=40.0, elem_size=3.0, η=100.0, Δ=0.5) -> Stokes

An L-mm cube of Stokes material standing on the table z = 0, centred on the z axis, meshed from its signed
distance (field spacing Δ, Tet2 elements of size `elem_size` mm) with the whole free surface as the contact
pool.
Marching cubes bevels the 12 edges by about one voxel (volume 0.55 % short at Δ 0.5).
"""
function cube_model(; L=40.0, elem_size=3.0, η=100.0, Δ=0.5)
    box(p) = max(abs(p[1]) - L / 2, abs(p[2]) - L / 2, -p[3], p[3] - L)
    return field_stokes(sd_field(box; Δ, half=L / 2 + 5.0, ztop=L + 5.0)...; elem_size, η)
end

"""
    pinch_scene(mdl, n_steps; β_b=1.0, β_c=100.0, dt=0.5) -> SqueezeFlow

The scenario of a pinch on `mdl`: `n_steps` steps of `dt` s, table slip β_b, finger slip β_c, viscosity from
the model. The finger velocities are passed to `simulate_probes`; the scene's control rows are velocity, zero.
"""
pinch_scene(mdl::Stokes, n_steps::Integer; β_b=1.0, β_c=100.0, dt=0.5) =
    probe_scene(mdl, β_b, zeros(3, n_steps), ["velocity", "velocity", "velocity"], dt; βc=β_c)

"""
    Gripper(; width=10.0, thickness=5.0, zlo=-5.0, zhi=60.0, radius=2.0, min_gap=8.0, step=0.5, β_c=100.0,
            β_b=1.0)

Two flat rounded-cuboid fingers facing each other: `thickness` along the closing direction, `width` across it,
from `zlo` to `zhi` in z (mm), edges rounded by `radius`. They never come closer than `min_gap`; each closes
at `step` mm per time step. Slip β_c on the fingers, β_b on the table.
"""
Base.@kwdef struct Gripper
    width::Float64 = 10.0
    thickness::Float64 = 5.0
    zlo::Float64 = -5.0
    zhi::Float64 = 60.0
    radius::Float64 = 2.0
    min_gap::Float64 = 8.0
    step::Float64 = 0.5
    β_c::Float64 = 100.0
    β_b::Float64 = 1.0
end

"""
    PinchAction(θ, s, d)

One pinch: the fingers close along e = (cos θ, sin θ) (θ in degrees) on the line offset by `s` mm along
e⊥ = (−sin θ, cos θ) from the body's centre, each finger moving `d` mm towards the other.
"""
struct PinchAction
    θ::Float64
    s::Float64
    d::Float64
end

"""
    finger_probe(g::Gripper, θ) -> RoundedBoxProbe

The finger of `g` with its thin side facing e = (cos θ, sin θ) (θ in degrees).
"""
finger_probe(g::Gripper, θ) = RoundedBoxProbe([g.thickness / 2, g.width / 2, (g.zhi - g.zlo) / 2], g.radius;
                                              yaw=deg2rad(θ))

_closing(θ) = [cosd(θ), sind(θ), 0.0]

# The candidate nodes of the contact (as simulate_probes picks them, table rim included).
function _candidates(mdl::Stokes, g::Gripper)
    _, _, node_dofs = smearFEM._probe_dofs(mdl, pinch_scene(mdl, 1; β_b=g.β_b, β_c=g.β_c))
    return smearFEM._contact_candidates(mdl, node_dofs; table=true)
end

_gap(probe, X, nodes, x) = minimum(k -> smearFEM._probe_distance(probe, X, k, x), nodes)

# The finger at c + t·dir touching the material: bisection on t from far outside (t = tfar) to the line point
# (t = 0), until the nearest node is on the probe within tol. nothing if the finger reaches c untouched.
function _touch(probe, X, nodes, c, dir, tfar, tol)
    _gap(probe, X, nodes, c) > 0 && return nothing
    lo, hi = 0.0, tfar
    for _ in 1:200
        t = (lo + hi) / 2
        f = _gap(probe, X, nodes, c .+ t .* dir)
        0 <= f <= tol && return c .+ t .* dir
        f < 0 ? (lo = t) : (hi = t)
    end
    throw(ErrorException("finger placement did not converge"))
end

"""
    place_fingers(mdl, g::Gripper, a::PinchAction, centre) -> Union{Nothing, NamedTuple}

Where the fingers of `g` start for pinch `a` on the model's initial shape: on the line through
centre + s e⊥ along e, finger A on the −e side and B on the +e side, each moved in until it just touches the
material (the touching nodes start the contact). Returns `(; xA, xB, d)` with d clipped so the fingers stay
`min_gap` apart, or `nothing` when the line misses the material or no closing is left.
"""
function place_fingers(mdl::Stokes, g::Gripper, a::PinchAction, centre::AbstractVector)
    X = mdl.mesh_x.initial_state
    nodes = _candidates(mdl, g)
    probe = finger_probe(g, a.θ)
    e = _closing(a.θ)
    c = [centre[1] - a.s * e[2], centre[2] + a.s * e[1], (g.zlo + g.zhi) / 2]
    lo, hi = vec(minimum(X[1:2, :]; dims=2)), vec(maximum(X[1:2, :]; dims=2))
    tfar = norm(hi .- lo) + g.thickness + norm(c[1:2] .- (lo .+ hi) ./ 2)
    tol = 0.5 * smearFEM._CONTACT_TOL * smearFEM._probe_size(probe)
    xA = _touch(probe, X, nodes, c, -e, tfar, tol)
    xA === nothing && return nothing
    xB = _touch(probe, X, nodes, c, e, tfar, tol)
    xB === nothing && return nothing
    d = min(a.d, (norm(xB .- xA) - g.thickness - g.min_gap) / 2)
    d < g.step / 2 && return nothing
    return (; xA, xB, d)
end

"""
    commit_shape!(mdl, X)

Make the shape X (velocity / geometry node positions) the model's current and initial state in all three
meshes, so that the next pinch starts from it.
"""
function commit_shape!(mdl::Stokes, X::AbstractMatrix)
    Xn = Matrix{Float64}(X)
    smearFEM._move_pressure_nodes!(mdl, mdl.mesh_x.initial_state, Xn)
    update_initial_state!(mdl.mesh_u, Xn)
    update_initial_state!(mdl.mesh_x, Xn)
    return mdl
end

function _check_top(X, g::Gripper)
    maximum(view(X, 3, :)) > g.zhi - 1 && throw(ErrorException("material within 1 mm of the finger top"))
    return nothing
end

# The remeshed surface sits up to a fraction of a voxel off the fingers; candidate nodes inside a finger go to
# its closest point (as the contact update moves them every step), so the closing loses nothing at a remesh.
# Returns the largest move.
function _snap_to_fingers!(model::Stokes, nodes, probe, xs)
    X = copy(model.mesh_x.initial_state)
    moved = 0.0
    for k in nodes, x in xs
        y = X[:, k] .- x
        probe_level_set(probe, y) < 0 || continue
        q = smearFEM._closest_point(probe, y)[1] .+ x
        moved = max(moved, norm(q .- X[:, k]))
        X[:, k] = q
    end
    moved > 0 && commit_shape!(model, X)
    return moved
end

# Nodes that cannot touch a finger (interior, not candidates) inside it or within `clear` of it, moved out
# along its normal to `clear`: after a remesh a straight interior edge between surface nodes on two sides of a
# finger's corner cuts through the rounded finger, and the finger would overrun its mid-node in later steps.
function _clear_fingers!(model::Stokes, cands, probe, xs; clear)
    X = copy(model.mesh_x.initial_state)
    keep = falses(size(X, 2))
    keep[cands] .= true
    moved = 0.0
    for k in axes(X, 2), x in xs
        keep[k] && continue
        y = X[:, k] .- x
        probe_level_set(probe, y) < clear || continue
        q = smearFEM._closest_point(probe, y)[1]
        n = probe_gradient(probe, q)
        q = q .+ (clear / norm(n)) .* n .+ x
        moved = max(moved, norm(q .- X[:, k]))
        X[:, k] = q
    end
    moved > 0 && commit_shape!(model, X)
    return moved
end

# The finger near x moved along u (into the material) until it just touches the new surface: bisection on
# s ∈ [−reach, reach] for the nearest node on the probe within tol.
function _retouch(probe, X, nodes, x, u, reach, tol)
    lo, hi = -reach, reach
    _gap(probe, X, nodes, x .+ lo .* u) > 0 && _gap(probe, X, nodes, x .+ hi .* u) < 0 ||
        throw(ErrorException("the remeshed surface is more than $reach mm from the finger"))
    for _ in 1:200
        t = (lo + hi) / 2
        f = _gap(probe, X, nodes, x .+ t .* u)
        0 <= f <= tol && return x .+ t .* u
        f > 0 ? (lo = t) : (hi = t)
    end
    throw(ErrorException("finger re-placement did not converge"))
end

"""
    run_pinch(mdl, g::Gripper, a::PinchAction, centre; on_fold=:stop, stop_quality=0.0, dt=0.5, elem_size=3.0,
              Δ=0.5, max_remesh=20) -> Union{Nothing, NamedTuple}

Place the fingers (`place_fingers`) and close each by d at about `g.step` mm per step with `simulate_probes`,
remeshing while deforming: when a step folds an element (`on_fold = :stop`) or an element at the contact falls
below the mean ratio `stop_quality`, the reached shape is remeshed (`remesh`, `elem_size`, Δ), nodes inside a
finger are snapped onto it and interior nodes kept `g.step` from it, each finger is moved along its axis to
just touch the new surface, and the closing goes on to the same end positions. A segment in which a finger
overruns an interior node is dropped and its start shape remeshed. Returns
`(; res, xA, xB, d_done, action, model, remeshes, frames, models, segments)`: `res` the last segment's
simulate_probes output, xA / xB the fingers' start positions, `d_done` the closing reached, `model` the final
model (`mdl` itself when there was no remesh), `frames` every shape from the start with `models` the model
each is on, `segments` the (model, simulate_probes output) of every run. `nothing` when the fingers cannot be
placed. The shape is not committed; `mdl` is committed to the shape at each remesh.
"""
function run_pinch(mdl::Stokes, g::Gripper, a::PinchAction, centre::AbstractVector; on_fold::Symbol=:stop,
                   stop_quality::Real=0.0, dt::Real=0.5, elem_size=3.0, Δ=0.5, max_remesh::Int=20)
    _check_top(mdl.mesh_x.initial_state, g)
    p = place_fingers(mdl, g, a, centre)
    p === nothing && return nothing
    e = _closing(a.θ)
    probe = finger_probe(g, a.θ)
    tol = 0.5 * smearFEM._CONTACT_TOL * smearFEM._probe_size(probe)
    model, xA, xB = mdl, copy(p.xA), copy(p.xB)
    frames, models = Matrix{Float64}[copy(mdl.mesh_x.initial_state)], Stokes[mdl]
    segments = Tuple{Stokes, NamedTuple}[]
    remeshes = 0
    res = nothing
    while true
        left = p.d - dot(xA .- p.xA, e)
        n = max(1, round(Int, left / g.step))
        v = left / (n * dt)
        scene = pinch_scene(model, n; β_b=g.β_b, β_c=g.β_c, dt)
        uA, uB = repeat(v .* e, 1, n), repeat(-v .* e, 1, n)
        # an interior node the finger overruns (a mesh that cannot follow the finger) is remeshed like a fold:
        # the segment is dropped and its start shape meshed again
        run = try
            simulate_probes(model, scene, [probe, probe], [xA, xB]; probe_velocity=[uA, uB], on_fold,
                            stop_quality, reuse_analysis=true)
        catch err
            (err isa ErrorException && occursin("cannot be in contact", err.msg)) || rethrow()
            k = parse(Int, match(r"node (\d+)", err.msg)[1])
            Xk = model.mesh_x.initial_state[:, k]
            on_table = k in vec(model.mesh_u.IEN_bottom)
            on_free = k in vec(model.mesh_u.IEN_sides)
            candidate = k in _candidates(model, g)
            dA, dB = probe_level_set(probe, Xk .- xA), probe_level_set(probe, Xk .- xB)
            msg = "pinch θ $(round(a.θ, digits=2))°: $(err.msg); remeshing the segment's start shape"
            @warn msg k Xk on_table on_free candidate dA dB
            nothing
        end
        if run !== nothing
            res = run
            push!(segments, (model, res))
            append!(frames, res.pos3D[2:end])
            append!(models, fill(model, length(res.pos3D) - 1))
            xA, xB = res.probe_position[:, 1, end], res.probe_position[:, 2, end]
            _check_top(res.pos3D[end], g)
            res.steps_done == n && break
        end
        remeshes += 1
        remeshes > max_remesh && throw(ErrorException("more than $max_remesh remeshes in one pinch"))
        Xr = run === nothing ? copy(model.mesh_x.initial_state) : res.pos3D[end]
        commit_shape!(model, Xr)
        model = remesh(model, Xr; elem_size, Δ)
        nodes = _candidates(model, g)
        snap = _snap_to_fingers!(model, nodes, probe, [xA, xB])
        cleared = _clear_fingers!(model, nodes, probe, [xA, xB]; clear=g.step)
        X = model.mesh_x.initial_state
        reached = dot(xA .- p.xA, e)
        xA2 = _retouch(probe, X, nodes, xA, e, 2Δ + g.step, tol)
        xB2 = _retouch(probe, X, nodes, xB, -e, 2Δ + g.step, tol)
        sA, sB = dot(xA2 .- xA, e), dot(xB2 .- xB, -e)
        xA, xB = xA2, xB2
        @info "pinch θ $(round(a.θ, digits=2))°: remesh $remeshes at $(round(reached, digits=3)) mm " *
              "($(run === nothing ? "overrun" : res.folded ? "fold" : "quality")), " *
              "$(model.mesh_u.nNodes) nodes, " *
              "nodes snapped ≤ $(round(snap, digits=3)) mm, cleared ≤ $(round(cleared, digits=3)) mm, " *
              "fingers moved $(round(sA, digits=3)) / $(round(sB, digits=3)) mm"
    end
    return (; res, xA=p.xA, xB=p.xB, d_done=dot(xA .- p.xA, e), action=PinchAction(a.θ, a.s, p.d), model,
            remeshes, frames, models, segments)
end
