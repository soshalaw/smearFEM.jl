# The gripper-letters demo: a two-finger gripper (two rounded-cuboid probes, velocity control) pinches a 40 mm
# cube of Stokes material on the table into a letter seen from above. Spec:
# claud_docs/specs/2026-12-18-gripper-letters-design.md. This file: the cube model and the pinch scenario.

using smearFEM
using LinearAlgebra
include(joinpath(@__DIR__, "..", "field_models.jl"))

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

"""
    run_pinch(mdl, g::Gripper, a::PinchAction, centre; on_fold=:stop, stop_quality=0.0, dt=0.5)
        -> Union{Nothing, NamedTuple}

Place the fingers (`place_fingers`) and close each by d at `g.step` mm per step (velocities ±step/dt along e)
with `simulate_probes`. Returns `(; res, xA, xB, d_done, action)` (`res` the simulate_probes output, `d_done`
the closing reached), or `nothing` when the fingers cannot be placed. The shape is not committed.
"""
function run_pinch(mdl::Stokes, g::Gripper, a::PinchAction, centre::AbstractVector; on_fold::Symbol=:stop,
                   stop_quality::Real=0.0, dt::Real=0.5)
    _check_top(mdl.mesh_x.initial_state, g)
    p = place_fingers(mdl, g, a, centre)
    p === nothing && return nothing
    n = round(Int, p.d / g.step)
    e = _closing(a.θ) .* (g.step / dt)
    scene = pinch_scene(mdl, n; β_b=g.β_b, β_c=g.β_c, dt)
    probe = finger_probe(g, a.θ)
    res = simulate_probes(mdl, scene, [probe, probe], [p.xA, p.xB]; probe_velocity=[repeat(e, 1, n),
                          repeat(-e, 1, n)], on_fold, stop_quality)
    _check_top(res.pos3D[end], g)
    return (; res, xA=p.xA, xB=p.xB, d_done=res.steps_done * g.step, action=PinchAction(a.θ, a.s, p.d))
end
