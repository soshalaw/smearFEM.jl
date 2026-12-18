# Contour cost functions: how simulated points are scored against observed ones, and the
# derivatives the Gauss-Newton optimizers need from it. Points are 2D (image contours) or 3D
# (surface points); every cost takes either. Add a cost by writing a `_residuals`
# method; normalization, per-frame accumulation and outlier skipping are shared.
#
# Correspondences come from a nearest-neighbour search and are held fixed while
# differentiating (the standard ICP linearization). `knn` is piecewise constant in θ, so it
# must not be differentiated through.

using LinearAlgebra
using ArgCheck
using NearestNeighbors

"""
    ContourCost

Abstract supertype for contour cost functions. A subtype is a stateless tag selecting a
`_residuals` method.

Every cost here is squared (`Δx² + Δy² (+ Δz²)`, never `√`) — Gauss-Newton needs `uᵀu` for `Jᵀu`
and `JᵀJ` to be its gradient and Hessian. So none of them equal the same-named metrics in
`analysis/pointcloud_metrics.jl`, which are rooted for interpretability: compare a cost
only against another cost.
"""
abstract type ContourCost end

"""
    ClosestPointCost()

One-directional cost: every *simulated* point is matched to its nearest observed point and
contributes the squared offset. Observed points with no simulated point near them are not
penalized, so a contour covering only part of the observation still scores well.

The historical behavior, and the default everywhere, so earlier results reproduce exactly.
"""
struct ClosestPointCost <: ContourCost end

"""
    ChamferCost()

Symmetric squared-Chamfer cost: the [`ClosestPointCost`](@ref) term plus its reverse, where
every *observed* point is matched to its nearest simulated point. Penalizes an incomplete
simulated contour, which the one-directional cost cannot see.

Each direction is normalized by its own point count, so the two contribute equally however
the contours are sampled; see [`_residuals`](@ref) for why pooling them does not.

The reverse term reuses simulated points — several observed points may share a nearest
simulated neighbour, so those rows of `∂u/∂θ` repeat. Correct, but it reweights `JᵀJ`, so
Hessian conditioning differs from `ClosestPointCost` on the same data.
"""
struct ChamferCost <: ContourCost end

"""
    GatedClosestPointCost(; patch, max_angle_deg)
    GatedClosestPointCost(; radius, max_angle_deg)

Paper 2's estimation cost (handoff §2.6): each simulated surface node is paired with the closest
observed point inside its search region, a cube of edge `patch` [mm] or a ball of `radius` [mm]
centred on the node (give exactly one), and the pair is kept only if the two normals agree within
`max_angle_deg`. Nodes without a kept pair are left out, so surface
nobody saw (the probe's shadow, an occluder) does not pull the fit. A kept pair is scored by the
node's distance to the plane through the crossing c along its normal n_c, `n_c·(x − c)` (owner,
2026-11-13): crossings lie on voxel edges, about a voxel apart, so the full vector x − c would score
the node's offset ALONG the surface from the nearest one, which on a 1 mm grid is ~0.3 mm, more than
the squeeze changes the surface. Paper-1 normalization over kept pairs, `uᵀu/(2·length(pairs))`.

Simulated frames carry `points` and `normals` (3 × n each), `(; points, normals)`. Observed frames
are perception fields, `(; phi, grid)` (φ_s and its [`PerceptionGrid`](@ref)); the observed points
are the field's [`zero_crossings`](@ref), extracted once per fit by `fit_model` (`contour_cost`
also takes frames of crossings, `(; points, normals)`). The volume update pairs its nodes the same
way ([`volume_correspondences`](@ref)). A crossing with an undefined (NaN) normal is never kept. Pairs are
re-made at every evaluation, as in paper 1, so a trial step can lower the cost by losing pairs; the
number kept is logged at every Gauss-Newton iteration. A frame with no kept pair is skipped, with a
warning.

The region and `max_angle_deg` are tuned by trial and error (owner, 2026-11-12: start at a 5 mm patch
or a 5 mm radius, 5°).
"""
struct GatedClosestPointCost <: ContourCost
    patch::Union{Float64,Nothing}
    radius::Union{Float64,Nothing}
    max_angle_deg::Float64
    function GatedClosestPointCost(; patch::Union{Real,Nothing}=nothing, radius::Union{Real,Nothing}=nothing,
                                   max_angle_deg::Real)
        isnothing(patch) == isnothing(radius) &&
            throw(ArgumentError("give exactly one of patch (cube edge) and radius (ball)"))
        size = something(patch, radius)
        size > 0 || throw(ArgumentError("the search region must have a positive size, got $size"))
        0 < max_angle_deg <= 180 ||
            throw(ArgumentError("max_angle_deg must be in (0, 180], got $max_angle_deg"))
        return new(patch, radius, max_angle_deg)
    end
end

"""
    NormalSearchCost(; reach, max_angle_deg, width=nothing)

The estimation cost with the volume fill's node-to-surface matching (owner, 2026-12-07; volume_fill.tex
Part I): each simulated surface node searches the observed crossings along its own outward normal, in a
corridor `reach` [mm] each way and `width` [mm] off the line; the nearest same-facing crossing in it is the
node's match, kept if the two normals agree within `max_angle_deg`. Where [`GatedClosestPointCost`](@ref)
takes the closest crossing in a cube or ball, which near a rim can be on the other face, this one takes the
crossing the node faces. A kept pair is scored as there, by the distance to the plane through the crossing,
`n_c·(x − c)`, with Jacobian row `n_c·∂x/∂θ`, paper-1 normalization over kept pairs; unpaired nodes are left
out, and a frame with no pair is skipped with a warning.

`volume_update!` takes the same object (`match`), so the fill and the fit pair a node alike.

The corridor's width is the observed field's voxel size when observed frames are fields `(; phi, grid)`;
`width` is needed only for frames of crossings `(; points, normals)` (used when such a frame has no `width` of
its own). `reach` and `max_angle_deg` are `[not decided]` (owner's start: 10 mm, 5°).
"""
struct NormalSearchCost <: ContourCost
    reach::Float64
    max_angle_deg::Float64
    width::Union{Float64,Nothing}
    function NormalSearchCost(; reach::Real, max_angle_deg::Real, width::Union{Real,Nothing}=nothing)
        reach > 0 || throw(ArgumentError("reach must be positive, got $reach"))
        0 < max_angle_deg <= 180 ||
            throw(ArgumentError("max_angle_deg must be in (0, 180], got $max_angle_deg"))
        isnothing(width) || width > 0 || throw(ArgumentError("width must be positive, got $width"))
        return new(reach, max_angle_deg, width)
    end
end

"""
    match_points(p_sim::AbstractMatrix{Float64}, p_obs::AbstractMatrix{Float64})

Match each point of `p_sim` to its nearest point in `p_obs` using KDTree spatial indexing.
One-directional; call it twice with the arguments swapped for a symmetric correspondence.

# Arguments:
- `p_sim::AbstractMatrix{Float64}` : Simulation points matrix of size [d × n_sim], d = 2 or 3
- `p_obs::AbstractMatrix{Float64}` : Observation points matrix of size [d × n_obs]

# Returns:
- `pairs::Matrix{Int64}` : Point pairs array of size [n_sim × 2] where pairs[i,:] = [i, j] matches sim point i to obs point j
"""
function match_points(p_sim::AbstractMatrix{Float64}, p_obs::AbstractMatrix{Float64})::Matrix{Int64}
    simSize = size(p_sim, 2)
    pairs = zeros(Int64, simSize, 2)
    tree = KDTree(p_obs; leafsize=10)
    for sim_counter in 1:simSize
        idx, _ = knn(tree, p_sim[:, sim_counter], 1)
        pairs[sim_counter, :] = [sim_counter, idx[1]]
    end
    return pairs
end

"""
    _as_points(x) -> Matrix{Float64}

Coerce one frame of points to a d × n_points matrix (d = 2 for contours, 3 for surface
points), taking the `points` of a frame that has them (e.g. `(; points, normals)`), unwrapping
a single-element `Vector{Matrix}` wrapper and transposing an
n_points × d layout. A frame of 2 or 3 points is ambiguous and is read as d × n_points.
"""
function _as_points(x)
    hasproperty(x, :points) && return _as_points(x.points)   # a frame with points and normals
    raw = x isa AbstractVector ? x[1] : x   # unwrap Vector{Matrix} wrapper if present
    m = Matrix{Float64}(collect(raw))
    size(m, 1) in (2, 3) && return m
    size(m, 2) in (2, 3) && return Matrix{Float64}(m')
    throw(ArgumentError("a frame of points must be d × n or n × d with d = 2 or 3, got $(size(m))"))
end

"""
    _as_dudθ(x) -> Array{Float64,3}

Coerce one frame of point sensitivities to a d × n_points × n_params array.
"""
_as_dudθ(x) = Array{Float64}(x isa AbstractVector ? x[1] : x)

# Residual layout: one coordinate after another (all x, then all y, then all z).
_stack(Δ::AbstractMatrix) = vec(permutedims(Δ))
_stack_jacobian(du_tdθ, idx) = reduce(vcat, [du_tdθ[k, idx, :] for k in axes(du_tdθ, 1)])

"""
    _residuals(cost, sim_t, obs_t, du_tdθ) -> (u, J, u_ref, ndiv, pairs)

Build one frame's least-squares pieces for `cost`: the residual `u`, its Jacobian `J`, the
matched observation coordinates `u_ref` (for the scale-normalized cost), the normalization
denominator `ndiv`, and the raw correspondence(s) `pairs`.

`sim_t`/`obs_t` are d × n (d = 2 or 3); `du_tdθ` is d × n_sim × n_params, or `nothing` when
only the cost is wanted, in which case `J` is `nothing` too. Residual components are stacked
coordinate by coordinate (all x, then all y, then all z).

`ndiv` is whatever divisor completes the cost, applied as `uᵀu/(2·ndiv)`. For
[`ClosestPointCost`](@ref) that is `length(pairs) == 2·n_pairs` — a doubling inherited and kept
deliberately, since changing it would move every recorded cost value and every `λ` calibrated
against one. It stays 2·n_pairs in 3D, so a 2D contour and the same contour at z = 0 cost the
same. A cost whose
directions carry different weights folds those into `u` instead and returns the small
constant that is left.
"""
function _residuals(::ClosestPointCost, sim_t::AbstractMatrix{Float64}, obs_t::AbstractMatrix{Float64}, du_tdθ)
    return _pair_residuals(sim_t, obs_t, du_tdθ, match_points(sim_t, obs_t))
end

# Point-to-point residuals of given (simulated, observed) index pairs.
function _pair_residuals(sim_t::AbstractMatrix{Float64}, obs_t::AbstractMatrix{Float64}, du_tdθ,
                         pairs::Matrix{Int})
    s, o = pairs[:, 1], pairs[:, 2]

    u     = _stack(sim_t[:, s] .- obs_t[:, o])
    u_ref = _stack(obs_t[:, o])
    J     = isnothing(du_tdθ) ? nothing : _stack_jacobian(du_tdθ, s)

    return u, J, u_ref, length(pairs), pairs
end

"""
    _gated_pairs(cost, sim_t, sim_n, obs_t, obs_n) -> Matrix{Int}

[n_kept × 2] (simulated node, observed point) pairs of [`GatedClosestPointCost`](@ref): the closest
observed point inside the node's search region, kept when both normals are defined and agree.
"""
function _gated_pairs(cost::GatedClosestPointCost,
                      sim_t::AbstractMatrix{Float64}, sim_n::AbstractMatrix{Float64},
                      obs_t::AbstractMatrix{Float64}, obs_n::AbstractMatrix{Float64})
    matched = _patch_matches(cost, sim_t, sim_n, obs_t, obs_n).matched
    s = findall(>(0), matched)
    return hcat(s, matched[s])
end

# Normals agree within the gate's angle; false for a NaN normal.
_normals_agree(a, b, min_cos::Float64) = dot(a, b) >= min_cos * norm(a) * norm(b)

"""
    _patch_matches(cost, sim_t, sim_n, obs_t, obs_n) -> (; matched, seen)

The patch test of [`GatedClosestPointCost`](@ref) for every simulated node: `matched[i]` the closest
observed point inside the node's search region when the normals agree (0 otherwise), `seen[i]` whether
the region holds any observed point.
"""
function _patch_matches(cost::GatedClosestPointCost,
                        sim_t::AbstractMatrix{Float64}, sim_n::AbstractMatrix{Float64},
                        obs_t::AbstractMatrix{Float64}, obs_n::AbstractMatrix{Float64})
    n = size(sim_t, 2)
    matched, seen = zeros(Int, n), falses(n)
    size(obs_t, 2) == 0 && return (; matched, seen)
    cube = !isnothing(cost.patch)
    half = cube ? cost.patch / 2 : 0.0
    # the ball through the cube's corners holds every point of the cube
    search_radius = cube ? half * sqrt(size(sim_t, 1)) : cost.radius
    inside(i, j) = cube ? all(k -> abs(obs_t[k, j] - sim_t[k, i]) <= half, axes(sim_t, 1)) :
                          sum(k -> abs2(obs_t[k, j] - sim_t[k, i]), axes(sim_t, 1)) <= cost.radius^2
    min_cos = cosd(cost.max_angle_deg)
    tree = KDTree(obs_t; leafsize=10)
    nearest, dist = nn(tree, sim_t)
    for i in axes(sim_t, 2)
        # The nearest point overall, if inside the region, is the nearest inside it. Only a cube
        # can still hold a farther point in a corner: search it then.
        best = nearest[i]
        if !inside(i, best)
            (cube && dist[i] <= search_radius) || continue
            best, best_d2 = 0, Inf
            for j in inrange(tree, sim_t[:, i], search_radius)
                inside(i, j) || continue
                d2 = sum(k -> abs2(obs_t[k, j] - sim_t[k, i]), axes(sim_t, 1))
                d2 < best_d2 && ((best, best_d2) = (j, d2))
            end
            best == 0 && continue
        end
        seen[i] = true
        _normals_agree(view(sim_n, :, i), view(obs_n, :, best), min_cos) && (matched[i] = best)
    end
    return (; matched, seen)
end

# A frame's normals, laid out like its points.
function _frame_normals(f, n::Int)
    hasproperty(f, :normals) ||
        throw(ArgumentError("this cost needs frames with points and normals, " *
                            "e.g. (; points, normals)"))
    nrm = _as_points(f.normals)
    @argcheck size(nrm, 2) == n "A frame needs one normal per point"
    return nrm
end

# An observed frame as the cost reads it: a field's zero crossings for the gated cost.
_observed_frame(::ContourCost, f) = f
function _observed_frame(::GatedClosestPointCost, f)
    if hasproperty(f, :phi) && hasproperty(f, :grid)
        points, normals = zero_crossings(f.phi, f.grid)
        return (; points, normals)
    end
    hasproperty(f, :points) && hasproperty(f, :normals) && return f   # crossings already extracted
    throw(ArgumentError("GatedClosestPointCost observes fields: frames (; phi, grid)"))
end
# the normal search keeps the field's voxel size: the corridor is one voxel wide
function _observed_frame(::NormalSearchCost, f)
    if hasproperty(f, :phi) && hasproperty(f, :grid)
        points, normals = zero_crossings(f.phi, f.grid)
        return (; points, normals, width=Float64(f.grid.delta))
    end
    hasproperty(f, :points) && hasproperty(f, :normals) && return f   # crossings already extracted
    throw(ArgumentError("NormalSearchCost observes fields: frames (; phi, grid)"))
end
_observed_frames(::ContourCost, obs::AbstractVector) = obs
_observed_frames(cost::Union{GatedClosestPointCost,NormalSearchCost}, obs::AbstractVector) =
    [_observed_frame(cost, f) for f in obs]

# One frame's residuals; `nothing` when the frame has nothing to score (skipped by the caller).
# Costs that need more than the points (normals) take the frames themselves.
_frame_residuals(cost::ContourCost, sim_f, obs_f, sim_t, obs_t, du_tdθ) =
    _residuals(cost, sim_t, obs_t, du_tdθ)

function _frame_residuals(cost::GatedClosestPointCost, sim_f, obs_f, sim_t, obs_t, du_tdθ)
    obs_n = _frame_normals(obs_f, size(obs_t, 2))
    pairs = _gated_pairs(cost, sim_t, _frame_normals(sim_f, size(sim_t, 2)), obs_t, obs_n)
    return _plane_residuals(pairs, sim_t, obs_t, obs_n, du_tdθ)
end

function _frame_residuals(cost::NormalSearchCost, sim_f, obs_f, sim_t, obs_t, du_tdθ)
    size(sim_t, 1) == 3 || throw(ArgumentError("NormalSearchCost needs 3D frames"))
    obs_n = _frame_normals(obs_f, size(obs_t, 2))
    width = hasproperty(obs_f, :width) ? obs_f.width : cost.width
    isnothing(width) &&
        throw(ArgumentError("NormalSearchCost on frames of crossings needs a width (the voxel size)"))
    # the search runs along unit normals; a zero normal becomes NaN and never matches
    sim_n = _frame_normals(sim_f, size(sim_t, 2))
    sim_n = sim_n ./ sqrt.(sum(abs2, sim_n; dims=1))
    matched = _match_along_normal(sim_t, sim_n, obs_t, obs_n; reach=cost.reach, width,
                                  min_cos=cosd(cost.max_angle_deg)).matched
    s = findall(>(0), matched)
    return _plane_residuals(hcat(s, matched[s]), sim_t, obs_t, obs_n, du_tdθ)
end

# Point-to-plane residuals of kept (node, crossing) pairs; `nothing` without a pair.
function _plane_residuals(pairs::Matrix{Int}, sim_t, obs_t, obs_n, du_tdθ)
    isempty(pairs) && return nothing
    s, o = pairs[:, 1], pairs[:, 2]
    n = obs_n[:, o]
    u = vec(sum(n .* (sim_t[:, s] .- obs_t[:, o]); dims=1))
    u_ref = _stack(obs_t[:, o])
    # the crossing slides with the node along the surface: only n_c·∂x/∂θ moves the residual
    J = isnothing(du_tdθ) ? nothing :
        reduce(vcat, [view(n, :, k)' * du_tdθ[:, s[k], :] for k in eachindex(s)])
    return u, J, u_ref, length(pairs), pairs
end

function _residuals(::ChamferCost, sim_t::AbstractMatrix{Float64}, obs_t::AbstractMatrix{Float64}, du_tdθ)
    fwd = match_points(sim_t, obs_t)   # fwd[:,1] sim index, fwd[:,2] obs index
    rev = match_points(obs_t, sim_t)   # rev[:,1] obs index, rev[:,2] sim index
    fs, fo = fwd[:, 1], fwd[:, 2]
    ro, rs = rev[:, 1], rev[:, 2]

    # Each direction is a mean over *its own* points. Pooling the two blocks under one
    # denominator instead weights each by its share of the residuals, and a segmented
    # observation carries an order of magnitude more points than a simulated contour
    # (~2900 vs ~130 here) — that pooling hands the reverse term >0.9 of the cost and all
    # but ignores the forward one. The weights ride on the residuals as √w so that `uᵀu`,
    # `Jᵀu` and `JᵀJ` all inherit them and stay each other's derivatives.
    wf = 1 / sqrt(size(sim_t, 2))
    wr = 1 / sqrt(size(obs_t, 2))

    u = [wf .* _stack(sim_t[:, fs] .- obs_t[:, fo]); wr .* _stack(sim_t[:, rs] .- obs_t[:, ro])]
    u_ref = [wf .* _stack(obs_t[:, fo]); wr .* _stack(obs_t[:, ro])]
    J = isnothing(du_tdθ) ? nothing :
        [wf .* _stack_jacobian(du_tdθ, fs); wr .* _stack_jacobian(du_tdθ, rs)]

    # The means are already in `u`, so what is left is the ½ of the symmetric Chamfer and
    # the component doubling `ClosestPointCost` divides by: `tcost/(2·4)` puts an identical
    # pair of contours on exactly the cost the one-directional term would give, which is
    # what keeps a `λ` calibrated on one usable on the other.
    return u, J, u_ref, 4, (fwd, rev)
end

"""
    contour_cost(sim_frames, obs_frames; outliers=[], cost=ClosestPointCost())

Score simulated contours against observed ones, without derivatives. Used by the line
searches to evaluate a trial step.

# Arguments:
- `sim_frames::AbstractArray` : Vector of simulation point coordinates [d × n_points for each
  frame, d = 2 or 3], or frames with `points` and `normals` ([`GatedClosestPointCost`](@ref) needs them)
- `obs_frames::AbstractArray` : Vector of observation point coordinates [d × n_points for each
  frame], or such frames; fields `(; phi, grid)` for [`GatedClosestPointCost`](@ref)

# Keyword Arguments:
- `outliers::AbstractArray` : Frame indices to skip
- `cost::ContourCost` : which cost to evaluate (default: [`ClosestPointCost`](@ref))

# Returns:
- `cost_list::Vector{Float64}` : Mean squared error for each scored frame (outliers and frames
  without accepted pairs are skipped)
- `[pairsList, norm_cost_list]` : Point correspondences and scale-normalized cost per frame
"""
function contour_cost(sim_frames::AbstractArray, obs_frames::AbstractArray;
                       outliers::AbstractArray=[], cost::ContourCost=ClosestPointCost())
    cost_list = Float64[]
    norm_cost_list = Float64[]
    pairsList = []

    @argcheck length(sim_frames) == length(obs_frames) "Size of the simulation and observation scenes should be the same"
    for (frame_idx, (_obs_t, _sim_t)) in enumerate(zip(obs_frames, sim_frames))

        if frame_idx in outliers
            @info "Skipping frame $frame_idx as it is marked as an outlier."
            continue
        end

        _obs_t = _observed_frame(cost, _obs_t)
        sim_t = _as_points(_sim_t)
        obs_t = _as_points(_obs_t)
        @argcheck size(sim_t, 1) == size(obs_t, 1) "Simulated and observed points must have the same dimension (2 or 3)"

        res = _frame_residuals(cost, _sim_t, _obs_t, sim_t, obs_t, nothing)
        if isnothing(res)
            @warn "Frame $frame_idx has no accepted pairs; skipped."
            continue
        end
        u, _, u_ref, ndiv, pairs = res

        tcost = u' * u
        push!(cost_list, tcost / (2 * ndiv))
        push!(norm_cost_list, tcost / (u_ref' * u_ref))
        push!(pairsList, pairs)
    end
    return cost_list, [pairsList, norm_cost_list]
end

"""
    contour_cost(sim_frames, obs_frames, dudθ; outliers=[], cost=ClosestPointCost())

Score simulated contours against observed ones, with the derivatives the Gauss-Newton
optimizers need: per frame, `uᵀu`, `Jᵀu` and the Gauss-Newton Hessian `JᵀJ`.

# Arguments:
- `sim_frames::AbstractArray` : Vector of simulation point coordinates
- `obs_frames::AbstractArray` : Vector of observation point coordinates
- `dudθ::AbstractArray` : Gradient of simulation points w.r.t. parameters [d × n_points × n_params per frame]

# Keyword Arguments:
- `outliers::AbstractArray` : Frame indices to skip
- `cost::ContourCost` : which cost to differentiate (default: [`ClosestPointCost`](@ref))

# Returns:
- `cost_list::Vector{Float64}` : Mean squared error for each frame
- `dcost_list::Vector{Matrix}` : First derivative (gradient) w.r.t. parameters for each frame
- `dcost2List::Vector{Matrix}` : Second derivative (Gauss-Newton Hessian) for each frame
- `pairsList` : Point correspondences for each frame
"""
function contour_cost(sim_frames::AbstractArray, obs_frames::AbstractArray, dudθ::AbstractArray;
                       outliers::AbstractArray=[], cost::ContourCost=ClosestPointCost())::Tuple{Vector{Float64}, Vector, Vector, Vector}
    cost_list::Vector{Float64} = Float64[]
    dcost_list::Vector = []
    dcost2List::Vector = []
    pairsList::Vector = []

    @argcheck length(sim_frames) == length(obs_frames) "Size of the simulation and observation scenes should be the same"
    @argcheck length(sim_frames) == length(dudθ) "Size of the simulation and observation scenes should be the same"

    scored_nodes = 0
    for (frame_idx, (_obs_t, _sim_t, _du_tdθ)) in enumerate(zip(obs_frames, sim_frames, dudθ))

        if frame_idx in outliers
            @info "Skipping frame $frame_idx as it is marked as an outlier."
            continue
        end

        _obs_t = _observed_frame(cost, _obs_t)
        sim_t  = _as_points(_sim_t)
        obs_t  = _as_points(_obs_t)
        du_tdθ = _as_dudθ(_du_tdθ)

        @argcheck size(sim_t, 1) == size(obs_t, 1) "Simulated and observed points must have the same dimension (2 or 3)"
        @argcheck size(sim_t, 1) == size(du_tdθ, 1) "Points and their sensitivities must have the same dimension"
        @argcheck size(sim_t,2) == size(du_tdθ,2) "Number of the border points and the gradient points should be the same"

        mat_nan_inf_check(du_tdθ[:,:,1])
        mat_nan_inf_check(du_tdθ[:,:,2])

        res = _frame_residuals(cost, _sim_t, _obs_t, sim_t, obs_t, du_tdθ)
        if isnothing(res)
            @warn "Frame $frame_idx has no accepted pairs; skipped."
            continue
        end
        u, Jmat, _, ndiv, pairs = res
        scored_nodes += size(sim_t, 2)

        tcost   = u' * u
        dtcost  = Jmat' * u
        dt2cost = Jmat' * Jmat

        mCost   = tcost/(2*ndiv)
        dmcost  = dtcost/ndiv
        dm2cost = dt2cost/ndiv

        push!(cost_list, mCost)
        push!(dcost_list, dmcost)
        push!(dcost2List, dm2cost)
        push!(pairsList, pairs)
    end
    if cost isa Union{GatedClosestPointCost,NormalSearchCost}
        kept = sum(p -> size(p, 1), pairsList; init=0)
        @info "$(nameof(typeof(cost))): kept $kept of $scored_nodes node pairs in $(length(pairsList)) frames"
    end
    return cost_list, dcost_list, dcost2List, pairsList
end

"""
    closest_point(args...; kwargs...)

Deprecated alias for [`contour_cost`](@ref), which was renamed because it evaluates
whichever [`ContourCost`](@ref) it is given. Kept for scripts outside this repository;
delete once nothing calls it.
"""
function closest_point(args...; kwargs...)
    Base.depwarn("`closest_point` has been renamed to `contour_cost`, since it evaluates " *
                 "whichever ContourCost it is passed, not only ClosestPointCost.", :closest_point)
    return contour_cost(args...; kwargs...)
end
