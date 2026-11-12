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
points), unwrapping a single-element `Vector{Matrix}` wrapper and transposing an
n_points × d layout. A frame of 2 or 3 points is ambiguous and is read as d × n_points.
"""
function _as_points(x)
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
    pairs = match_points(sim_t, obs_t)
    s, o = pairs[:, 1], pairs[:, 2]

    u     = _stack(sim_t[:, s] .- obs_t[:, o])
    u_ref = _stack(obs_t[:, o])
    J     = isnothing(du_tdθ) ? nothing : _stack_jacobian(du_tdθ, s)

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
- `sim_frames::AbstractArray` : Vector of simulation point coordinates [d × n_points for each frame, d = 2 or 3]
- `obs_frames::AbstractArray` : Vector of observation point coordinates [d × n_points for each frame]

# Keyword Arguments:
- `outliers::AbstractArray` : Frame indices to skip
- `cost::ContourCost` : which cost to evaluate (default: [`ClosestPointCost`](@ref))

# Returns:
- `cost_list::Vector{Float64}` : Mean squared error for each frame
- `[pairsList, norm_cost_list]` : Point correspondences and scale-normalized cost per frame
"""
function contour_cost(sim_frames::AbstractArray, obs_frames::AbstractArray;
                       outliers::AbstractArray=[], cost::ContourCost=ClosestPointCost())
    cost_list = Float64[]
    norm_cost_list = Float64[]
    pairsList = []

    @argcheck length(sim_frames) == length(obs_frames) "Size of the simulation and observation scenes should be the same"
    for (frame_idx, (obs_t, _sim_t)) in enumerate(zip(obs_frames, sim_frames))

        if frame_idx in outliers
            @info "Skipping frame $frame_idx as it is marked as an outlier."
            continue
        end

        sim_t = _as_points(_sim_t)
        obs_t = _as_points(obs_t)
        @argcheck size(sim_t, 1) == size(obs_t, 1) "Simulated and observed points must have the same dimension (2 or 3)"

        u, _, u_ref, ndiv, pairs = _residuals(cost, sim_t, obs_t, nothing)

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

    for (frame_idx, (obs_t, _sim_t, _du_tdθ)) in enumerate(zip(obs_frames, sim_frames, dudθ))

        if frame_idx in outliers
            @info "Skipping frame $frame_idx as it is marked as an outlier."
            continue
        end

        sim_t  = _as_points(_sim_t)
        obs_t  = _as_points(obs_t)
        du_tdθ = _as_dudθ(_du_tdθ)

        @argcheck size(sim_t, 1) == size(obs_t, 1) "Simulated and observed points must have the same dimension (2 or 3)"
        @argcheck size(sim_t, 1) == size(du_tdθ, 1) "Points and their sensitivities must have the same dimension"
        @argcheck size(sim_t,2) == size(du_tdθ,2) "Number of the border points and the gradient points should be the same"

        mat_nan_inf_check(du_tdθ[:,:,1])
        mat_nan_inf_check(du_tdθ[:,:,2])

        u, Jmat, _, ndiv, pairs = _residuals(cost, sim_t, obs_t, du_tdθ)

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
