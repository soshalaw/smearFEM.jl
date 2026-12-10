# Prototype: move an interior corner by a linear program instead of Laplacian smoothing (connectivity unchanged).
# With its neighbours held, the determinant of each corner tet around node `a` is affine in a's position, so the
# nodes that keep every tet valid form a convex polyhedron; the LP picks the point whose smallest tet height is
# largest (Freitag & Plassmann 2000). `use_lp_smoothing!()` swaps it in for smearFEM._smooth_node!.
#
# usage (replays every step with the LP, CSV on stdout; JuMP and HiGHS live in lp_env, not in the package):
#   JULIA_LOAD_PATH="@:<this dir>/lp_env:@stdlib" julia -O3 --threads=auto --project=<repo> lp_untangle.jl
#       <field.h5> <indentor_samples.csv> <trajectory.csv> <mesh_dir> [matched|curved]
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
    lp_move_node!(Y, a, elems, IEN, o; radius=LP_RADIUS) -> Bool

Moves corner `a` of `Y` to the point of the box (±`radius`) that maximises the smallest height, over its tets
`elems`, above their opposite faces (height = o·det / |∇det|). Keeps the move only if the worst corner-tet
mean ratio of `elems` rises, as `_smooth_node!` does. True if it moved.
"""
function lp_move_node!(Y::Matrix{Float64}, a::Int, elems::Vector{Int}, IEN::AbstractMatrix{Int}, o::Float64;
                       radius::Real=LP_RADIUS)
    x0 = Y[:, a]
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
    termination_status(model) == OPTIMAL || return false
    worst() = minimum(e -> smearFEM._corner_quality(Y, IEN, e, o), elems)
    before = worst()
    Y[:, a] = x0 + value.(dx)
    worst() > before && return true
    Y[:, a] = x0
    return false
end

# Replaces the Laplacian move; same signature as smearFEM._smooth_node! (the ring is not needed).
function use_lp_smoothing!()
    Core.eval(smearFEM, :(_smooth_node!(Y::Matrix{Float64}, a::Int, elems::Vector{Int}, ring::Vector{Int},
                                       IEN::AbstractMatrix{Int}, o::Float64) =
        $(@__MODULE__).lp_move_node!(Y, a, elems, IEN, o)))
end

if abspath(PROGRAM_FILE) == @__FILE__
    use_lp_smoothing!()
    Base.invokelatest(trace_main, [ARGS[1:4]..., "all", ARGS[5:end]...])   # new world age: sees the swapped method
end
