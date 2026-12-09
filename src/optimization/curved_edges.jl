# Curved Tet10 edges without folds (owner, 2026-12-03: "how can we preserve the curve edges and avoid the
# element folding"), the volume fill's `edges=:curved`: the fill moves the mesh with every edge straight,
# where an element is inside out only if its corner tet is; then the surface mid-nodes go onto the observed
# surface and the inside ones follow; then each element is checked exactly through the Bézier coefficients of
# its det J (Johnen, Remacle & Geuzaine, J. Comput. Phys., doi 10.1016/j.jcp.2012.08.051), and where the
# curving takes it below a floor its curving is halved, at the end removed.

# [not decided] Reach of a surface mid-node's search for the observed surface, as a fraction of its edge's
# length
const _CURVE_REACH = 0.5
# Halving rounds of the limiter before it straightens what is still below its floor
const _CURVE_ROUNDS = 8

# The degree-3 lattice λ = α/3 (|α| = 3), on which det J, a cubic on a Tet10, is sampled
const _CUBIC_LATTICE = [(i, j, k, 3 - i - j - k) for i in 0:3 for j in 0:(3 - i) for k in 0:(3 - i - j)]

# The cubic Bernstein polynomials B_β(λ) = 3!/β! λ^β (columns) at the lattice points (rows)
function _cubic_bernstein_at_lattice()
    B = zeros(20, 20)
    for (r, α) in enumerate(_CUBIC_LATTICE), (c, β) in enumerate(_CUBIC_LATTICE)
        B[r, c] = 6 / prod(factorial, β) * prod((α ./ 3) .^ β)
    end
    return B
end

# det J on the lattice → its Bernstein coefficients
const _TO_BERNSTEIN = inv(_cubic_bernstein_at_lattice())
# The Tet10 shape-function gradients at the lattice points, and the Tet4 ones (constant): the corner tet's J
const _LATTICE_GRADIENTS = [basis_function((α ./ 3)..., :Tet, 2)[2] for α in _CUBIC_LATTICE]
const _CORNER_GRADIENTS = basis_function(0.25, 0.25, 0.25, 0.25, :Tet, 1)[2]

"""
    _det_bezier(Xe) -> Vector{Float64}

The 20 Bézier (Bernstein) coefficients of det J over one Tet10 (`Xe`: its 10 nodes, 3 × 10, smearFEM's order).
det J is a cubic in the barycentric coordinates, so its values on the degree-3 lattice fix them. Everywhere in
the element det J lies between the smallest and the largest coefficient: all of the mesh's sign means no fold
anywhere (the monitor's 14 points are only samples). On a straight-sided element every coefficient is its det J.
"""
_det_bezier(Xe::AbstractMatrix{Float64}) = _TO_BERNSTEIN * [det(Xe * G) for G in _LATTICE_GRADIENTS]

# det J of element e's corner tet: the element with its edges straight
_corner_det(Y::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int}, e::Int) =
    _jacobian_det_norm(Y, IEN, e, _CORNER_GRADIENTS)[1]

"""
    _bezier_ratios!(ratio, Y, IEN, o, elements) -> ratio

For each of `elements` at node positions `Y`: the smallest Bézier coefficient of o·det J (`o` the mesh's
orientation, `_orientation`) over |det J| of the element's corner tet. 1 on a straight element; ≤ 0 means the
check cannot rule out a fold.
"""
function _bezier_ratios!(ratio::AbstractVector{Float64}, Y::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int},
                         o::Float64, elements)
    d = zeros(length(_CUBIC_LATTICE))
    for e in elements
        for (k, G) in enumerate(_LATTICE_GRADIENTS)
            d[k] = _jacobian_det_norm(Y, IEN, e, G)[1]
        end
        c_min = Inf
        for i in axes(_TO_BERNSTEIN, 1)
            c_min = min(c_min, o * dot(view(_TO_BERNSTEIN, i, :), d))
        end
        ratio[e] = c_min / abs(_corner_det(Y, IEN, e))
    end
    return ratio
end

"""
    _bezier_ratios(Y, IEN, o) -> Vector{Float64}

`_bezier_ratios!` for every element: ≤ 0 where the Bézier check cannot certify the element (an upper bound on
the elements inside out; the 14-point check gives a lower bound).
"""
_bezier_ratios(Y::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int}, o::Float64) =
    _bezier_ratios!(zeros(size(IEN, 2)), Y, IEN, o, axes(IEN, 2))

# The node positions X with every mid-node of `edges` (mid-node => its corners) on its chord.
function _straightened(X::AbstractMatrix{Float64}, edges::Dict{Int,Tuple{Int,Int}})
    Xs = copy(X)
    for (m, (a, b)) in edges
        Xs[:, m] = (X[:, a] + X[:, b]) / 2
    end
    return Xs
end

# Every edge of a Tet10 mesh: mid-node => its two corners.
function _tet_edges(IEN::AbstractMatrix{Int})
    edges = Dict{Int,Tuple{Int,Int}}()
    for e in axes(IEN, 2), (ia, im, ib) in _TET_EDGES
        edges[IEN[im, e]] = (IEN[ia, e], IEN[ib, e])
    end
    return edges
end

"""
    _straight_inside(solve, X, inner) -> U -> u

The interior solve `solve` (`_interior_solver`'s) with every mid-node of `inner` (mid-node => its corners: the
edges off the candidates) put on the chord of its corners' solved positions, so that the monitor sees and checks
the straight elements (on the table too: corners and mid-node all have z = 0 there).
"""
function _straight_inside(solve, X::AbstractMatrix{Float64}, inner::Dict{Int,Tuple{Int,Int}})
    return function (U)
        u = solve(U)
        for (m, (a, b)) in inner, i in 1:3
            u[i, m] = (X[i, a] + u[i, a] + X[i, b] + u[i, b]) / 2 - X[i, m]
        end
        return u
    end
end

"""
    _surface_curving(gate, match, mesh, Y, mids, chords, crossings, crossing_normals, width, probe)
        -> (; Δ, curved)

Step 2's surface part. For each surface mid-node `mids` (`chords`: mid-node => its corners; `Y` has every edge
straight) the move from its chord's midpoint onto the observed surface, found as the fill's step 1 finds a
node's (`_visibility_at`: the nearest same-facing crossing along the edge's normal, the mean of its corners'
normals, the angle of `match`; in contact the probe and `gate`), within `_CURVE_REACH` of the edge's
length. `curved[k]` tells whether mid-node k found one; the others keep Δ = 0, on their chord. A mid-node
whose corners' normals cancel (a sheet one element thick) has no direction to search along and is not curved.
"""
function _surface_curving(gate::GatedClosestPointCost, match::NormalSearchCost, mesh::AbstractMeshgrid,
                          Y::AbstractMatrix{Float64},
                          mids::AbstractVector{Int}, chords::Dict{Int,Tuple{Int,Int}},
                          crossings::AbstractMatrix{Float64}, crossing_normals::AbstractMatrix{Float64},
                          width::Real, probe)
    isempty(mids) && return (; Δ=zeros(3, 0), curved=Bool[])
    ends = [chords[m] for m in mids]
    corners = unique(c for ab in ends for c in ab)
    col = Dict(a => k for (k, a) in enumerate(corners))
    n̂ = _boundary_normals(mesh, Y, corners)
    p = reduce(hcat, (Y[:, a] + Y[:, b]) / 2 for (a, b) in ends)
    sums = reduce(hcat, n̂[:, col[a]] + n̂[:, col[b]] for (a, b) in ends)
    reach = [_CURVE_REACH * norm(Y[:, b] - Y[:, a]) for (a, b) in ends]
    Δ, curved = zeros(3, length(mids)), falses(length(mids))
    k = findall(s -> norm(s) > 1e-6, eachcol(sums))
    isempty(k) && return (; Δ, curved)
    normals = reduce(hcat, normalize(s) for s in eachcol(sums[:, k]))
    v, Δ[:, k] = _visibility_at(gate, match, p[:, k], normals, crossings, crossing_normals, width, probe,
                                maximum(reach[k]), 0.0)
    curved[k] = [v[i] == 1 && norm(view(Δ, :, j)) <= reach[j] for (i, j) in enumerate(k)]
    Δ[:, .!curved] .= 0.0
    return (; Δ, curved)
end

"""
    _limit_curving(Y, δ, IEN, o; floor, rounds) -> (; scale, acted, rounds, flattened, skipped, unresolved)

Step 3: a scale s per node (1 to start) such that at Y + δ s every element's smallest Bézier coefficient of
det J is at least `floor` times its corner tet's (`_bezier_ratios!`; `o` the mesh's orientation). `Y` has
every edge straight and `δ` should move only mid-nodes, so s = 0 gives `Y`. While an element is below the
floor, for at most `rounds` rounds, its mid-nodes' s is halved (once a round, however many such elements share
the mid-node); then the mid-nodes of what is still below go to 0, until nothing is below or every mid-node of
what is (`unresolved`) is at 0 already. With δ = 0 at the corners and `floor` < 1 nothing is left: an element
whose mid-nodes are all at 0 is straight, its ratio 1. Elements whose corner tet is already inside out at `Y`
(`skipped`; the monitor reports them) cannot be made valid by any curving and are not checked. `acted`: the
elements the limiter changed.
"""
function _limit_curving(Y::AbstractMatrix{Float64}, δ::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int},
                        o::Float64; floor::Real, rounds::Int)
    ne = size(IEN, 2)
    scale = ones(size(Y, 2))
    Ys = Y + δ                      # Y + δ s
    ratio = zeros(ne)
    straight_ok = [o * _corner_det(Y, IEN, e) > 0 for e in 1:ne]
    checked, skipped = findall(straight_ok), findall(!, straight_ok)
    # a round rechecks only the elements of the mid-nodes it changed: the limiter runs every frame
    touching = [Int[] for _ in axes(Y, 2)]
    for e in checked, a in view(IEN, 5:10, e)
        push!(touching[a], e)
    end
    function below(changed)
        Ys[:, changed] = Y[:, changed] .+ δ[:, changed] .* scale[changed]'
        _bezier_ratios!(ratio, Ys, IEN, o, unique(e for a in changed for e in touching[a]))
        return filter(e -> !(ratio[e] >= floor), checked)
    end
    _bezier_ratios!(ratio, Ys, IEN, o, checked)
    bad = filter(e -> !(ratio[e] >= floor), checked)
    acted = Set(bad)
    r = 0
    while !isempty(bad) && r < rounds
        r += 1
        m = unique(vec(IEN[5:10, bad]))
        scale[m] ./= 2
        bad = below(m)
        union!(acted, bad)
    end
    flattened = 0
    while !isempty(bad)
        m = filter(a -> scale[a] > 0, unique(vec(IEN[5:10, bad])))
        isempty(m) && break         # straight and still below: δ moved a corner, or the floor is too high
        flattened += length(m)
        scale[m] .= 0.0
        bad = below(m)
        union!(acted, bad)
    end
    return (; scale, acted=sort!(collect(acted)), rounds=r, flattened, skipped, unresolved=bad)
end
