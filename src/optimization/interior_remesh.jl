# The fill's answer to folded elements (owner, 2026-12-09; the supervisors' idea): the surface is the
# measurement and stays exactly where the fill put it. A monitor checks every element's Jacobian quality after
# the step; when one is bad, the interior nodes are rearranged (option A: same elements, same node count, so
# `u`, caches and factorizations keep their shape). Re-tetrahedralising the interior (option B) is not built:
# it changes the node count and is for when this cannot reach the threshold.

"""
    _bad_elements(Y, IEN, Gq, Gs, o, q_before, threshold) -> (; bad, worst)

The elements of the Tet10 mesh at node positions `Y` that are bad: inside out at any of the 14 points `Gs`
(corners, mid-edges, quadrature points), or with a mean ratio at the quadrature points `Gq` below `threshold`
and below its value before the step (`q_before`; a start mesh that was already poor is not the step's fault).
`worst` is the smallest mean ratio at the 14 points. `o` is the mesh's orientation (`_orientation`).
"""
function _bad_elements(Y::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int}, Gq::Vector{Matrix{Float64}},
                       Gs::Vector{Matrix{Float64}}, o::Float64, q_before::AbstractVector{Float64},
                       threshold::Real)
    ne = size(IEN, 2)
    q, qs = zeros(ne), zeros(ne)
    _element_quality!(q, qs, Y, IEN, Gq, Gs, o)
    bad = findall(e -> !(qs[e] > 0) || (q[e] < threshold && q[e] < q_before[e]), 1:ne)
    return (; bad, worst=minimum(qs))
end

# Mean ratio of element e's corner tet (its edges straight), signed by the mesh orientation `o`.
function _corner_quality(Y::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int}, e::Int, o::Float64)
    d, f = _jacobian_det_norm(Y, IEN, e, _CORNER_GRADIENTS)
    return o * sign(d) * 3 * abs(d)^(2 / 3) / f
end

# Moves interior corner `a` towards the mean of its neighbours' corners (Laplacian smoothing), by the whole
# step or by half, when that raises the worst corner-tet quality of its elements `elems`; true if it moved.
function _smooth_node!(Y::Matrix{Float64}, a::Int, elems::Vector{Int}, ring::Vector{Int},
                       IEN::AbstractMatrix{Int}, o::Float64)
    target = sum(b -> Y[:, b], ring) / length(ring)
    worst() = minimum(e -> _corner_quality(Y, IEN, e, o), elems)
    before, y0 = worst(), Y[:, a]
    for ω in (1.0, 0.5)
        Y[:, a] = y0 + ω * (target - y0)
        worst() > before && return true
    end
    Y[:, a] = y0
    return false
end

"""
    _remesh_interior(Y, IEN, fixed, o, bad_of; rounds) -> (; Y, rounds, moved)

Option A: rearranges the interior nodes of a Tet10 mesh at positions `Y` (3 × nNodes) and leaves every node of
`fixed` (the boundary's corners and mid-nodes) where it is. Each round smooths the interior corners of the
bad elements (`bad_of(Y).bad`) by `_smooth_node!`, then puts every interior mid-node of an edge with a moved
corner on its chord's midpoint. It stops when no element is bad, after `rounds` rounds, or when a round moves
nothing (a bad element with no interior corner, or no move that helps). `moved` lists the nodes that changed,
corners and mid-nodes.
"""
function _remesh_interior(Y::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int}, fixed::AbstractVector{Bool},
                          o::Float64, bad_of; rounds::Int)
    Y = Matrix{Float64}(Y)
    elements = Dict{Int,Vector{Int}}()            # corner node => its elements
    for e in axes(IEN, 2), a in view(IEN, 1:4, e)
        fixed[a] || push!(get!(elements, a, Int[]), e)
    end
    ring(a) = unique(b for e in elements[a] for b in view(IEN, 1:4, e) if b != a)
    moved = Set{Int}()
    bad = bad_of(Y).bad
    r = 0
    while !isempty(bad) && r < rounds
        r += 1
        candidates = unique(a for e in bad for a in view(IEN, 1:4, e) if haskey(elements, a))
        changed = filter(a -> _smooth_node!(Y, a, elements[a], ring(a), IEN, o), candidates)
        isempty(changed) && break
        union!(moved, changed)
        for a in changed, e in elements[a], (ia, im, ib) in _TET_EDGES
            m = IEN[im, e]
            if (IEN[ia, e] == a || IEN[ib, e] == a) && !fixed[m]
                Y[:, m] = (Y[:, IEN[ia, e]] + Y[:, IEN[ib, e]]) / 2
                push!(moved, m)
            end
        end
        bad = bad_of(Y).bad
    end
    return (; Y, rounds=r, moved=sort!(collect(moved)))
end

"""
    _monitor_and_remesh(mesh, X, u, Gq; threshold, rounds) -> (; u, quality, remesh)

The monitor and, when it trips, the remesh, for the Tet10 `mesh` at positions `X` moved by `u` (3 × nNodes).
`quality = (; worst, bad, tripped)`: the smallest mean ratio and the bad elements (`_bad_elements`) after the
step, before any remesh. `remesh` is `nothing` unless it tripped, else `(; rounds, moved, unresolved, worst)`:
`_remesh_interior`'s rounds and the nodes it moved, the elements still bad afterwards (a warning
names them) and the smallest mean ratio then. The returned `u` differs from the given one only at the nodes the
remesh moved: every boundary node keeps its value exactly.
"""
function _monitor_and_remesh(mesh::AbstractMeshgrid, X::AbstractMatrix{Float64}, u::AbstractMatrix{Float64},
                             Gq::Vector{Matrix{Float64}}; threshold::Real, rounds::Int)
    IEN = mesh.IEN
    Gs = _tet2_jacobian_gradients()
    o = _orientation(X, IEN, Gq)
    q_before = _element_quality!(zeros(size(IEN, 2)), nothing, X, IEN, Gq, Gs, o)
    bad_of(Y) = _bad_elements(Y, IEN, Gq, Gs, o, q_before, threshold)
    first_check = bad_of(X + u)
    quality = (; first_check.worst, first_check.bad, tripped=!isempty(first_check.bad))
    quality.tripped || return (; u, quality, remesh=nothing)
    fixed = falses(mesh.nNodes)
    for face in _boundary_faces(mesh)
        fixed[face.nodes] .= true
    end
    r = _remesh_interior(X + u, IEN, fixed, o, bad_of; rounds)
    after = bad_of(r.Y)
    isempty(after.bad) || @warn "interior remesh: $(length(after.bad)) elements still inside out or below the " *
                                "quality threshold after $(r.rounds) rounds (elements $(first(after.bad, 10)))"
    u = copy(u)
    u[:, r.moved] = r.Y[:, r.moved] - X[:, r.moved]
    return (; u, quality, remesh=(; rounds=r.rounds, moved=r.moved, unresolved=after.bad, worst=after.worst))
end
