# The volume update with hole filling (claud_docs/specs/2026-12-01-occlusion-fill-design.md), in the owner's
# four steps: (1) a visibility v per free-surface node, from a search along its normal and, in contact, the
# probe, (2) v = 1 nodes move onto their match and v = 0 nodes keep the prediction, (3) nodes in between are
# filled by diffusing the displacement, (4) the interior follows; then the guard against inside-out elements.

# v of a node with surface near it but no gated match: a label only, the diffusion places it.
const _IN_BETWEEN = 0.5
# [mm] how far behind a probe sample's tangent plane a point must be to count as inside
const _INSIDE_TOL = 1e-9

# Displacement of x onto the plane through the observed point c along its normal n: (n̂·(c − x)) n̂.
function _onto_plane(x::AbstractVector, c::AbstractVector, n::AbstractVector)
    n̂ = n / norm(n)
    return dot(n̂, c - x) * n̂
end

"""
    _corridor_visibility(x, n̂, points, normals, width, cap, partial_patch, min_cos) -> (v, u_obs)

The camera part of step 1. For each node (columns of `x`, unit outward normals `n̂`) the observed points in
its corridor x ± t n̂ (|t| ≤ `cap`, at most `width` off the line); of those whose normal faces the same way
as n̂ (one facing away is the far side; NaN normals are skipped), the one with the smallest |t| is the
node's crossing. It gives v = 1 and `u_obs` onto the plane through it when the normals agree (cos ≥
`min_cos`), else in between. Without one, any point inside the partial patch (a cube of edge `partial_patch`
centred on the node) makes the node in between (partly observed); otherwise v = 0 and `u_obs` stays 0.
"""
function _corridor_visibility(x::AbstractMatrix{Float64}, n̂::AbstractMatrix{Float64},
                              points::AbstractMatrix{Float64}, normals::AbstractMatrix{Float64},
                              width::Real, cap::Real, partial_patch::Real, min_cos::Real)
    v, u_obs = zeros(size(x, 2)), zeros(3, size(x, 2))
    size(points, 2) == 0 && return v, u_obs
    tree = KDTree(points)
    half = partial_patch / 2
    # one ball holds both the corridor and the partial patch
    radius = max(hypot(cap, width), half * sqrt(3))
    for i in axes(x, 2)
        best, best_t, near = 0, Inf, false
        for j in inrange(tree, x[:, i], radius)
            δx, δy, δz = points[1, j] - x[1, i], points[2, j] - x[2, i], points[3, j] - x[3, i]
            near |= max(abs(δx), abs(δy), abs(δz)) <= half
            t = n̂[1, i] * δx + n̂[2, i] * δy + n̂[3, i] * δz
            (abs(t) <= cap && abs(t) < best_t) || continue
            δx^2 + δy^2 + δz^2 - t^2 <= width^2 || continue             # lateral distance
            n̂[1, i] * normals[1, j] + n̂[2, i] * normals[2, j] + n̂[3, i] * normals[3, j] > 0 || continue
            best, best_t = j, abs(t)
        end
        if best > 0 && _normals_agree(view(n̂, :, i), view(normals, :, best), min_cos)
            v[i] = 1.0
            u_obs[:, i] = _onto_plane(view(x, :, i), view(points, :, best), view(normals, :, best))
        elseif best > 0 || near
            v[i] = _IN_BETWEEN
        end
    end
    return v, u_obs
end

# v and target of the nodes `idx` from the patch matches `m` (indexed like idx) against points/normals.
function _assign!(v, u_obs, idx, m, x, points, normals)
    for (k, i) in enumerate(idx)
        if m.matched[k] > 0
            v[i] = 1.0
            j = m.matched[k]
            u_obs[:, i] = _onto_plane(view(x, :, i), view(points, :, j), view(normals, :, j))
        elseif m.seen[k]
            v[i] = max(v[i], _IN_BETWEEN)
        end
    end
    return v, u_obs
end

"""
    _visibility(cost, x, n̂, field, probe, cap, partial_patch) -> (v, u_obs)

Step 1 of the fill: v and target of each candidate node (columns of `x`, outward normals `n̂`) against the
field's zero crossings by [`_corridor_visibility`](@ref) (corridor width the voxel size, reach `cap`, the
gate angle of `cost`). Then, when a `probe` is given (`(; points, normals)` in the world frame, normals
outward; only while in contact), for the nodes the cameras did not match: inside the probe → v = 1 onto its
surface; otherwise the patch test of `cost` against the probe surface. v is 1 (`u_obs` its target),
`_IN_BETWEEN` or 0 (`u_obs` stays 0).
"""
_visibility(cost::GatedClosestPointCost, x::AbstractMatrix{Float64}, n̂::AbstractMatrix{Float64}, field,
            probe, cap::Real, partial_patch::Real) =
    _visibility_at(cost, x, n̂, zero_crossings(field.phi, field.grid)..., field.grid.delta, probe, cap,
                   partial_patch)

# `_visibility` on crossings found before (`width` the corridor's: the voxel size).
function _visibility_at(cost::GatedClosestPointCost, x::AbstractMatrix{Float64}, n̂::AbstractMatrix{Float64},
                        crossings::AbstractMatrix{Float64}, crossing_normals::AbstractMatrix{Float64},
                        width::Real, probe, cap::Real, partial_patch::Real)
    v, u_obs = _corridor_visibility(x, n̂, crossings, crossing_normals, width, cap, partial_patch,
                                    cosd(cost.max_angle_deg))
    return _probe_matches!(v, u_obs, cost, x, n̂, probe)
end

# The probe part of step 1, in place: the nodes the cameras left open (v < 1) against the probe, if any.
function _probe_matches!(v::Vector{Float64}, u_obs::Matrix{Float64}, cost::GatedClosestPointCost,
                         x::AbstractMatrix{Float64}, n̂::AbstractMatrix{Float64}, probe)
    isnothing(probe) && return v, u_obs
    open = findall(<(1), v)
    (; inside, push) = _inside_probe(probe, x[:, open])
    v[open[inside]] .= 1.0
    u_obs[:, open[inside]] = push[:, inside]
    open = open[.!inside]
    # the material's outward normal faces into the probe
    m = _patch_matches(cost, x[:, open], n̂[:, open], probe.points, -probe.normals)
    _assign!(v, u_obs, open, m, x, probe.points, probe.normals)
    return v, u_obs
end

"""
    _surface_neighbours(mesh, nodes) -> Vector{Vector{Int}}

For each candidate node, the other candidates it shares a free-surface face with (indices into `nodes`):
the surface graph, so the fill cannot cross a rim through the interior of a volume element. A mesh without
free-surface faces (the structured test meshes) falls back to the volume-element graph
([`_element_neighbours`](@ref)). The free-face graph keeps the face's diagonals (a corner with the
mid-node of the opposite edge): the mean over a whole face is a local surface average; the diagonals keep
it symmetric, where the bare edge graph gives a mid-node only its two edge ends. A candidate on no
free face (an interior node a caller adds) keeps the volume-element graph.
"""
function _surface_neighbours(mesh::AbstractMeshgrid, nodes::AbstractVector{Int})
    faces = hasproperty(mesh, :IEN_free) ? mesh.IEN_free : nothing
    if isnothing(faces) || isempty(faces) || !all(a -> 1 <= a <= mesh.nNodes, faces)
        return _element_neighbours(mesh.IEN, nodes)
    end
    nbrs, on_face = _face_neighbours(faces, nodes)
    if !all(on_face)
        # a caller's node that is on no free face keeps the volume-element graph
        elem = _element_neighbours(mesh.IEN, nodes)
        for k in eachindex(nodes)
            on_face[k] || (nbrs[k] = elem[k])
        end
    end
    return nbrs
end

# Candidates sharing a free face, as a clique per face; `on_face` says which candidates are on one.
function _face_neighbours(faces::AbstractMatrix{Int}, nodes::AbstractVector{Int})
    local_index = zeros(Int, max(maximum(faces), isempty(nodes) ? 0 : maximum(nodes)))
    local_index[nodes] = eachindex(nodes)
    nbrs = [Set{Int}() for _ in nodes]
    on_face = falses(length(nodes))
    for f in axes(faces, 2)
        ks = [local_index[a] for a in view(faces, :, f) if local_index[a] > 0]
        foreach(k -> on_face[k] = true, ks)
        for k in ks, l in ks
            k != l && push!(nbrs[k], l)
        end
    end
    return [sort!(collect(s)) for s in nbrs], on_face
end

"""
    _element_neighbours(IEN, nodes) -> Vector{Vector{Int}}

The volume-element graph: for each candidate, the other candidates of the same element (indices into
`nodes`). On a body one element thick it also links opposite faces; `_surface_neighbours` uses it only
for meshes without free-surface faces.
"""
function _element_neighbours(IEN::AbstractMatrix{Int}, nodes::AbstractVector{Int})
    local_index = zeros(Int, maximum(IEN))
    local_index[nodes] = eachindex(nodes)
    nbrs = [Set{Int}() for _ in nodes]
    for e in axes(IEN, 2)
        ks = [local_index[a] for a in view(IEN, :, e) if local_index[a] > 0]
        for k in ks, l in ks
            k != l && push!(nbrs[k], l)
        end
    end
    return [sort!(collect(s)) for s in nbrs]
end

"""
    _diffuse(nbrs, v, u_fixed) -> (u, v)

Step 3: the displacement of each in-between node (0 < v < 1) is the mean of its neighbours' (one sparse
system, three right-hand sides); v = 1 nodes are fixed at `u_fixed`, v = 0 nodes at 0 (the FE prediction).
A group of in-between nodes touching no fixed node has nothing to diffuse from: it is held at the
prediction (v set to 0) with a warning.
"""
function _diffuse(nbrs::Vector{Vector{Int}}, v::AbstractVector{Float64}, u_fixed::AbstractMatrix{Float64})
    v = copy(v)
    between(k) = 0 < v[k] < 1
    # connected groups of in-between nodes, and whether each touches a fixed node
    group = zeros(Int, length(v))
    held = Int[]
    for k0 in eachindex(v)
        (between(k0) && group[k0] == 0) || continue
        group[k0] = k0
        stack, members, anchored = [k0], Int[], false
        while !isempty(stack)
            k = pop!(stack)
            push!(members, k)
            for l in nbrs[k]
                if !between(l)
                    anchored = true
                elseif group[l] == 0
                    group[l] = k0
                    push!(stack, l)
                end
            end
        end
        anchored || append!(held, members)
    end
    if !isempty(held)
        @warn "volume fill: $(length(held)) in-between nodes touch no seen or unseen node; " *
              "held at the prediction"
        v[held] .= 0.0
    end

    u = zeros(3, length(v))
    fixed = v .== 1
    u[:, fixed] = u_fixed[:, fixed]
    free = findall(between, eachindex(v))
    isempty(free) && return u, v
    row = zeros(Int, length(v))
    row[free] = eachindex(free)
    Is, Js, Vs = Int[], Int[], Float64[]
    b = zeros(length(free), 3)
    for (i, k) in enumerate(free)
        push!(Is, i); push!(Js, i); push!(Vs, length(nbrs[k]))
        for l in nbrs[k]
            if row[l] > 0
                push!(Is, i); push!(Js, row[l]); push!(Vs, -1.0)
            else
                b[i, :] .+= view(u, :, l)
            end
        end
    end
    u[:, free] = permutedims(sparse(Is, Js, Vs, length(free), length(free)) \ b)
    return u, v
end

"""
    _inside_probe(probe, points; tree=KDTree(probe.points)) -> (; inside, push, distance)

Which `points` (3 × n) lie inside the probe (`(; points, normals)`, outward normals, world frame): behind the
tangent plane of the closest probe sample. `push` moves each inside point onto that plane (0 elsewhere);
`distance` is each point's signed distance to that plane (> 0 outside). The samples must be dense: on a convex
patch a point up to ~s²/(2R) outside (spacing s, radius R; 0.04 mm at 2 mm on R 15) counts as inside and is
pushed by that much. `tree`: a KD-tree of the samples built before, for repeated calls.
"""
function _inside_probe(probe, points::AbstractMatrix{Float64}; tree=KDTree(probe.points))
    nearest, _ = nn(tree, points)
    inside = falses(size(points, 2))
    push = zeros(size(points))
    distance = zeros(size(points, 2))
    for i in axes(points, 2)
        j = nearest[i]
        δ = _onto_plane(view(points, :, i), view(probe.points, :, j), view(probe.normals, :, j))
        distance[i] = -dot(δ, view(probe.normals, :, j)) / norm(view(probe.normals, :, j))
        # the plane is ahead of the point along the outward normal: the point is inside (by more than
        # round-off, else a node already pushed onto the plane would count as inside again)
        if dot(δ, view(probe.normals, :, j)) > _INSIDE_TOL * norm(view(probe.normals, :, j))
            inside[i] = true
            push[:, i] = δ
        end
    end
    return (; inside, push, distance)
end

"""
    _fill(nbrs, v, u_obs, x, probe; rounds=5) -> (u, v)

Step 3 with the push-out: diffuse, then fix every node that ended inside the probe onto its surface (v = 1)
and diffuse again, until none is inside or after `rounds` rounds (then a warning). `probe` is `nothing` (not
in contact) or `(; points, normals)` in the world frame; `x` the candidates' positions.
"""
function _fill(nbrs::Vector{Vector{Int}}, v::AbstractVector{Float64}, u_obs::AbstractMatrix{Float64},
               x::AbstractMatrix{Float64}, probe; rounds::Int=5)
    u, v = _diffuse(nbrs, v, u_obs)
    isnothing(probe) && return u, v
    u_obs = copy(u_obs)
    for _ in 1:rounds
        (; inside, push) = _inside_probe(probe, x + u)
        any(inside) || return u, v
        v[inside] .= 1.0
        u_obs[:, inside] = u[:, inside] + push[:, inside]
        u, v = _diffuse(nbrs, v, u_obs)
    end
    still = count(_inside_probe(probe, x + u).inside)
    still > 0 && @warn "volume fill: $still nodes still inside the probe after $rounds push-out rounds"
    return u, v
end

"""
    _surface_edges(IEN, nodes) -> Dict{Int,Tuple{Int,Int}}

Each candidate mid-node of a Tet10 mesh with its edge's two corners (node numbers). A candidate mid-node
without both corners among the candidates cannot be put on its chord: an `ArgumentError` (the free surface,
the default candidates, always has them).
"""
function _surface_edges(IEN::AbstractMatrix{Int}, nodes::AbstractVector{Int})
    candidate = falses(maximum(IEN))
    candidate[nodes] .= true
    edges = Dict{Int,Tuple{Int,Int}}()
    for e in axes(IEN, 2), (ia, im, ib) in _TET_EDGES
        a, m, b = IEN[ia, e], IEN[im, e], IEN[ib, e]
        candidate[m] || continue
        candidate[a] && candidate[b] ||
            throw(ArgumentError("edges=:straight or :curved: candidate mid-node $m needs both corners of " *
                                "its edge ($a, $b) among the candidates"))
        edges[m] = (a, b)
    end
    return edges
end

"""
    _on_chords!(U, s, X, edges, loc) -> U

Puts each mid-node of `edges` (mid-node => its corners) on its chord, from its corners' moves in `U`
(columns indexed by `loc`, each move already at its share `s`): its share becomes the mean of its corners',
and its move the mean of theirs plus that share of its own step onto the chord, (X_a + X_b)/2 − X_m, zero
once the edge is straight. So the edge stays straight while the guard halves its corners, and goes back
exactly to `X` when both are undone.
"""
function _on_chords!(U::AbstractMatrix{Float64}, s::AbstractVector{Float64}, X::AbstractMatrix{Float64},
                     edges::Dict{Int,Tuple{Int,Int}}, loc::Dict{Int,Int})
    for (m, (a, b)) in edges
        km, ka, kb = loc[m], loc[a], loc[b]
        s[km] = (s[ka] + s[kb]) / 2
        for i in 1:3
            U[i, km] = (U[i, ka] + U[i, kb]) / 2 + s[km] * ((X[i, a] + X[i, b]) / 2 - X[i, m])
        end
    end
    return U
end

# Candidate nodes by default: the free surface of a mesh that names it.
function _free_surface_nodes(mesh::AbstractMeshgrid)
    hasproperty(mesh, :IEN_free) ||
        throw(ArgumentError("this mesh has no free-surface faces (IEN_free): pass the candidate `nodes`"))
    return unique(vec(mesh.IEN_free))
end

# Probe samples in the world frame, or nothing without a probe or a tracked pose (NaN until OptiTrack).
function _probe_in_world(probe)
    (isnothing(probe) || any(isnan, probe.pose)) && return nothing
    R, t = probe.pose[1:3, 1:3], probe.pose[1:3, 4]
    return (; points=R * probe.points .+ t, normals=R * probe.normals)
end

"""
    _interior_solver(mdl, nodes; interior, β_table) -> solve

Step 4 as a function: `solve(U)` returns the displacement of every node (3 × nNodes) with the candidates
`nodes` displaced by `U` (3 × length(nodes)) exactly and the table nodes' u_z = 0 (the table wins over the
fill at the rim), the interior following at the mesh's current nodes, which it does not move. `:elastic` is
the pseudo-elastic solve of `volume_update!(mdl, nodes, normals, d)` with every candidate fully prescribed,
factorized here once, so each call costs one solve; `:poisson` solves Laplace's equation per component at
every call.
"""
function _interior_solver(mdl::LinearElasticity, nodes::AbstractVector{Int}; interior::Symbol, β_table::Real)
    mesh = mdl.mesh
    nN::Int = mesh.nNodes
    X::Matrix{Float64} = mesh.NodeList
    table = unique(vec(mesh.IEN_bottom))
    fixed = falses(3, nN)
    fixed[:, nodes] .= true
    fixed[3, table] .= true
    function prescribed(U)
        u = zeros(3, nN)
        u[:, nodes] = U
        u[3, table] .= 0.0
        return u
    end
    interior == :poisson && return U -> _laplace_extend(mesh, X, prescribed(U), fixed)
    ps = _prescribed_system(mdl, vec(fixed); β_table)
    return U -> reshape(_solve_prescribed(ps, vec(prescribed(U))[ps.P]), 3, nN)
end

# det J and ‖J‖²_F of element e at one sample point, J = X_e G (G: the shape-function gradients there).
@inline function _jacobian_det_norm(X::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int}, e::Int,
                                    G::Matrix{Float64})
    j11 = j12 = j13 = j21 = j22 = j23 = j31 = j32 = j33 = 0.0
    @inbounds for a in axes(G, 1)
        n = IEN[a, e]
        x, y, z = X[1, n], X[2, n], X[3, n]
        g1, g2, g3 = G[a, 1], G[a, 2], G[a, 3]
        j11 += x * g1; j12 += x * g2; j13 += x * g3
        j21 += y * g1; j22 += y * g2; j23 += y * g3
        j31 += z * g1; j32 += z * g2; j33 += z * g3
    end
    d = j11 * (j22 * j33 - j23 * j32) - j12 * (j21 * j33 - j23 * j31) + j13 * (j21 * j32 - j22 * j31)
    f = j11^2 + j12^2 + j13^2 + j21^2 + j22^2 + j23^2 + j31^2 + j32^2 + j33^2
    return d, f
end

# The mesh's orientation as `mesh_quality` takes it: +1 when det J summed over the quadrature points is ≥ 0.
function _orientation(X::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int}, Gq::Vector{Matrix{Float64}})
    total = 0.0
    for e in axes(IEN, 2), G in Gq
        total += _jacobian_det_norm(X, IEN, e, G)[1]
    end
    return total >= 0 ? 1.0 : -1.0
end

"""
    _element_quality!(q, qs, X, IEN, Gq, Gs, o) -> q

Each element's worst signed mean ratio 3 det(J)^(2/3) / ‖J‖²_F (Knupp 2001) times the mesh's orientation `o`
(`_orientation`), at the sample points `Gq` into `q` and, unless `qs` is `nothing`, at `Gs` into `qs`: the
same numbers as `mesh_quality(X, IEN, G).mean_ratio`, both in one pass and without allocating (the guard
checks every element after each solve).
"""
function _element_quality!(q::AbstractVector{Float64}, qs::Union{Nothing,AbstractVector{Float64}},
                           X::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int}, Gq::Vector{Matrix{Float64}},
                           Gs::Vector{Matrix{Float64}}, o::Float64)
    mean_ratio(e, G) = ((d, f) = _jacobian_det_norm(X, IEN, e, G); o * sign(d) * 3 * abs(d)^(2 / 3) / f)
    for e in axes(IEN, 2)
        q[e] = minimum(G -> mean_ratio(e, G), Gq)
        isnothing(qs) || (qs[e] = minimum(G -> mean_ratio(e, G), Gs))
    end
    return q
end

"""
    _guarded_interior(X, IEN, nodes, u_surface, solve, Gq; quality_floor, rounds, edges) -> (; u, guard)

The fill's guard (Tet10 meshes). `solve(U)` is `_interior_solver`'s: every node's displacement for the
candidates' `U`. An element is bad when it is inside out at any of its 14 sample points (corners, mid-edges,
quadrature points), or when its quality (mean ratio at the quadrature points `Gq`) is below `quality_floor`
and below its value at `X`, before the step. When any is bad, the bad elements' candidate mid-nodes whose edge
corners are candidates too go onto the midpoint of their corners' proposed positions. Then, while any element
is bad, for at most `rounds` rounds, each candidate node of each bad element has its proposed move (the
straightening included) halved, once per bad element it is in, down to 1/16, then undone: exactly where it was
before the step. The interior is solved again after each change. The mid-nodes of `edges` (mid-node => its
corners; `volume_update!`'s straight edges) are not moved on their own but follow their corners on the chord
at every change (`_on_chords!`).

Returns the displacement `u` and `guard = (; acted, straightened, rounds, undone, unresolved)`: the elements
bad after the fill, the number of mid-nodes straightened, of halving rounds and of candidate nodes undone (a
mid-node of `edges` counts when both its corners are: it is then back where it was too), and the elements
still bad at the end (with a warning).
"""
function _guarded_interior(X::Matrix{Float64}, IEN::AbstractMatrix{Int}, nodes::AbstractVector{Int},
                           u_surface::AbstractMatrix{Float64}, solve, Gq::Vector{Matrix{Float64}};
                           quality_floor::Real, rounds::Int,
                           edges::Dict{Int,Tuple{Int,Int}}=Dict{Int,Tuple{Int,Int}}())
    Gs = _tet2_jacobian_gradients()
    ne = size(IEN, 2)
    o = _orientation(X, IEN, Gq)
    q_before = _element_quality!(zeros(ne), nothing, X, IEN, Gq, Gs, o)
    q, qs = zeros(ne), zeros(ne)
    function bad_elements(u)
        _element_quality!(q, qs, X + u, IEN, Gq, Gs, o)
        return findall(e -> !(qs[e] > 0) || (q[e] < quality_floor && q[e] < q_before[e]), 1:ne)
    end

    loc = Dict(a => k for (k, a) in enumerate(nodes))
    s = ones(length(nodes))                    # each candidate's share of its proposed move
    straight = Dict{Int,Tuple{Int,Int}}()      # straightened mid-node => its edge's corners
    function moves()
        U = copy(u_surface)
        for (m, (a, b)) in straight
            U[:, loc[m]] = (X[:, a] + u_surface[:, loc[a]] + X[:, b] + u_surface[:, loc[b]]) / 2 - X[:, m]
        end
        U .*= s'
        return _on_chords!(U, s, X, edges, loc)
    end

    u = solve(moves())
    acted = bad_elements(u)
    bad = acted
    if !isempty(bad)
        for e in bad, (ia, im, ib) in _TET_EDGES
            a, m, b = IEN[ia, e], IEN[im, e], IEN[ib, e]
            haskey(loc, m) && haskey(loc, a) && haskey(loc, b) && !haskey(edges, m) && (straight[m] = (a, b))
        end
        if !isempty(straight)           # else the same moves again: skip the solve
            u = solve(moves())
            bad = bad_elements(u)
        end
    end
    r = 0
    while !isempty(bad) && r < rounds
        r += 1
        for e in bad, a in view(IEN, :, e)
            k = get(loc, a, 0)
            k == 0 && continue
            s[k] = s[k] > 1 / 16 ? s[k] / 2 : 0.0
        end
        u = solve(moves())
        bad = bad_elements(u)
    end
    isempty(bad) || @warn "volume fill guard: $(length(bad)) elements still inside out or below the " *
                          "quality floor after $r rounds (elements $(first(bad, 10)))"
    guard = (; acted, straightened=length(straight), rounds=r, undone=count(iszero, s), unresolved=bad)
    return (; u, guard)
end

"""
    volume_update!(mdl::LinearElasticity, field; gate, nodes, probe=nothing, contact=false, cap=10.0,
                   partial_patch=10.0, interior=:elastic, β_table=0.0, guard=true, quality_floor=0.1,
                   guard_rounds=8, edges=:matched, curve_floor=0.1, stick=nothing)
                   -> (; u, nodes, v, guard, curve, stick)

Volume update of a window start with hole filling (owner's four steps, spec
`claud_docs/specs/2026-12-01-occlusion-fill-design.md`): (1) each candidate node gets a visibility v from the
field's zero crossings along its normal (1: the nearest same-facing crossing within `cap` passes the normal
gate of `gate`; in between: it fails the gate, or there is none but surface lies within the partial patch; 0:
nothing measured); while `contact`, a node the cameras did not match is matched to the probe (v = 1 when
inside it, else the patch test of `gate`); (2) v = 1 nodes move onto the plane through their match, v = 0
nodes keep the FE prediction; (3) in-between nodes take the mean displacement of their neighbours (one sparse
solve), and, while `contact`, nodes that end inside the probe are pushed onto it; (4) the interior follows.
Table nodes (`IEN_bottom`) keep u_z = 0. With `guard`, moves that turn an element inside out or take it below
the quality floor are straightened, halved or undone (`_guarded_interior`). The estimation cost is not
affected: it pairs only gated camera matches.

# Arguments
- `mdl::LinearElasticity`: Model at its window-start geometry; its mesh is moved (`NodeList` replaced).
- `field`: Perception's field, anything with `phi` and `grid` (e.g. `(; phi, grid)`), mm.
- `gate::GatedClosestPointCost`: Normal gate (and the patch of the probe's patch test), shared with the
  estimation cost.
- `nodes::AbstractVector{Int}`: Candidate nodes; default the mesh's free surface (`IEN_free`, observed
  meshes). Duplicates are ignored.
- `probe`: `nothing` or `(; points, normals, pose)`: probe surface samples and outward normals (3 × P, probe
  frame, mm) and the pose (4 × 4, probe → world, mm). A pose with NaN (untracked) leaves the probe out.
- `contact::Bool`: The step's contact flag (|F| above perception's threshold); without it the probe is not
  used at all, so a node the prediction put inside it stays there.
- `cap::Real`: `[not decided]` Reach of the search along the node normal, in mm (> 0). The search corridor
  is one voxel wide.
- `partial_patch::Real`: `[not decided]` Edge of the cube, centred on a node with no crossing along its
  normal, in which any crossing makes the node in between, in mm; 0 turns it off.
- `interior::Symbol`: `:elastic` (the pseudo-elastic solve of `volume_update!(mdl, nodes, normals, d)` with
  every candidate fully prescribed) or `:poisson` (`[not decided]` a Laplace solve per component; its
  formulation is not worked out with the owner yet).
- `β_table::Real`: Navier slip on the table for `:elastic`, in kPa/mm.
- `guard::Bool`: Check every element after the interior solve, at its 10 nodes and 4 quadrature points
  (`_guarded_interior`). Tet10 meshes only: any other element throws an `ArgumentError` (pass `false`).
- `quality_floor::Real`: `[not decided]` The guard's floor on an element's mean ratio, in [0, 1): an element
  the step takes below it, and below its value before the step, counts as bad.
- `guard_rounds::Int`: `[not decided]` The guard's most halving rounds (≥ 0); 8 lets a node be halved four
  times and then undone.
- `edges::Symbol`: `[not decided]` How the mid-nodes of a Tet10 mesh are placed. `:matched` (default): every
  candidate is matched on its own. `:straight`: steps 1–3 run on the candidate corners only, each candidate
  mid-node goes to the midpoint of its corners, in the guard too (`_on_chords!`), and after every interior
  solve so does each inside mid-node (`_straight_inside`): every edge is straight, so an element is inside out
  only if its corner tet is (independently placed mid-nodes bent edges until elements turned inside out at a
  corner, owner's 15 mm press). It moves the mesh's straight-sided copy (`_straightened`): on a mesh with
  curved edges the interior does not follow the mid-nodes' step onto their chords, a change of shape that no
  press made. `:curved`: `:straight`, then the surface mid-nodes go onto the observed surface
  (`_surface_curving`; unmatched ones keep their offset from the chord in the mesh as it came), the inside
  mid-nodes follow by step 1's interior solve with every corner then put back, and the curving is limited so
  that no element is inside out anywhere (`_limit_curving`): the corners are `:straight`'s exactly. Both need
  every candidate mid-node's corners among the candidates, else an `ArgumentError`.
- `curve_floor::Real`: `[not decided]` `:curved`: the limiter's floor on an element's smallest Bézier
  coefficient of det J over its corner tet's det J, in (0, 1) (a straight element's is 1, up to rounding).
- `stick`: `nothing` (default: no sticking) or a [`StickState`](@ref) kept by the caller from step to step:
  the owner's sticking rule (2026-12-03), the dough the probe touched sticks to it on the way out until it is
  back where it was before contact. In step 1 a held node that no camera matches moves toward that place as
  far as the probe lets it, and is fixed there (v = 1) in place of a probe match; the probe's pose is used
  with `contact` on or off.

# Returns
- `u::Matrix{Float64}`: Nodal displacements (3 × nNodes).
- `nodes::Vector{Int}`: The candidate nodes, unique.
- `v::Vector{Float64}`: Visibility of each candidate after the push-out: 1, 0 or 0.5 (in between). A mid-node
  under `:straight` or `:curved`: NaN, no match of its own (on its chord under `:straight`; under `:curved` it
  keeps its offset from the chord), 1 when curved onto the observed surface (`:curved`, before the limiter).
- `guard`: `nothing` without the guard, else `(; acted, straightened, rounds, undone, unresolved)`: the
  elements bad after the fill, the number of mid-nodes straightened, of halving rounds and of candidate nodes
  undone, and the elements still bad at the end (a warning names them).
- `curve`: `nothing` unless `:curved`, else `(; offsets, scale, matched, acted, rounds, flattened, skipped,
  unresolved)`: the mid-nodes' asked moves from their chords (3 × nNodes, 0 at every corner) and the
  limiter's scale of each (nNodes; `u` is `:straight`'s plus `offsets .* scale'`), the number of surface
  mid-nodes curved onto a match (the others asked to keep their offset), the elements the limiter changed,
  its halving rounds, the mid-nodes it straightened in the end, the elements it left out because their corner
  tet is inside out, and the elements still below the floor at the end (none unless the offsets moved a
  corner; a warning names them).
- `stick`: `nothing` without `stick`, else `(; held, released, moved_max)`: the nodes held after the step, the
  nodes let go in it, and the rule's largest move in mm (0 when it moved none).
"""
function volume_update!(mdl::LinearElasticity, field; gate::GatedClosestPointCost,
                        nodes::AbstractVector{Int}=_free_surface_nodes(mdl.mesh), probe=nothing,
                        contact::Bool=false, cap::Real=10.0, partial_patch::Real=10.0,
                        interior::Symbol=:elastic, β_table::Real=0.0, guard::Bool=true,
                        quality_floor::Real=0.1, guard_rounds::Int=8, edges::Symbol=:matched,
                        curve_floor::Real=0.1, stick::Union{Nothing,StickState}=nothing)
    interior in (:poisson, :elastic) ||
        throw(ArgumentError("interior must be :poisson or :elastic, got $interior"))
    isempty(nodes) && throw(ArgumentError("no candidate nodes"))
    cap > 0 || throw(ArgumentError("cap must be positive, got $cap"))
    partial_patch >= 0 || throw(ArgumentError("partial_patch must not be negative, got $partial_patch"))
    edges in (:matched, :straight, :curved) ||
        throw(ArgumentError("edges must be :matched, :straight or :curved, got $edges"))
    mesh = mdl.mesh
    edges != :matched && size(mesh.IEN, 1) != 10 &&
        throw(ArgumentError("edges=:$edges needs a Tet2 (10-node) mesh, this one has " *
                            "$(size(mesh.IEN, 1))-node elements"))
    edges == :curved && !(0 < curve_floor < 1) &&
        throw(ArgumentError("curve_floor must be in (0, 1), got $curve_floor"))
    if guard
        size(mesh.IEN, 1) == 10 ||
            throw(ArgumentError("the guard needs a Tet2 (10-node) mesh, this one has " *
                                "$(size(mesh.IEN, 1))-node elements: pass guard=false"))
        0 <= quality_floor < 1 ||
            throw(ArgumentError("quality_floor must be in [0, 1), got $quality_floor"))
        guard_rounds >= 0 || throw(ArgumentError("guard_rounds must not be negative, got $guard_rounds"))
    end
    nN::Int = mesh.nNodes
    X_mesh::Matrix{Float64} = mesh.NodeList
    nodes = unique(nodes)
    chords = edges == :matched ? Dict{Int,Tuple{Int,Int}}() : _surface_edges(mesh.IEN, nodes)
    # :straight and :curved move the mesh's straight-sided copy: putting a curved mid-node on its chord
    # changes the element's shape, no press did it, so the interior must not follow it (under :curved it would
    # sink a little every frame, as step 2 holds the corners when it curves the edges again)
    all_edges = edges == :matched ? nothing : _tet_edges(mesh.IEN)
    X = edges == :matched ? X_mesh : _straightened(X_mesh, all_edges)
    matched = findall(a -> !haskey(chords, a), nodes)          # all candidates, or the corners
    x = X[:, nodes[matched]]
    probe_world = contact ? _probe_in_world(probe) : nothing
    crossings, crossing_normals = zero_crossings(field.phi, field.grid)
    n̂ = _boundary_normals(mesh, X, nodes[matched])
    v_matched, u_obs = _corridor_visibility(x, n̂, crossings, crossing_normals, field.grid.delta, cap,
                                            partial_patch, cosd(gate.max_angle_deg))
    seen = v_matched .== 1                                   # the cameras' matches
    if !isnothing(stick)
        # the sticking rule: after the cameras, before the probe; the pose counts with contact on or off
        _stick_start!(stick, contact, X_mesh)
        sticking = _stick_moves(stick, nodes[matched], x, _probe_in_world(probe))
        applied = .!seen[sticking.k]
        v_matched[sticking.k[applied]] .= 1.0
        u_obs[:, sticking.k[applied]] = sticking.u[:, applied]
    end
    v_matched, u_obs = _probe_matches!(v_matched, u_obs, gate, x, n̂, probe_world)
    u_matched, v_matched = _fill(_surface_neighbours(mesh, nodes[matched]), v_matched, u_obs, x,
                                 probe_world)
    u_surface, v = zeros(3, length(nodes)), fill(NaN, length(nodes))
    u_surface[:, matched], v[matched] = u_matched, v_matched
    on_table = falses(nN)
    on_table[vec(mesh.IEN_bottom)] .= true
    if edges != :matched
        # the table wins at the rim, as in the interior solve, before the mid-nodes follow their corners
        u_surface[3, on_table[nodes]] .= 0.0
        _on_chords!(u_surface, ones(length(nodes)), X, chords, Dict(a => k for (k, a) in enumerate(nodes)))
    end

    solve_interior = _interior_solver(mdl, nodes; interior, β_table)
    solve = edges == :matched ? solve_interior :
            _straight_inside(solve_interior, X, filter(p -> !haskey(chords, first(p)), all_edges))
    Gq = guard || edges == :curved ? get_volume_basis_functions(mesh)[2] : nothing
    if guard
        u, report = _guarded_interior(X, mesh.IEN, nodes, u_surface, solve, Gq; quality_floor,
                                      rounds=guard_rounds, edges=chords)
    else
        u, report = solve(u_surface), nothing
    end

    curve = nothing
    if edges == :curved
        Y = X + u
        mids = [a for a in nodes if haskey(chords, a)]
        (; Δ, curved) = _surface_curving(gate, mesh, Y, mids, chords, crossings, crossing_normals,
                                         field.grid.delta, probe_world)
        # a mid-node with no match keeps its offset from its chord, as a corner with no match keeps its place
        # (owner, 2026-12-03: on the chord it stepped up to 0.46 mm with no press)
        kept = mids[.!curved]
        Δ[:, .!curved] = X_mesh[:, kept] - X[:, kept]
        Δ[3, on_table[mids]] .= 0.0
        v[indexin(mids, nodes)[curved]] .= 1.0
        # the inside mid-nodes follow by back-substitution on step 1's factorization (surface corners at 0);
        # the inside corners it moves go back. As good as a second factorization (15 mm press), and cheaper
        U = zeros(3, length(nodes))
        U[:, indexin(mids, nodes)] = Δ
        offsets = solve_interior(U)
        offsets[:, unique(vec(mesh.IEN[1:4, :]))] .= 0.0
        limit = _limit_curving(Y, offsets, mesh.IEN, _orientation(X, mesh.IEN, Gq); floor=curve_floor,
                               rounds=_CURVE_ROUNDS)
        isempty(limit.unresolved) ||
            @warn "edges=:curved: elements below curve_floor with straight edges" elements=limit.unresolved
        u = u + offsets .* limit.scale'
        curve = (; offsets, limit.scale, matched=count(curved), limit.acted, limit.rounds, limit.flattened,
                 limit.skipped, limit.unresolved)
    end
    edges == :matched || (u = (X - X_mesh) + u)       # from the mesh as it came, 0 at every corner
    mesh.NodeList = X_mesh + u      # a new array: callers may hold the old one
    stick_report = nothing
    if !isnothing(stick)
        moves = sticking.u[:, applied]
        stick_report = (; _stick_update!(stick, nodes[matched], mesh.NodeList, seen, contact, probe_world)...,
                        moved_max=isempty(moves) ? 0.0 : maximum(norm, eachcol(moves)))
    end
    return (; u, nodes, v, guard=report, curve, stick=stick_report)
end
