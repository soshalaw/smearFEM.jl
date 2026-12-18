# The volume update with hole filling (claud_docs/specs/2026-12-01-occlusion-fill-design.md), in the owner's
# four steps: (1) a visibility v per free-surface node, from a search along its normal and, in contact, the
# probe, (2) v = 1 nodes move onto their match and v = 0 nodes keep the prediction, (3) nodes in between are
# filled by diffusing the displacement, (4) the interior follows; then the quality monitor and, when it trips, the interior remesh.

# [mm] how far behind a probe sample's tangent plane a point must be to count as inside
const _INSIDE_TOL = 1e-9

# Displacement of x onto the plane through the observed point c along its normal n: (n̂·(c − x)) n̂.
function _onto_plane(x::AbstractVector, c::AbstractVector, n::AbstractVector)
    n̂ = n / norm(n)
    return dot(n̂, c - x) * n̂
end

"""
    _corridor_visibility(x, n̂, points, normals, width, reach, partial_patch, min_cos) -> (v, u_obs)

The camera part of step 1: [`_match_along_normal`](@ref), the node-to-surface matching the estimation cost
([`NormalSearchCost`](@ref)) uses too, and for a matched node (v = 1) `u_obs` onto the plane through its
crossing; `u_obs` stays 0 elsewhere.
"""
function _corridor_visibility(x::AbstractMatrix{Float64}, n̂::AbstractMatrix{Float64},
                              points::AbstractMatrix{Float64}, normals::AbstractMatrix{Float64},
                              width::Real, reach::Real, partial_patch::Real, min_cos::Real)
    (; matched, v) = _match_along_normal(x, n̂, points, normals; reach, width, min_cos, partial_patch)
    u_obs = zeros(3, size(x, 2))
    for i in findall(>(0), matched)
        j = matched[i]
        u_obs[:, i] = _onto_plane(view(x, :, i), view(points, :, j), view(normals, :, j))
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
    _visibility(gate, match, x, n̂, field, probe, partial_patch) -> (v, u_obs)

Step 1 of the fill: v and target of each candidate node (columns of `x`, outward normals `n̂`) against the
field's zero crossings by [`_corridor_visibility`](@ref) with the reach and angle of `match` (the estimation
cost's [`NormalSearchCost`](@ref)) and the voxel size as the corridor's width. Then, when a `probe` is given
(`(; points, normals)` in the world frame, normals outward; only while in contact), for the nodes the cameras
did not match: inside the probe → v = 1 onto its surface; otherwise the patch test of `gate` against the probe
surface. v is 1 (`u_obs` its target), `_IN_BETWEEN` or 0 (`u_obs` stays 0).
"""
_visibility(gate::GatedClosestPointCost, match::NormalSearchCost, x::AbstractMatrix{Float64},
            n̂::AbstractMatrix{Float64}, field, probe, partial_patch::Real) =
    _visibility_at(gate, match, x, n̂, zero_crossings(field.phi, field.grid)..., field.grid.delta, probe,
                   match.reach, partial_patch)

# `_visibility` on crossings found before (`width` the corridor's: the voxel size; `reach` may be shorter than
# `match.reach`, as for the curved edges).
function _visibility_at(gate::GatedClosestPointCost, match::NormalSearchCost, x::AbstractMatrix{Float64},
                        n̂::AbstractMatrix{Float64}, crossings::AbstractMatrix{Float64},
                        crossing_normals::AbstractMatrix{Float64}, width::Real, probe, reach::Real,
                        partial_patch::Real)
    v, u_obs = _corridor_visibility(x, n̂, crossings, crossing_normals, width, reach, partial_patch,
                                    cosd(match.max_angle_deg))
    return _probe_matches!(v, u_obs, gate, x, n̂, probe)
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
            throw(ArgumentError("edges=:curved: candidate mid-node $m needs both corners of " *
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
once the edge is straight.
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
    _interior_solver(mdl, nodes; interior, β_table, χ=0.0, measure=:shape) -> solve

Step 4 as a function: `solve(U)` returns the displacement of every node (3 × nNodes) with the candidates
`nodes` displaced by `U` (3 × length(nodes)) exactly and the table nodes' u_z = 0 (the table wins over the
fill at the rim), the interior following at the mesh's current nodes, which it does not move. `:elastic` is
the pseudo-elastic solve of `volume_update!(mdl, nodes, normals, d)` with every candidate fully prescribed,
factorized here once, so each call costs one solve; `:poisson` solves Laplace's equation per component at
every call. `χ > 0` stiffens the elastic solve by element quality (`_stiffening_scale`, `measure`).
"""
function _interior_solver(mdl::LinearElasticity, nodes::AbstractVector{Int}; interior::Symbol, β_table::Real,
                          χ::Real=0.0, measure::Symbol=:shape)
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
    ps = _prescribed_system(mdl, vec(fixed); β_table, χ, measure)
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
same numbers as `mesh_quality(X, IEN, G).mean_ratio`, both in one pass and without allocating (the monitor
checks every element after each step).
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
    _stiffening_scale(X, IEN, G14, χ; cap=1e4, measure=:shape) -> Vector{Float64}

Each element's stiffness factor `clamp(r^(-χ), 1, cap)` for the volume fill's interior solve: an element that
is already poor is stiffened, so the healthy ones absorb the motion. `r` is a size-free quality at the 14
sample points `G14` (`_tet2_jacobian_gradients`), 1 or more for a good element: `:shape` the worst signed mean
ratio 3 det(J)^(2/3) / ‖J‖²_F over the points (the trigger's measure; unmoved by a uniform scaling or a
uniform volume change), `:global` the smallest det J of the element over the median of the positive ones
(Stein 2004; depends on size). `r <= 0` or not finite (inverted, flat, NaN) gives `cap`. Never below 1, never
NaN. `χ = 0` gives ones; with `:global` and no positive det J anywhere, ones and a warning.
"""
function _stiffening_scale(X::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int}, G14::Vector{Matrix{Float64}},
                           χ::Real; cap::Real=1e4, measure::Symbol=:shape)
    measure in (:shape, :global) || throw(ArgumentError("measure must be :shape or :global, got $measure"))
    ne = size(IEN, 2)
    χ == 0 && return ones(ne)
    o = _orientation(X, IEN, G14)
    if measure == :shape
        r = _element_quality!(zeros(ne), nothing, X, IEN, G14, G14, o)
    elseif measure == :global
        jmin = [minimum(G -> o * _jacobian_det_norm(X, IEN, e, G)[1], G14) for e in 1:ne]
        positive = filter(>(0), jmin)
        if isempty(positive)
            @warn "stiffen_measure=:global: no element has a positive Jacobian, so nothing is stiffened"
            return ones(ne)
        end
        r = jmin ./ median(positive)
    else
        throw(ArgumentError("measure must be :shape or :global, got $measure"))
    end
    return [isfinite(re) && re > 0 ? clamp(re^(-χ), 1.0, Float64(cap)) : Float64(cap) for re in r]
end

"""
    volume_update!(mdl::LinearElasticity, field; gate, match, nodes, probe=nothing, contact=false,
                   partial_patch=10.0, interior=:elastic, β_table=0.0, quality_threshold=0.1,
                   remesh_rounds=20, edges=:matched, curve_floor=0.1, stick=nothing, remesh=:smooth,
                   gmsh_threshold=0.2, stiffen=0.0, stiffen_measure=:shape)
                   -> (; u, nodes, v, quality, remesh, curve, stick, worst_ratio, topology, topology_seconds)

Volume update of a window start with hole filling (owner's four steps, spec
`claud_docs/specs/2026-12-01-occlusion-fill-design.md`): (1) each candidate node gets a visibility v from the
field's zero crossings along its normal, the estimation cost's matching (`match`; 1: the nearest same-facing
crossing within its reach passes its normal gate; in between: it fails the gate, or there is none but surface
lies within the partial patch; 0: nothing measured); while `contact`, a node the cameras did not match is
matched to the probe (v = 1 when inside it, else the patch test of `gate`); (2) v = 1 nodes move onto the
plane through their match, v = 0 nodes keep the FE prediction; (3) in-between nodes take the mean displacement
of their neighbours (one sparse solve), and, while `contact`, nodes that end inside the probe are pushed onto
it; (4) the interior follows. Table nodes (`IEN_bottom`) keep u_z = 0. A monitor then checks every element's
Jacobian quality (`quality_threshold`); when the step turned one inside out or took it below the threshold,
the interior nodes are rearranged, the surface left exactly where the fill put it (`_monitor_and_remesh`). The estimation cost ([`NormalSearchCost`](@ref)) pairs only the cameras' matches of
step 1, never the filled nodes.

# Arguments
- `mdl::LinearElasticity`: Model at its window-start geometry; its mesh is moved (`NodeList` replaced).
- `field`: Perception's field, anything with `phi` and `grid` (e.g. `(; phi, grid)`), mm.
- `gate::GatedClosestPointCost`: The probe's patch test (patch and angle); used only with the probe.
- `match::NormalSearchCost`: The search along each node's normal for the cameras' crossings (`reach`,
  `max_angle_deg`), the same object the estimation cost is given, so the fill and the fit pair a node alike.
  The corridor is one voxel wide (`field.grid.delta`); `match.width` is not used here.
- `nodes::AbstractVector{Int}`: Candidate nodes; default the mesh's free surface (`IEN_free`, observed
  meshes). Duplicates are ignored.
- `probe`: `nothing` or `(; points, normals, pose)`: probe surface samples and outward normals (3 × P, probe
  frame, mm) and the pose (4 × 4, probe → world, mm). A pose with NaN (untracked) leaves the probe out.
- `contact::Bool`: The step's contact flag (|F| above perception's threshold); without it the probe is not
  used at all, so a node the prediction put inside it stays there.
- `partial_patch::Real`: `[not decided]` Edge of the cube, centred on a node with no crossing along its
  normal, in which any crossing makes the node in between, in mm; 0 turns it off.
- `interior::Symbol`: `:elastic` (the pseudo-elastic solve of `volume_update!(mdl, nodes, normals, d)` with
  every candidate fully prescribed) or `:poisson` (`[not decided]` a Laplace solve per component; its
  formulation is not worked out with the owner yet).
- `β_table::Real`: Navier slip on the table for `:elastic`, in kPa/mm.
- `quality_threshold`: `nothing` (monitor off) or the smallest mean ratio, in [0, 1), an element may have (3 det J^(2/3)
  / ‖J‖²_F, Knupp 2001: 1 a regular tet, 0 flat, < 0 inside out) at its 14 sample points: an element the step
  takes below it, and below its value before the step, or turns inside out, is bad, and the interior is
  remeshed. Tet10 meshes only: any other element throws an `ArgumentError` (pass `nothing`). `[not decided]`
- `remesh_rounds::Int`: Most smoothing rounds of the interior remesh (≥ 0).
- `edges::Symbol`: `[not decided]` How the mid-nodes of a Tet10 mesh are placed. `:matched` (default): every
  candidate is matched on its own. `:curved`: steps 1–3 run on the candidate corners only and every mid-node
  goes to the midpoint of its corners, each inside mid-node too after every interior solve (`_straight_inside`):
  every edge is straight, so an element is inside out only if its corner tet is. It moves the mesh's
  straight-sided copy (`_straightened`): on a mesh with curved edges the interior does not follow the
  mid-nodes' step onto their chords, a change of shape that no press made. Then the surface mid-nodes go onto
  the observed surface (`_surface_curving`; unmatched ones keep their offset from the chord in the mesh as it
  came), the inside mid-nodes follow by step 1's interior solve with every corner then put back, and the
  curving is limited so that no element is inside out anywhere (`_limit_curving`). Needs every candidate
  mid-node's corners among the candidates, else an `ArgumentError`.
- `curve_floor`: `[not decided]` `:curved`: the limiter's floor on an element's smallest Bézier
  coefficient of det J over its corner tet's det J, in (0, 1) (a straight element's is 1, up to rounding);
  `nothing` turns the limiter off (`curve.acted` empty, `curve.scale` all 1).
- `stick`: `nothing` (default: no sticking) or a [`StickState`](@ref) kept by the caller from step to step:
  the owner's sticking rule (2026-12-03), the dough the probe touched sticks to it on the way out until it is
  back where it was before contact. In step 1 a held node that no camera matches moves toward that place as
  far as the probe lets it, and is fixed there (v = 1) in place of a probe match; the probe's pose is used
  with `contact` on or off.
- `remesh::Symbol`: `:smooth` (default) the monitor's interior smoothing above; `:gmsh` (owner, 2026-12-11) no
  monitor: after the fill, when the worst signed mean ratio at the 14 points over all elements (Jacobian only)
  is below `gmsh_threshold`, the interior is re-tetrahedralised by Gmsh (`retetrahedralize_interior!`, with
  `stick`). Tet10 only. `u`, `nodes`, `v` and `curve` then describe the mesh as it came, and the mesh changes.
- `gmsh_threshold::Real`: `[not decided]` `:gmsh`: the worst mean ratio below which the interior is remeshed.
- `stiffen::Real`: `[not decided]` χ ≥ 0, the exponent of the interior solve's quality stiffening: element e's
  stiffness is multiplied by `clamp(r_e^(-χ), 1, 1e4)` (`_stiffening_scale`), computed at the step's start
  nodes. 0 is today's solve. `interior=:elastic` and Tet10 meshes only.
- `stiffen_measure::Symbol`: `[not decided]` `r_e` of the stiffening: `:shape` (default) the element's worst mean
  ratio at the 14 points, `:global` its smallest det J over the median of the positive ones.

# Returns
- `u::Matrix{Float64}`: Nodal displacements (3 × nNodes).
- `nodes::Vector{Int}`: The candidate nodes, unique.
- `v::Vector{Float64}`: Visibility of each candidate after the push-out: 1, 0 or 0.5 (in between). A mid-node
  under `:curved`: NaN, no match of its own (it keeps its offset from the chord), 1 when curved onto the
  observed surface (before the limiter).
- `quality`: `nothing` without `quality_threshold`, else `(; worst, bad, tripped)`: the smallest mean ratio and
  the bad elements after the step, before any remesh.
- `remesh`: `nothing` unless the monitor tripped, else `(; rounds, moved, unresolved, worst)`: the smoothing
  rounds, the nodes the remesh moved (corners and mid-nodes, never a surface node), the elements still bad
  afterwards (a warning names them) and the smallest mean ratio then.
- `curve`: `nothing` unless `:curved`, else `(; offsets, scale, matched, acted, rounds, flattened, skipped,
  unresolved)`: the mid-nodes' asked moves from their chords (3 × nNodes, 0 at every corner) and the
  limiter's scale of each (nNodes; `u` is the straight edges' plus `offsets .* scale'`), the number of surface
  mid-nodes curved onto a match (the others asked to keep their offset), the elements the limiter changed,
  its halving rounds, the mid-nodes it straightened in the end, the elements it left out because their corner
  tet is inside out, and the elements still below the floor at the end (none unless the offsets moved a
  corner; a warning names them).
- `stick`: `nothing` without `stick`, else `(; held, released, moved_max)`: the nodes held after the step, the
  nodes let go in it, and the rule's largest move in mm (0 when it moved none).
- `worst_ratio`: `nothing` unless `remesh=:gmsh`, else the worst mean ratio at the 14 points after the fill.
- `topology`: `nothing` unless `remesh=:gmsh` triggered, else `retetrahedralize_interior!`'s result.
- `topology_seconds`: Time `retetrahedralize_interior!` took (0.0 when not triggered).
"""
function volume_update!(mdl::LinearElasticity, field; gate::GatedClosestPointCost, match::NormalSearchCost,
                        nodes::AbstractVector{Int}=_free_surface_nodes(mdl.mesh), probe=nothing,
                        contact::Bool=false, partial_patch::Real=10.0,
                        interior::Symbol=:elastic, β_table::Real=0.0,
                        quality_threshold::Union{Nothing,Real}=0.1, remesh_rounds::Int=20,
                        edges::Symbol=:matched,
                        curve_floor::Union{Nothing,Real}=0.1, stick::Union{Nothing,StickState}=nothing,
                        remesh::Symbol=:smooth, gmsh_threshold::Real=0.2, stiffen::Real=0.0,
                        stiffen_measure::Symbol=:shape)
    remesh in (:smooth, :gmsh) || throw(ArgumentError("remesh must be :smooth or :gmsh, got $remesh"))
    remesh == :gmsh && size(mdl.mesh.IEN, 1) != 10 &&
        throw(ArgumentError("remesh=:gmsh needs a Tet2 (10-node) mesh, this one has " *
                            "$(size(mdl.mesh.IEN, 1))-node elements"))
    # :gmsh checks after the fill, not in the monitor
    remesh == :gmsh && (quality_threshold = nothing)
    interior in (:poisson, :elastic) ||
        throw(ArgumentError("interior must be :poisson or :elastic, got $interior"))
    isempty(nodes) && throw(ArgumentError("no candidate nodes"))
    partial_patch >= 0 || throw(ArgumentError("partial_patch must not be negative, got $partial_patch"))
    edges in (:matched, :curved) ||
        throw(ArgumentError("edges must be :matched or :curved, got $edges"))
    mesh = mdl.mesh
    edges != :matched && size(mesh.IEN, 1) != 10 &&
        throw(ArgumentError("edges=:$edges needs a Tet2 (10-node) mesh, this one has " *
                            "$(size(mesh.IEN, 1))-node elements"))
    edges == :curved && !isnothing(curve_floor) && !(0 < curve_floor < 1) &&
        throw(ArgumentError("curve_floor must be in (0, 1), got $curve_floor"))
    stiffen >= 0 || throw(ArgumentError("stiffen must not be negative, got $stiffen"))
    stiffen_measure in (:shape, :global) ||
        throw(ArgumentError("stiffen_measure must be :shape or :global, got $stiffen_measure"))
    stiffen > 0 && interior != :elastic &&
        throw(ArgumentError("stiffen > 0 needs interior=:elastic, got $interior"))
    stiffen > 0 && size(mesh.IEN, 1) != 10 &&
        throw(ArgumentError("stiffen > 0 needs a Tet2 (10-node) mesh, this one has " *
                            "$(size(mesh.IEN, 1))-node elements"))
    if !isnothing(quality_threshold)
        size(mesh.IEN, 1) == 10 ||
            throw(ArgumentError("the quality monitor needs a Tet2 (10-node) mesh, this one has " *
                                "$(size(mesh.IEN, 1))-node elements: pass quality_threshold=nothing"))
        0 <= quality_threshold < 1 ||
            throw(ArgumentError("quality_threshold must be in [0, 1), got $quality_threshold"))
        remesh_rounds >= 0 || throw(ArgumentError("remesh_rounds must not be negative, got $remesh_rounds"))
    end
    nN::Int = mesh.nNodes
    X_mesh::Matrix{Float64} = mesh.NodeList
    nodes = unique(nodes)
    chords = edges == :matched ? Dict{Int,Tuple{Int,Int}}() : _surface_edges(mesh.IEN, nodes)
    # :curved moves the mesh's straight-sided copy: putting a curved mid-node on its chord
    # changes the element's shape, no press did it, so the interior must not follow it (under :curved it would
    # sink a little every frame, as step 2 holds the corners when it curves the edges again)
    all_edges = edges == :matched ? nothing : _tet_edges(mesh.IEN)
    X = edges == :matched ? X_mesh : _straightened(X_mesh, all_edges)
    matched = findall(a -> !haskey(chords, a), nodes)          # all candidates, or the corners
    x = X[:, nodes[matched]]
    probe_world = contact ? _probe_in_world(probe) : nothing
    crossings, crossing_normals = zero_crossings(field.phi, field.grid)
    n̂ = _boundary_normals(mesh, X, nodes[matched])
    v_matched, u_obs = _corridor_visibility(x, n̂, crossings, crossing_normals, field.grid.delta, match.reach,
                                            partial_patch, cosd(match.max_angle_deg))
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

    solve_interior = _interior_solver(mdl, nodes; interior, β_table, χ=stiffen, measure=stiffen_measure)
    solve = edges == :matched ? solve_interior :
            _straight_inside(solve_interior, X, filter(p -> !haskey(chords, first(p)), all_edges))
    needs_gradients = !isnothing(quality_threshold) || edges == :curved || remesh == :gmsh
    Gq = needs_gradients ? get_volume_basis_functions(mesh)[2] : nothing
    u = solve(u_surface)
    # the refinement reads a NaN residual as converged
    all(isfinite, u) || error("the interior solve returned a non-finite displacement")

    curve = nothing
    if edges == :curved
        Y = X + u
        mids = [a for a in nodes if haskey(chords, a)]
        (; Δ, curved) = _surface_curving(gate, match, mesh, Y, mids, chords, crossings, crossing_normals,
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
        all(isfinite, offsets) || error("the interior solve returned a non-finite displacement")
        limit = isnothing(curve_floor) ?
                (; scale=ones(nN), acted=Int[], rounds=0, flattened=0, skipped=Int[], unresolved=Int[]) :
                _limit_curving(Y, offsets, mesh.IEN, _orientation(X, mesh.IEN, Gq); floor=curve_floor,
                               rounds=_CURVE_ROUNDS)
        isempty(limit.unresolved) ||
            @warn "edges=:curved: elements below curve_floor with straight edges" elements=limit.unresolved
        u = u + offsets .* limit.scale'
        curve = (; offsets, limit.scale, matched=count(curved), limit.acted, limit.rounds, limit.flattened,
                 limit.skipped, limit.unresolved)
    end
    edges == :matched || (u = (X - X_mesh) + u)       # from the mesh as it came, 0 at every corner
    quality = smoothing = nothing
    if !isnothing(quality_threshold)
        monitored = _monitor_and_remesh(mesh, X_mesh, u, Gq; threshold=quality_threshold, rounds=remesh_rounds)
        u, quality, smoothing = monitored.u, monitored.quality, monitored.remesh
    end
    mesh.NodeList = X_mesh + u      # a new array: callers may hold the old one
    stick_report = nothing
    if !isnothing(stick)
        moves = sticking.u[:, applied]
        stick_report = (; _stick_update!(stick, nodes[matched], mesh.NodeList, seen, contact, probe_world)...,
                        moved_max=isempty(moves) ? 0.0 : maximum(norm, eachcol(moves)))
    end
    worst_ratio = topology = nothing
    topology_seconds = 0.0
    if remesh == :gmsh
        o = _orientation(X_mesh, mesh.IEN, Gq)
        qs = zeros(mesh.ne)
        _element_quality!(zeros(mesh.ne), qs, mesh.NodeList, mesh.IEN, Gq, _tet2_jacobian_gradients(), o)
        worst_ratio = minimum(qs)
        if worst_ratio < gmsh_threshold
            topology_seconds = @elapsed topology = retetrahedralize_interior!(mdl; stick)
        end
    end
    return (; u, nodes, v, quality, remesh=smoothing, curve, stick=stick_report, worst_ratio, topology,
            topology_seconds)
end
