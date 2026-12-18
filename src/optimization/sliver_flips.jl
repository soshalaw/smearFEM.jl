# Local flips for slivers (owner, 2026-12-10; plan claud_docs/plans/2026-12-10-sliver-flips.md): a tet whose
# corner mean ratio (Jacobian) is low flattens, then inverts, while a probe presses the dough (the interior
# remesh, which only moves nodes, cannot help). A flip of an interior face or edge replaces it by tets of
# better shape. Every boundary node and face stays exactly as the fill left it; the mesh stays Tet10.
# The moves are the classical ones (2-3, 3-2, and edge removal by the best triangulation of the ring, Shewchuk
# 2002, "Two discrete optimization algorithms for the topological improvement of tetrahedral meshes").

# The largest ring of tets round an edge that edge removal tries
const _MAX_RING = 7

_key2(a::Int, b::Int) = a < b ? (a, b) : (b, a)
_sorted(t::NTuple{4,Int}) = Tuple(sort!(collect(t)))

function _key3(a::Int, b::Int, c::Int)
    a > b && ((a, b) = (b, a))
    b > c && ((b, c) = (c, b))
    a > b && ((a, b) = (b, a))
    return (a, b, c)
end

# +1 or -1: the parity of the permutation that takes the nodes `from` to the same nodes in the order `to`
function _perm_sign(from::NTuple{4,Int}, to::NTuple{4,Int})
    p = ntuple(i -> findfirst(==(to[i]), from), 4)
    inversions = sum(p[i] > p[j] for i in 1:3 for j in (i + 1):4)
    return iseven(inversions) ? 1 : -1
end

# The tet with its first two corners swapped when `s` is -1: the other orientation
_oriented(t::NTuple{4,Int}, s::Int) = s == 1 ? t : (t[2], t[1], t[3], t[4])

# The boundary of the oriented tets as a chain: sorted face => coefficient, ∂[a,b,c,d] = [b,c,d] - [a,c,d] +
# [a,b,d] - [a,b,c]. Faces the tets share with opposite orientations cancel, so what is left is the cavity's
# surface with its orientation.
function _chain(tets)
    chain = Dict{NTuple{3,Int},Int}()
    for t in tets
        faces = ((t[2], t[3], t[4]), (t[1], t[3], t[4]), (t[1], t[2], t[4]), (t[1], t[2], t[3]))
        for (k, f) in enumerate(faces)
            parity = iseven((f[1] > f[2]) + (f[1] > f[3]) + (f[2] > f[3])) ? 1 : -1
            key = _key3(f...)
            chain[key] = get(chain, key, 0) + (isodd(k) ? parity : -parity)
        end
    end
    filter!(p -> p.second != 0, chain)
    return chain
end

# The four corners of element e as a tuple, in the element's own (coherent) order
_corners(IEN::AbstractMatrix{Int}, e::Int) = (IEN[1, e], IEN[2, e], IEN[3, e], IEN[4, e])

# Corner-tet mean ratio of the tet `t` signed by the mesh orientation `o`: > 0 when it is not inside out
function _tet_quality(X::AbstractMatrix{Float64}, t::NTuple{4,Int}, o::Float64)
    return _corner_quality(X, reshape(collect(t), 4, 1), 1, o)
end

"""
    _slivers(X, IEN, o, threshold) -> Vector{Pair{Int,Float64}}

Every element whose corner tet's signed mean ratio (`_corner_quality`, the value a move is accepted on) is
below `threshold`, each with that value, the worst first. `o` is the mesh orientation: an element inside out
has a negative value.
"""
function _slivers(X::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int}, o::Float64, threshold::Real)
    low = Pair{Int,Float64}[]
    for e in axes(IEN, 2)
        q = _corner_quality(X, IEN, e, o)
        q < threshold && push!(low, e => q)
    end
    return sort!(low; by=last)
end

# The mesh while it is being flipped: nodes and elements as they are now (new mid-nodes appended, replaced
# elements swapped for new ones), what each element goes back to in the mesh as it came (`origin`), and the
# lookups every move needs, rebuilt after each accepted move.
mutable struct _FlipState
    X::Matrix{Float64}
    IEN::Matrix{Int}
    o::Float64
    origin::Vector{Vector{Int}}
    boundary_faces::Vector{NTuple{3,Int}}
    boundary_face_set::Set{NTuple{3,Int}}
    boundary_edges::Set{NTuple{2,Int}}
    face_tets::Dict{NTuple{3,Int},Vector{Int}}
    edge_tets::Dict{NTuple{2,Int},Vector{Int}}
    mid::Dict{NTuple{2,Int},Int}
    added::Vector{NTuple{3,Int}}      # (new mid-node, its two corners)
end

function _index!(st::_FlipState)
    empty!(st.face_tets); empty!(st.edge_tets); empty!(st.mid)
    for e in axes(st.IEN, 2)
        a, b, c, d = _corners(st.IEN, e)
        for f in ((a, b, c), (a, b, d), (a, c, d), (b, c, d))
            push!(get!(st.face_tets, _key3(f...), Int[]), e)
        end
        for (ia, im, ib) in _TET_EDGES
            key = _key2(st.IEN[ia, e], st.IEN[ib, e])
            push!(get!(st.edge_tets, key, Int[]), e)
            st.mid[key] = st.IEN[im, e]
        end
    end
    return st
end

function _flip_state(mesh::AbstractMeshgrid, faces, o::Float64)
    keys3 = [_key3(f.corners[1], f.corners[2], f.corners[3]) for f in faces]
    edges = Set{NTuple{2,Int}}()
    for k in keys3, (i, j) in ((1, 2), (2, 3), (1, 3))
        push!(edges, _key2(k[i], k[j]))
    end
    origin = [[e] for e in axes(mesh.IEN, 2)]
    st = _FlipState(copy(mesh.NodeList), copy(mesh.IEN), o, origin, keys3, Set(keys3), edges, Dict(), Dict(),
                    Dict(), NTuple{3,Int}[])
    return _index!(st)
end

# The slivers of the state as it is now, worst first
_slivers(st::_FlipState, threshold::Real) = _slivers(st.X, st.IEN, st.o, threshold)

# A move before it is checked: the elements it replaces (`cavity`), the corner tets that take their place,
# each
# in the element order the mesh uses (the orientation the replaced tets have), and the edge it removes.
struct _Move
    kind::Symbol
    cavity::Vector{Int}
    tets::Vector{NTuple{4,Int}}
end

"""
    _flip23(st, e, face) -> Union{_Move,Nothing}

The 2-3 flip of element `e` and its neighbour across `face` (sorted corners, not a boundary face): the three
tets round the new edge between the two apexes. `nothing` if the face has no neighbour, or the element orders
of the two do not agree (the mesh was not oriented coherently).
"""
function _flip23(st::_FlipState, e::Int, face::NTuple{3,Int})
    pair = get(st.face_tets, face, Int[])
    length(pair) == 2 || return nothing
    e2 = pair[1] == e ? pair[2] : pair[1]
    t, t2 = _corners(st.IEN, e), _corners(st.IEN, e2)
    d, d2 = only(a for a in t if !(a in face)), only(a for a in t2 if !(a in face))
    x, y, z = face
    τ = _perm_sign(t, (d, x, y, z))
    _perm_sign(t2, (d2, x, y, z)) == -τ || return nothing
    # [d,x,y,z] - [d2,x,y,z] = [d,d2,x,y] + [d,d2,y,z] + [d,d2,z,x]
    tets = [_oriented((d, d2, x, y), τ), _oriented((d, d2, y, z), τ), _oriented((d, d2, z, x), τ)]
    return _Move(:flip23, [e, e2], tets)
end

# The tets round the edge (p, q) in order: the ring of corners r_1 … r_k (the tet i holds r_i and r_i+1) and
# the elements. `nothing` unless they close into one ring.
function _edge_ring(st::_FlipState, p::Int, q::Int)
    elements = get(st.edge_tets, _key2(p, q), Int[])
    k = length(elements)
    3 <= k <= _MAX_RING || return nothing
    pairs = [Tuple(a for a in _corners(st.IEN, e) if a != p && a != q) for e in elements]
    ring, used = [pairs[1][1], pairs[1][2]], [1]       # tet i holds ring[i] and ring[i + 1]
    for i in 2:k
        j = findfirst(j -> !(j in used) && ring[i] in pairs[j], 1:k)
        isnothing(j) && return nothing
        push!(used, j)
        push!(ring, pairs[j][1] == ring[i] ? pairs[j][2] : pairs[j][1])
    end
    ring[end] == ring[1] && length(unique(ring)) == k || return nothing
    pop!(ring)
    return (; ring, elements=elements[used])
end

"""
    _remove_edge(st, p, q) -> Union{_Move,Nothing}

Removes the interior edge (p, q): the ring of `k` tets round it becomes the best triangulation of the ring's
polygon (dynamic programming over the smallest corner mean ratio, Shewchuk 2002), each triangle with p and
with q. `k = 3` is the 3-2 flip (kind `:flip32`), `k = 4 … 7` edge removal (`:remove_edge`). `nothing` if
the tets round the edge do not form a ring of 3 to 7, or are not oriented coherently.
"""
function _remove_edge(st::_FlipState, p::Int, q::Int)
    found = _edge_ring(st, p, q)
    isnothing(found) && return nothing
    (; ring, elements) = found
    k = length(ring)
    # tet i holds p, q, r_i and r_i+1; all must agree on the orientation of (p, q, r_i, r_i+1)
    signs = [_perm_sign(_corners(st.IEN, elements[i]), (p, q, ring[i], ring[mod1(i + 1, k)])) for i in 1:k]
    allequal(signs) || return nothing
    σ = signs[1]
    tri_tets(i, m, j) = (_oriented((p, ring[i], ring[m], ring[j]), σ),
                         _oriented((q, ring[i], ring[m], ring[j]), -σ))
    triangle_quality(i, m, j) = minimum(_tet_quality(st.X, t, st.o) for t in tri_tets(i, m, j))
    best = fill(Inf, k, k)         # best[i, j]: smallest quality of the best triangulation of r_i..r_j
    split = zeros(Int, k, k)
    for width in 2:(k - 1), i in 1:(k - width)
        j = i + width
        best[i, j] = -Inf
        for m in (i + 1):(j - 1)
            quality = min(best[i, m], best[m, j], triangle_quality(i, m, j))
            if quality > best[i, j]
                best[i, j], split[i, j] = quality, m
            end
        end
    end
    tets = NTuple{4,Int}[]
    pending = [(1, k)]
    while !isempty(pending)
        i, j = pop!(pending)
        j - i < 2 && continue
        m = split[i, j]
        append!(tets, tri_tets(i, m, j))
        push!(pending, (i, m), (m, j))
    end
    return _Move(k == 3 ? :flip32 : :remove_edge, elements, tets)
end

# The 6-node faces of `cols` (10 × k, Tet10) that are on the chain's surface: sorted corners => sorted nodes
function _surface_nodes(cols::AbstractMatrix{Int}, chain)
    faces = Dict{NTuple{3,Int},Vector{Int}}()
    for e in axes(cols, 2), (corners, mids) in _TET_FACES6
        key = _key3(cols[corners[1], e], cols[corners[2], e], cols[corners[3], e])
        haskey(chain, key) && (faces[key] = sort(cols[[corners..., mids...], e]))
    end
    return faces
end

# The volume a closed chain of faces encloses (divergence theorem: Σ coefficient · a·(b×c)/6 over the faces,
# taken from `centre` to keep the round-off small). Independent of the tets that were summed to get the chain.
function _chain_volume(X::AbstractMatrix{Float64}, chain, centre)
    return sum(c * dot(X[:, a] - centre, cross(X[:, b] - centre, X[:, d] - centre)) / 6
               for ((a, b, d), c) in chain)
end

# The signed volume of the oriented tet t (any translation of the nodes gives the same)
function _signed_volume(X::AbstractMatrix{Float64}, t::NTuple{4,Int})
    return det(hcat(X[:, t[2]] - X[:, t[1]], X[:, t[3]] - X[:, t[1]], X[:, t[4]] - X[:, t[1]])) / 6
end

"""
    _evaluate(st, move) -> Union{NamedTuple,Nothing}

Checks `move` on the state `st`; `nothing` when it is refused. All of these must hold: the new tets' faces
cancel to the cavity's own faces, as full 6-node faces too (so every boundary face of the cavity is kept
node for node), and their volumes sum to the volume those faces enclose (divergence theorem on the faces,
not on the old tets; to 1e-12 of the cavity's size cubed); every new tet is right side out (`o`·det > 0);
no new edge exists in the mesh outside the cavity (a duplicate edge makes the mesh non-conforming); and
the exact Bézier check of det J (`> 0`) holds on every new element once its mid-nodes are placed: a kept
edge keeps its mid-node, a new edge gets one at its chord's midpoint. Returns the new elements `cols`
(10 × k, new mid-nodes numbered after the state's nodes), the new mid-nodes (`new_nodes`: edge => node, `positions`), and the smallest corner mean ratio before
(`q_old`) and after (`q_new`) over the cavity.
"""
function _evaluate(st::_FlipState, move::_Move)
    old = [_corners(st.IEN, e) for e in move.cavity]
    chain = _chain(old)
    _chain(move.tets) == chain || return nothing
    q_new = minimum(_tet_quality(st.X, t, st.o) for t in move.tets)
    q_new > 0 || return nothing
    pairs = ((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))
    cavity_edges = Set(_key2(t[i], t[j]) for t in old for (i, j) in pairs)
    N = size(st.X, 2)
    new_nodes = Dict{NTuple{2,Int},Int}()
    positions = Vector{Float64}[]
    cols = zeros(Int, 10, length(move.tets))
    for (j, t) in enumerate(move.tets)
        cols[1:4, j] .= t
        for (ia, im, ib) in _TET_EDGES
            key = _key2(t[ia], t[ib])
            node = get(st.mid, key, 0)
            if node == 0
                node = get!(new_nodes, key) do
                    push!(positions, (st.X[:, key[1]] + st.X[:, key[2]]) / 2)
                    N + length(positions)
                end
            elseif !(key in cavity_edges)
                return nothing          # exists outside the cavity
            end
            cols[im, j] = node
        end
    end
    _surface_nodes(cols, chain) == _surface_nodes(st.IEN[:, move.cavity], chain) || return nothing
    centre = sum(st.X[:, a] for t in old for a in t) / (4 * length(old))
    size3 = maximum(norm(st.X[:, a] - centre) for t in old for a in t)^3
    cavity_volume = _chain_volume(st.X, chain, centre)
    abs(sum(_signed_volume(st.X, t) for t in move.tets) - cavity_volume) <= 1e-12 * size3 || return nothing
    # the Bézier check on a small copy: the new elements' nodes only
    nodes = unique(vec(cols))
    local_index = Dict(n => i for (i, n) in enumerate(nodes))
    Xlocal = reduce(hcat, n <= N ? st.X[:, n] : positions[n - N] for n in nodes)
    ratio = _bezier_ratios!(zeros(size(cols, 2)), Xlocal, [local_index[n] for n in cols], st.o,
                            axes(cols, 2))
    all(>(0), ratio) || return nothing
    q_old = minimum(_tet_quality(st.X, t, st.o) for t in old)
    return (; cols, new_nodes, positions, q_old, q_new)
end

# Puts an accepted move into the state: the cavity's elements out, the new ones in, the new mid-nodes
# appended.
function _apply!(st::_FlipState, move::_Move, checked)
    keep = trues(size(st.IEN, 2))
    keep[move.cavity] .= false
    replaced = sort!(unique(reduce(vcat, st.origin[move.cavity])))
    st.IEN = hcat(st.IEN[:, keep], checked.cols)
    st.origin = vcat(st.origin[keep], [replaced for _ in axes(checked.cols, 2)])
    st.X = hcat(st.X, reduce(hcat, checked.positions; init=zeros(3, 0)))
    for ((a, b), node) in checked.new_nodes
        push!(st.added, (node, a, b))
    end
    return _index!(st)
end

# The best accepted move for sliver element e: every interior face and interior edge of it, the one that
# raises the cavity's worst corner mean ratio the most. `nothing` if no move does.
function _best_move(st::_FlipState, e::Int)
    a, b, c, d = _corners(st.IEN, e)
    moves = Union{_Move,Nothing}[]
    for f in ((a, b, c), (a, b, d), (a, c, d), (b, c, d))
        key = _key3(f...)
        key in st.boundary_face_set || push!(moves, _flip23(st, e, key))
    end
    for (i, j) in ((a, b), (a, c), (a, d), (b, c), (b, d), (c, d))
        _key2(i, j) in st.boundary_edges || push!(moves, _remove_edge(st, i, j))
    end
    best, best_q = nothing, -Inf
    for move in filter(!isnothing, moves)
        checked = _evaluate(st, move)
        isnothing(checked) && continue
        if checked.q_new > checked.q_old && checked.q_new > best_q
            best, best_q = (move, checked), checked.q_new
        end
    end
    return best
end

# One pass: the thinnest sliver first; after each accepted move the slivers are found again on the new mesh. A
# sliver no move helps is left. Returns the number of moves.
function _flip_pass!(st::_FlipState, threshold::Real)
    tried = Set{NTuple{4,Int}}()
    flips = 0
    cap = 10 * length(_slivers(st, threshold)) + 10      # a safety net: each move raises a worst quality
    while flips < cap
        slivers = filter(p -> !(_sorted(_corners(st.IEN, p.first)) in tried), _slivers(st, threshold))
        isempty(slivers) && break
        e = first(slivers).first
        best = _best_move(st, e)
        if isnothing(best)
            push!(tried, _sorted(_corners(st.IEN, e)))
        else
            _apply!(st, best...)
            flips += 1
        end
    end
    return flips
end

# `A` (rows × the old nodes) on the new numbering: kept nodes where they went, each added mid-node at the
# mean of
# its two corners. `IEN` is the new connectivity (it says which corners an added mid-node lies between).
function _remap_nodes(A::AbstractMatrix, node_map::AbstractVector{Int}, added::AbstractVector{Int},
                      IEN::AbstractMatrix{Int})
    B = zeros(eltype(A), size(A, 1), count(!iszero, node_map) + length(added))
    for (old, new) in enumerate(node_map)
        new == 0 || (B[:, new] = A[:, old])
    end
    edges = _tet_edges(IEN)
    for m in added
        a, b = edges[m]
        B[:, m] = (B[:, a] + B[:, b]) / 2
    end
    return B
end

"""
    _remap_nodes(A, flips, mesh) -> Matrix

Per-node values `A` (rows × the nodes before `improve_slivers!`) on the mesh's nodes after it: kept nodes
carry their column over, a node it added gets the mean of its two corners' columns. `A` itself when `flips`
changed nothing (`node_map` is `nothing`).
"""
_remap_nodes(A::AbstractMatrix, flips, mesh::AbstractMeshgrid) =
    isnothing(flips.node_map) ? A : _remap_nodes(A, flips.node_map, flips.added, mesh.IEN)

# The nodes the new elements use, in the order of the old ones with the added ones last; old mid-nodes no
# element
# uses any more are dropped.
function _compaction(st::_FlipState, old_IEN::AbstractMatrix{Int})
    N = size(st.X, 2)
    was, is = falses(N), falses(N)
    was[vec(old_IEN)] .= true
    is[vec(st.IEN)] .= true
    n_old = N - length(st.added)
    keep = [i <= n_old ? !(was[i] && !is[i]) : is[i] for i in 1:N]
    full = cumsum(keep) .* keep
    return (; keep, full, n_old)
end

"""
    improve_slivers!(mdl::LinearElasticity; threshold=0.2, flip_rounds=3, stick=nothing)
        -> (; flips, slivers_left, node_map, added, quality, elem_map)

Flips the slivers of the model's mesh away (owner's plan, 2026-12-10, rev 5). A sliver is any element, on
the surface or inside, whose corner tet's signed mean ratio (the Jacobian measure `_corner_quality`, 1
regular, 0 flat, < 0 inside out) is below `threshold`: it flattens while a probe presses the dough and
then inverts. Each, worst first, is replaced by whichever of these moves raises the worst corner mean
ratio of the tets it touches the most: a 2-3 flip across one of its interior faces, a 3-2 flip, or
removal of one of its interior edges (rings of 4 to 7 tets, the best triangulation of the ring). A move
is refused unless it fills exactly the cavity it empties, keeps every boundary face with all six nodes,
makes no edge twice, leaves every new tet right side out and passes the exact Bézier check of det J.
Boundary nodes and faces never change, the mesh stays Tet10. The mesh keeps its mid-nodes on the edges
that stay, and a new edge gets one at its chord's midpoint.

Call it after `volume_update!`, not inside it: the results `volume_update!` returned describe the mesh as it
left it. It changes the model's mesh (`NodeList`, `IEN`, `nNodes`, `ne`, `ID`, `initial_state`, `free_nodes`,
`bottom_nodes`, `IEN_free`, `IEN_bottom`) and drops what is cached for it: the factorizations of the volume
update and of the plates. A `Stokes` model built on the mesh before cannot be solved any more (its pressure
mesh and operators are not rebuilt) and says so.

# Arguments
- `mdl::LinearElasticity`: Model on a Tet10 `MeshgridObserved`; the other meshes carry face lists and plate
sets
  that are not remapped, and are refused (`ArgumentError`).
- `threshold::Real`: `[not decided]` The corner mean ratio below which an element is a sliver.
- `flip_rounds::Int`: Passes over the slivers; a pass finds them again after every accepted move.
- `stick::Union{Nothing,StickState}`: The sticking rule's state, remapped to the new nodes (`x0` carries over,
  an added node starts at the mean of its corners', not held).

# Returns
- `flips::Int`: Moves made.
- `slivers_left::Int`: Elements still below `threshold` (corner mean ratio) after the flips.
- `node_map`: Old node -> new node (0: dropped, an old mid-node of a removed edge); `nothing` when nothing
changed.
- `added::Vector{Int}`: The new nodes (mid-nodes of new edges), numbered last.
- `quality`: `(; q, qs)` mean ratio of every new element at the quadrature points and at the 14 points, as the
  monitor takes them; `nothing` when nothing changed.
- `elem_map`: Per new element, the elements of the mesh as it came that it is or replaces; `nothing` when
nothing
  changed.
"""
function improve_slivers!(mdl::LinearElasticity; threshold::Real=0.2, flip_rounds::Int=3,
                          stick::Union{Nothing,StickState}=nothing)
    mesh = mdl.mesh
    mesh isa MeshgridObserved && mesh.volume_element_shape == :Tet && size(mesh.IEN, 1) == 10 ||
        throw(ArgumentError("improve_slivers! needs a Tet10 MeshgridObserved, this mesh is a " *
                            "$(nameof(typeof(mesh))) with $(size(mesh.IEN, 1))-node elements"))
    threshold > 0 || throw(ArgumentError("threshold must be positive, got $threshold"))
    flip_rounds >= 1 || throw(ArgumentError("flip_rounds must be at least 1, got $flip_rounds"))
    faces = _boundary_faces(mesh)
    Gq = get_volume_basis_functions(mesh)[2]
    o = _orientation(mesh.NodeList, mesh.IEN, Gq)
    slivers = _slivers(mesh.NodeList, mesh.IEN, o, threshold)
    unchanged(left) = (; flips=0, slivers_left=left, node_map=nothing, added=Int[], quality=nothing,
                       elem_map=nothing)
    isempty(slivers) && return unchanged(0)
    st = _flip_state(mesh, faces, o)
    flips = 0
    for _ in 1:flip_rounds
        n = _flip_pass!(st, threshold)
        flips += n
        n == 0 && break
    end
    left = length(_slivers(st, threshold))
    flips == 0 && return unchanged(left)
    @debug "improve_slivers!: $flips flips, $left slivers left"
    return _commit!(mdl, st, flips, left, Gq, stick)
end

# Writes the flipped state into the mesh and its caches; returns improve_slivers!'s result.
function _commit!(mdl::LinearElasticity, st::_FlipState, flips::Int, left::Int, Gq, stick)
    mesh = mdl.mesh
    c = _compaction(st, mesh.IEN)
    node_map_all = c.full
    node_map = node_map_all[1:c.n_old]
    added = node_map_all[c.n_old + 1:end][c.keep[c.n_old + 1:end]]
    new_IEN = node_map_all[st.IEN]
    initial = _remap_nodes(mesh.initial_state, node_map, added, new_IEN)
    x0 = isnothing(stick) || isempty(stick.x0) ? nothing : _remap_nodes(stick.x0, node_map, added, new_IEN)
    quality = _replace_topology!(mdl, node_map, st.X[:, c.keep], new_IEN, initial, stick, x0, Gq, st.o)
    return (; flips, slivers_left=left, node_map, added, quality, elem_map=st.origin)
end

"""
    _replace_topology!(mdl, node_map, NodeList, IEN, initial_state, stick, stick_x0, Gq, o) -> (; q, qs)

Writes a new Tet10 mesh over the model's: `NodeList` and `IEN` (new numbering), `initial_state` already on the
new nodes, `node_map` (old node -> new, 0 dropped) for the boundary lists, the stick state (`stick_x0` already
on the new nodes, or `nothing` to leave `stick` alone; held flags follow `node_map`, a new node is not held),
and drops what is cached for the old mesh. `Gq`: the mesh's quadrature gradients, `o` its orientation.
Returns the mean ratio of every new element at the quadrature points and at the 14 points.
"""
function _replace_topology!(mdl::LinearElasticity, node_map::AbstractVector{Int}, NodeList::Matrix{Float64},
                            IEN::Matrix{Int}, initial_state::AbstractMatrix, stick,
                            stick_x0::Union{Nothing,AbstractMatrix}, Gq, o::Float64)
    mesh = mdl.mesh
    boundary_zero = any(iszero, node_map[vec(mesh.IEN_free)]) || any(iszero, node_map[vec(mesh.IEN_bottom)])
    boundary_zero && error("the new mesh dropped a boundary node: a bug")
    if !isnothing(stick_x0)
        held = falses(size(initial_state, 2))
        for (old, new) in enumerate(node_map)
            new == 0 || (held[new] = stick.held[old])
        end
        stick.x0 = stick_x0
        stick.held = held
    end
    mesh.NodeList = NodeList
    mesh.IEN_free = node_map[mesh.IEN_free]
    mesh.IEN_bottom = node_map[mesh.IEN_bottom]
    mesh.free_nodes = node_map[mesh.free_nodes]
    mesh.bottom_nodes = node_map[mesh.bottom_nodes]
    mesh.IEN = IEN
    mesh.nNodes = size(NodeList, 2)
    mesh.ne = size(IEN, 2)
    mesh.ID = _dof_ids(3, mesh.nNodes)
    mesh.initial_state = initial_state
    delete!(_VOLUME_SYSTEMS, mesh)
    delete!(_SQUEEZE_PLATES, mesh)
    _TOPOLOGY_CHANGED[mesh] = true
    Gs = _tet2_jacobian_gradients()
    q, qs = zeros(mesh.ne), zeros(mesh.ne)
    _element_quality!(q, qs, mesh.NodeList, mesh.IEN, Gq, Gs, o)
    return (; q, qs)
end
