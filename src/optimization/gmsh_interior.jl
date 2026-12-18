# Interior re-tetrahedralisation with Gmsh (owner, 2026-12-11; plan claud_docs/plans/2026-12-11-gmsh-interior-remesh.md):
# the surface (every boundary face with its six nodes) stays exactly as the fill left it and Gmsh fills the inside
# with new tets. Replaces the monitor's smoothing and the sliver flips on the fill path.

# Gmsh's output nodes are numbered from 1 as the input's: the boundary corners are tags 1..nC, so nothing is
# looked up by position.

"""
    _gmsh_fill(P, T, h) -> (; X, tets)

Meshes the inside of the closed triangulated surface with corners `P` (3 × nC) and triangles `T` (3 × nT,
columns of 1..nC) with Gmsh, at order 1 and element size at most `h`, the surface's triangles fixed. `X` are the
nodes by Gmsh tag (3 × n; the first nC are `P`), `tets` the tets as 4 × m tags.
"""
function _gmsh_fill(P::Matrix{Float64}, T::Matrix{Int}, h::Real)
    nC = size(P, 2)
    lock(GMSH_LOCK) do
        _gmsh_initialize()
        # Gmsh's options outlive gmsh.clear(): set the ones used here, put them back afterwards
        names = ("General.Terminal", "Mesh.MeshSizeMax", "Mesh.Optimize")
        before = [gmsh.option.getNumber(n) for n in names]
        failed = true
        try
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.clear()
            gmsh.model.add("interior")
            s = gmsh.model.addDiscreteEntity(2)
            gmsh.model.mesh.addNodes(2, s, collect(1:nC), vec(P))
            gmsh.model.mesh.addElementsByType(s, 2, Int[], vec(T))
            loop = gmsh.model.geo.addSurfaceLoop([s])
            gmsh.model.geo.addVolume([loop])
            gmsh.model.geo.synchronize()
            gmsh.option.setNumber("Mesh.MeshSizeMax", h)
            gmsh.option.setNumber("Mesh.Optimize", 1)
            gmsh.model.mesh.generate(3)
            tags, xyz, _ = gmsh.model.mesh.getNodes()
            X = zeros(3, Int(maximum(tags)))
            X[:, Int.(tags)] = reshape(xyz, 3, :)
            _, nodes = gmsh.model.mesh.getElementsByType(4)
            failed = false
            return (; X, tets=reshape(Int.(nodes), 4, :))
        finally
            if failed
                # after a failed generate (e.g. a surface that crosses itself) Gmsh meshes nothing until it is
                # restarted; its options are back at their defaults then
                gmsh.finalize()
                gmsh.initialize()
            else
                gmsh.clear()
                foreach((n, v) -> gmsh.option.setNumber(n, v), names, before)
            end
        end
    end
end

# The triangles that belong to one tet only, as sorted node triples
function _outer_faces(tets::AbstractMatrix{Int})
    count = Dict{NTuple{3,Int},Int}()
    for e in axes(tets, 2), (i, j, k) in ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))
        key = _key3(tets[i, e], tets[j, e], tets[k, e])
        count[key] = get(count, key, 0) + 1
    end
    return Set(k for (k, c) in count if c == 1)
end

"""
    _containing_tets(X, IEN, points; tol=1e-6) -> (; corners, weights)

For each of `points` (3 × n) the old corner tet that holds it: its four corner nodes (4 × n) and the
barycentric weights of the point in it (4 × n). The tets whose centroids are nearest are tried; one holding the
point within `tol` wins, else the weights are those of the tet it is nearest to, clamped to ≥ 0 and
renormalised.
"""
function _containing_tets(X::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int}, points::AbstractMatrix{Float64};
                          tol::Real=1e-6)
    centroids = reduce(hcat, sum(X[:, IEN[1:4, e]]; dims=2) / 4 for e in axes(IEN, 2))
    candidates, _ = knn(KDTree(centroids), points, min(30, size(IEN, 2)), true)
    corners, weights = zeros(Int, 4, size(points, 2)), zeros(4, size(points, 2))
    for j in axes(points, 2)
        best, best_min = nothing, -Inf
        for e in candidates[j]
            a, b, c, d = eachcol(X[:, IEN[1:4, e]])
            λ = hcat(b - a, c - a, d - a) \ (points[:, j] - a)
            w = [1 - sum(λ); λ]
            all(isfinite, w) || continue
            minimum(w) > best_min && ((best, best_min) = ((e, w), minimum(w)))
            minimum(w) >= -tol && break
        end
        e, w = best
        w = max.(w, 0.0)
        corners[:, j], weights[:, j] = IEN[1:4, e], w / sum(w)
    end
    return (; corners, weights)
end

# Mean length of the corner edges of the Tet10 mesh's elements
function _mean_corner_edge(X::AbstractMatrix{Float64}, IEN::AbstractMatrix{Int})
    lengths = [norm(X[:, IEN[ia, e]] - X[:, IEN[ib, e]]) for e in axes(IEN, 2) for (ia, _, ib) in _TET_EDGES]
    return sum(lengths) / length(lengths)
end

"""
    retetrahedralize_interior!(mdl::LinearElasticity; elem_size=nothing, stick=nothing)
        -> (; node_map, added, quality, n_invalid)

Replaces the tets inside the model's mesh by new ones from Gmsh (owner, 2026-12-11), the surface staying exactly
as it is: every boundary face (`IEN_free`, `IEN_bottom`) keeps its six nodes, their positions (curved ones
too) and its place in the mesh; the old interior nodes are dropped and new ones made. Gmsh meshes the inside
of the boundary's corner triangles (order 1, element size at most `elem_size`, its optimiser on); that every
triangle is kept, with no node added on the surface, is checked (`ErrorException` otherwise, the mesh
untouched). Every new tet is put in the orientation of the mesh, and made a Tet10: an edge of a boundary face
takes the face's mid-node, any other a new node at its chord's midpoint.

`initial_state` (and the `stick`'s `x0`) of a new node is interpolated, linearly in barycentric coordinates,
over the old corner tet that holds it; the surface nodes keep theirs, and a new node is not held. The mesh
fields and caches are replaced as `improve_slivers!` does (`_replace_topology!`): a `Stokes` model built on the
old mesh cannot be solved any more.

# Arguments
- `mdl::LinearElasticity`: Model on a Tet10 `MeshgridObserved` (`ArgumentError` otherwise).
- `elem_size`: Gmsh's largest element size in mm; `nothing`: the mean corner edge length of the mesh now.
- `stick::Union{Nothing,StickState}`: The sticking rule's state, remapped to the new nodes.

# Returns
- `node_map`: Old node -> new node (0: dropped, an old interior node).
- `added::Vector{Int}`: The new nodes, numbered last.
- `quality`: `(; q, qs)` mean ratio of every new element at the quadrature points and at the 14 points.
- `n_invalid::Int`: New elements whose exact Bézier bound of det J (`_bezier_ratios!`) is not above 0.
"""
function retetrahedralize_interior!(mdl::LinearElasticity; elem_size::Union{Nothing,Real}=nothing,
                                    stick::Union{Nothing,StickState}=nothing)
    mesh = mdl.mesh
    mesh isa MeshgridObserved && mesh.volume_element_shape == :Tet && size(mesh.IEN, 1) == 10 ||
        throw(ArgumentError("retetrahedralize_interior! needs a Tet10 MeshgridObserved, this mesh is a " *
                            "$(nameof(typeof(mesh))) with $(size(mesh.IEN, 1))-node elements"))
    X, IEN = mesh.NodeList, mesh.IEN
    Gq = get_volume_basis_functions(mesh)[2]
    o = _orientation(X, IEN, Gq)
    h = isnothing(elem_size) ? _mean_corner_edge(X, IEN) : Float64(elem_size)

    # the surface: corner triangles for Gmsh, every node on it kept
    triangles = hcat(mesh.IEN_free[1:3, :], mesh.IEN_bottom[1:3, :])
    corner_nodes = sort!(unique(vec(triangles)))
    local_id(a) = searchsortedfirst(corner_nodes, a)
    T = local_id.(triangles)
    mid_of = Dict(_key2(IEN[ia, e], IEN[ib, e]) => IEN[im, e] for e in axes(IEN, 2) for (ia, im, ib) in _TET_EDGES)
    surface_mid = Dict(k => mid_of[k] for t in eachcol(triangles) for k in
                       (_key2(t[1], t[2]), _key2(t[2], t[3]), _key2(t[1], t[3])))
    surface = sort!(unique(vcat(corner_nodes, collect(values(surface_mid)))))
    node_map = zeros(Int, mesh.nNodes)
    node_map[surface] = 1:length(surface)

    nC, nS = length(corner_nodes), length(surface)
    P = X[:, corner_nodes]
    gmsh_mesh = _gmsh_fill(P, T, h)
    gmsh_mesh.X[:, 1:nC] ≈ P && _outer_faces(gmsh_mesh.tets) == Set(_key3(t...) for t in eachcol(T)) ||
        error("Gmsh did not keep the boundary: its outer triangles or nodes differ from the surface given")

    # new corner nodes: Gmsh's interior ones after the surface's, in tag order
    new_tags = sort!(unique(filter(>(nC), vec(gmsh_mesh.tets))))
    corner_id(tag) = tag <= nC ? node_map[corner_nodes[tag]] : nS + searchsortedfirst(new_tags, tag)
    positions = [X[:, surface] gmsh_mesh.X[:, new_tags]]
    columns = Vector{Vector{Int}}()
    mid_id = Dict(_key2(node_map[a], node_map[b]) => node_map[m] for ((a, b), m) in surface_mid)
    for tet in eachcol(gmsh_mesh.tets)
        c = corner_id.(tet)
        # the mesh's orientation: o * det [b-a, c-a, d-a] > 0
        d = det(hcat((positions[:, c[i]] - positions[:, c[1]] for i in 2:4)...))
        o * d > 0 || ((c[1], c[2]) = (c[2], c[1]))
        column = copy(c)
        for (ia, _, ib) in _TET_EDGES
            key = _key2(c[ia], c[ib])
            push!(column, get!(mid_id, key) do
                positions = hcat(positions, (positions[:, key[1]] + positions[:, key[2]]) / 2)
                size(positions, 2)
            end)
        end
        push!(columns, column)
    end
    new_IEN = reduce(hcat, columns)

    # surface nodes carry their values, new ones the old mesh's, interpolated
    n_new = size(positions, 2) - nS
    held = _containing_tets(X, IEN, positions[:, nS + 1:end])
    interpolated(A) = [A[:, surface] reduce(hcat, (A[:, held.corners[:, j]] * held.weights[:, j]) for j in 1:n_new)]
    stick_x0 = isnothing(stick) || isempty(stick.x0) ? nothing : interpolated(stick.x0)
    initial = interpolated(mesh.initial_state)
    quality = _replace_topology!(mdl, node_map, positions, new_IEN, initial, stick, stick_x0, Gq, o)
    n_invalid = count(!(>(0)), _bezier_ratios(mesh.NodeList, mesh.IEN, o))
    @debug "retetrahedralize_interior!: $(mesh.ne) tets, $n_new new nodes, $n_invalid invalid"
    return (; node_map, added=collect(nS + 1:size(positions, 2)), quality, n_invalid)
end
