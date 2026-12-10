# Outward normals of a mesh's boundary nodes, for matching nodes to the measured surface (the volume
# fill's search along the normal, `volume_correspondences`, the 3D estimation cost). A node's normal is the
# sum of the cross products of the boundary faces around it (owner, 2026-12-02). It replaced ∂V/∂x, which
# vanishes at P2 corner nodes on flat faces and gave them arbitrary normals.

# Local nodes of each face of a tet: its corners, then the P2 edge nodes between them (`_basis_tet`'s order;
# Gmsh's Tet10 is reordered to it on import).
const _TET_FACES6 = (((1, 2, 3), (5, 6, 7)), ((1, 2, 4), (5, 8, 9)), ((1, 3, 4), (7, 8, 10)),
                    ((2, 3, 4), (6, 9, 10)))

# The corners of each face of a hex, in order around the face (`_HEX_LOCAL_NODES`).
const _HEX_FACE_CORNERS = ((1, 2, 3, 4), (5, 6, 7, 8), (1, 2, 6, 5), (2, 3, 7, 6), (3, 4, 8, 7), (4, 1, 5, 8))

"""
    _element_faces(shape, order) -> Vector{NamedTuple}

The faces of one element as local node indices: `corners`, in order around the face, and `nodes`, every node
on it.
"""
function _element_faces(shape::Symbol, order::Int)
    if shape == :Tet
        order in (1, 2) || throw(ArgumentError("Tet faces need basis order 1 or 2, got $order"))
        return [(; corners=collect(c), nodes=order == 1 ? collect(c) : [c..., e...]) for (c, e) in _TET_FACES6]
    elseif shape == :Hex
        ref = collect(_HEX_LOCAL_NODES[order])
        return map(collect(_HEX_FACE_CORNERS)) do c
            axis = findfirst(i -> allequal(ref[k][i] for k in c), 1:3)   # the coordinate fixed on the face
            plane = ref[c[1]][axis]
            (; corners=collect(c), nodes=findall(p -> p[axis] == plane, ref))
        end
    end
    throw(ArgumentError("node normals need a 3D mesh of Tet or Hex elements, got $shape"))
end

"""
    _boundary_faces(mesh) -> Vector{NamedTuple}

The faces on the mesh's boundary, found from its volume elements: a face no other element shares. Each as
global node indices, `corners` (in order around the face) and `nodes` (all its nodes), and the `element` it
belongs to. Needs no face lists, so it works on every 3D mesh, Gmsh or structured (the structured ones list no
side faces). Throws an `ArgumentError` when the elements' node count does not fit their label: the structured
generators build hexes when asked for `:Tet`.
"""
function _boundary_faces(mesh::AbstractMeshgrid)
    IEN, shape, order = mesh.IEN, mesh.volume_element_shape, mesh.basis_order
    local_faces = _element_faces(shape, order)
    per_element = shape == :Tet ? (4, 10)[order] : length(_HEX_LOCAL_NODES[order])
    size(IEN, 1) == per_element || throw(ArgumentError(
        "a $shape P$order element has $per_element nodes, this mesh's have $(size(IEN, 1))"))
    count = Dict{Vector{Int},Int}()          # the face's sorted corners -> how many elements have it
    for e in axes(IEN, 2), f in local_faces
        key = sort(IEN[f.corners, e])
        count[key] = get(count, key, 0) + 1
    end
    faces = NamedTuple{(:corners, :nodes, :element),Tuple{Vector{Int},Vector{Int},Int}}[]
    for e in axes(IEN, 2), f in local_faces
        corners = IEN[f.corners, e]
        count[sort(corners)] == 1 && push!(faces, (; corners, nodes=IEN[f.nodes, e], element=e))
    end
    return faces
end

"""
    _node_normals(X, IEN, faces, nodes) -> Matrix{Float64}

Outward unit normals (3 × length(nodes)) at node positions `X` (3 × nNodes): the sum of the normals of the
`faces` (`_boundary_faces`) each node is on, normalised. A face's normal is the cross product of two edges
from a corner (of a quad's diagonals), as a unit vector pointing away from the centre of the face's element:
every face around a node counts the same. Weighted by area, the larger face pulled the normal towards itself
on a coarse curved mesh (5.15° off on a 12-element cylinder; 2.58° unweighted). Only the corners enter it:
mid-nodes move on their own in the volume update, and a curved P2 face's own normal at a corner turns four
times as fast as its mid-node moves. Throws an `ArgumentError` for a node whose faces give no normal (on no
face, or faces that cancel).
"""
function _node_normals(X::AbstractMatrix, IEN::AbstractMatrix{Int}, faces, nodes::AbstractVector{Int})
    sums = zeros(3, size(X, 2))
    for f in faces
        c = f.corners
        n = length(c) == 3 ? cross(X[:, c[2]] - X[:, c[1]], X[:, c[3]] - X[:, c[1]]) :
                             cross(X[:, c[3]] - X[:, c[1]], X[:, c[4]] - X[:, c[2]])
        centre = vec(sum(view(X, :, view(IEN, :, f.element)); dims=2)) ./ size(IEN, 1)
        n = dot(n, centre - X[:, c[1]]) > 0 ? -n / norm(n) : n / norm(n)
        for a in f.nodes
            sums[:, a] .+= n
        end
    end
    n̂ = sums[:, nodes]
    lengths = sqrt.(sum(abs2, n̂; dims=1))
    off = findall(iszero, vec(lengths))
    isempty(off) || throw(ArgumentError("no boundary face gives nodes $(nodes[off]) a normal"))
    return n̂ ./ lengths
end

"""
    _boundary_normals(mesh, X, nodes) -> Matrix{Float64}

Outward unit normals (3 × length(nodes)) of boundary nodes at node positions `X` (3 × nNodes), from the faces
around each node (`_boundary_faces`, `_node_normals`).
"""
_boundary_normals(mesh::AbstractMeshgrid, X::AbstractMatrix, nodes::AbstractVector{Int}) =
    _node_normals(X, mesh.IEN, _boundary_faces(mesh), nodes)
