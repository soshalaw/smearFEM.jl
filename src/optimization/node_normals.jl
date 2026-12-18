# Outward normals of a mesh's boundary nodes, for matching nodes to the measured surface (the volume
# fill's search along the normal, `volume_correspondences`, the 3D estimation cost). A node's normal is the
# sum of the cross products of the boundary faces around it (owner, 2026-12-02). It replaced ∂V/∂x, which
# vanishes at P2 corner nodes on flat faces and gave them arbitrary normals.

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
