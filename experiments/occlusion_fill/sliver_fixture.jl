# Small Tet10 meshes made by hand, for the tests of `improve_slivers!` (test/sliver_flips_test.jl) and for the
# drivers' warm-up, which must run the flip code once before the timed steps (a real run has no sliver at
# step 1).
using smearFEM, LinearAlgebra

const SF = smearFEM

"""
    tet10_mesh(corners, tets; moved=corners, reverse=false) -> LinearElasticity

A Tet10 `MeshgridObserved` from `corners` (3 × n) and `tets` (4-tuples of corner indices). Every tet is
ordered
so that its corner determinant is positive on `corners` (negative with `reverse`: the mirror-image mesh); the
nodes are then put at `moved`, so a tet that `moved` turns inside out stays inside out in its own order, as in
a run. Mid-nodes sit on the chords of `moved`. The boundary faces are the faces one tet has; the ones with
every corner at the lowest z are `IEN_bottom`, the rest `IEN_free`.
"""
function tet10_mesh(corners::AbstractMatrix, tets; moved::AbstractMatrix=corners, reverse::Bool=false)
    X = Matrix{Float64}(moved)
    mids = Dict{NTuple{2,Int},Int}()
    columns = Vector{Vector{Int}}()
    for t in tets
        edges = hcat(corners[:, t[2]] - corners[:, t[1]], corners[:, t[3]] - corners[:, t[1]],
                     corners[:, t[4]] - corners[:, t[1]])
        (det(edges) > 0) == !reverse || (t = (t[2], t[1], t[3], t[4]))
        column = collect(t)
        for (ia, _, ib) in smearFEM._TET_EDGES
            key = minmax(t[ia], t[ib])
            push!(column, get!(mids, key) do
                X = hcat(X, (X[:, key[1]] + X[:, key[2]]) / 2)
                size(X, 2)
            end)
        end
        push!(columns, column)
    end
    IEN = reduce(hcat, columns)
    mesh = MeshgridObserved(; NodeList=X, IEN, ID=smearFEM._dof_ids(3, size(X, 2)), basis_order=2,
                            nNodes=size(X, 2), ne=size(IEN, 2))
    faces = smearFEM._boundary_faces(mesh)
    bottom = [all(a -> X[3, a] < minimum(X[3, :]) + 1e-9, f.corners) for f in faces]
    mesh.IEN_bottom = reduce(hcat, [f.nodes for f in faces[bottom]]; init=zeros(Int, 6, 0))
    mesh.IEN_free = reduce(hcat, [f.nodes for f in faces[.!bottom]]; init=zeros(Int, 6, 0))
    mesh.bottom_nodes, mesh.free_nodes = unique(vec(mesh.IEN_bottom)), unique(vec(mesh.IEN_free))
    return LinearElasticity(; mesh, λ=1.0, μ=1.0)
end

"""
    slab_tets(nx, ny, nz) -> (corners, tets)

A slab of nx × ny × nz unit cubes, six tets each (Freudenthal): corners 3 × n with node (i, j, k) at
(i, j, k − nz), so the top is z = 0, and the tets as 4-tuples. Node (i, j, k) is number
`1 + i + (nx + 1) (j + (ny + 1) k)`.
"""
function slab_tets(nx::Int, ny::Int, nz::Int)
    id(i, j, k) = 1 + i + (nx + 1) * (j + (ny + 1) * k)
    corners = Float64[c for k in 0:nz for j in 0:ny for i in 0:nx for c in (i, j, k - nz)]
    tets = NTuple{4,Int}[]
    orders = ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))   # the six paths along a cube
    for k in 0:(nz - 1), j in 0:(ny - 1), i in 0:(nx - 1), order in orders
        cell = [i, j, k]
        path = [id(cell...)]
        for axis in order
            cell[axis] += 1
            push!(path, id(cell...))
        end
        push!(tets, Tuple(path))
    end
    return reshape(corners, 3, :), tets
end

"""
    sliver_slab() -> LinearElasticity

A 3 × 3 × 2 slab with one interior node (22) lifted to 0.12 below the top surface, nearly under the middle
of its surface faces: surface slivers (apex height over mean edge 0.10) that two flips remove.
"""
function sliver_slab()
    corners, tets = slab_tets(3, 3, 2)
    moved = copy(corners)
    moved[:, 22] .+= (-0.0138, -0.0823, 0.8816)
    return tet10_mesh(corners, tets; moved)
end

orientation(mesh) = SF._orientation(mesh.NodeList, mesh.IEN, get_volume_basis_functions(mesh)[2])
flip_state(mdl) = SF._flip_state(mdl.mesh, SF._boundary_faces(mdl.mesh), orientation(mdl.mesh))

# nodes 1-3 the shared face, 4 and 5 the apexes (above and below it)
bipyramid() = [1.0 -0.5 -0.5 0.0 0.0; 0.0 0.866 -0.866 0.0 0.0; 0.0 0.0 0.0 0.8 -0.8]

# a polygon of n corners round the z axis (corner `reflex` pulled in), then the edge's ends p = n + 1 and q
# = n + 2
function ring_mesh(n; reflex=0)
    r = [i == reflex ? 0.15 : 1.0 for i in 1:n]
    ring = [r[i] * cospi(2 * (i - 1) / n) for i in 1:n], [r[i] * sinpi(2 * (i - 1) / n) for i in 1:n]
    corners = [ring[1]' ; ring[2]' ; zeros(1, n)]
    corners = hcat(corners, [0.0 0.0; 0.0 0.0; 1.0 -1.0])
    return tet10_mesh(corners, [(n + 1, n + 2, i, mod1(i + 1, n)) for i in 1:n])
end

# One accepted move of each kind on the hand-made meshes of the tests (2-3, 3-2, edge removal on a ring of
# 5), for the drivers' warm-up: `improve_slivers!` on a real run's sliver may take any of them. The kinds.
function accepted_move_kinds()
    three = [(4, 5, 1, 2), (4, 5, 2, 3), (4, 5, 3, 1)]
    cases = ((tet10_mesh(bipyramid(), [(4, 1, 2, 3), (5, 1, 2, 3)]), st -> SF._flip23(st, 1, (1, 2, 3))),
             (tet10_mesh(bipyramid(), three), st -> SF._remove_edge(st, 4, 5)),
             (ring_mesh(5), st -> SF._remove_edge(st, 6, 7)))
    return map(cases) do (mdl, make_move)
        st = flip_state(mdl)
        move = make_move(st)
        checked = SF._evaluate(st, move)
        isnothing(checked) && error("warm-up: the $(move.kind) move was refused")
        SF._apply!(st, move, checked)
        move.kind
    end
end
