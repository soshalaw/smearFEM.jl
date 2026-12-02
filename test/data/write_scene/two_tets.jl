# Two Tet10 elements sharing a face, in smearFEM's (= VTK's Lagrange) node order: corners, then the mid-nodes
# of the edges (1,2), (2,3), (1,3), (1,4), (2,4), (3,4). The input of write_scene_test.jl and make_fixture.jl.
function two_tets()
    corners = [0.0 1.0 0.0 0.0 1.0; 0.0 0.0 1.0 0.0 1.0; 0.0 0.0 0.0 1.0 1.0]
    edges = ((1, 2), (2, 3), (1, 3), (1, 4), (2, 4), (3, 4), (2, 5), (3, 5), (4, 5))
    X = hcat(corners, [(corners[:, a] + corners[:, b]) / 2 for (a, b) in edges]...)
    IEN = [1 2; 2 3; 3 4; 4 5; 6 7; 7 11; 8 10; 9 12; 10 13; 11 14]
    return X, IEN
end

# Two steps of the scene as today's write_scene calls write it: positions and one point field "p".
function two_steps()
    X, IEN = two_tets()
    nodes = [X, X .+ [0.1, -0.05, 0.02]]
    p = [X[1, :] .+ 0.5, X[2, :] .* X[3, :]]
    return nodes, IEN, p
end
