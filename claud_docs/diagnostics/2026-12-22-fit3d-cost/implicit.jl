# Implicit surface of a FEM frame: signed distance to its Q2 boundary, each 9-node face split into 8 triangles.
using NearestNeighbors, LinearAlgebra
const IX = include("/tmp/claude-0/s/755775517163/scratchpad/fit3d/diag_setup.jl")

# The 9 nodes of each boundary face as a 3×3 grid (corner, edge, corner / edge, centre, edge / ...), found once
# on the start geometry; the same layout holds for every frame.
function face_grids(mesh, X0)
    grids = Matrix{Int}[]
    for f in smearFEM._boundary_faces(mesh)
        c = f.corners
        rest = setdiff(f.nodes, c)
        mid(a, b) = rest[argmin([norm(X0[:, r] - (X0[:, a] + X0[:, b]) / 2) for r in rest])]
        m12, m23, m34, m41 = mid(c[1], c[2]), mid(c[2], c[3]), mid(c[3], c[4]), mid(c[4], c[1])
        ctr = only(setdiff(rest, [m12, m23, m34, m41]))
        push!(grids, [c[1] m12 c[2]; m41 ctr m23; c[4] m34 c[3]])
    end
    return grids, [f.element for f in smearFEM._boundary_faces(mesh)]
end

# Triangles of a frame, oriented away from the owning element's centre.
function triangles(X, grids, elems, IEN)
    T = NTuple{3,Vector{Float64}}[]
    for (g, e) in zip(grids, elems)
        ce = vec(sum(X[:, IEN[:, e]]; dims=2)) / size(IEN, 1)
        for i in 1:2, j in 1:2
            a, b, c, d = X[:, g[i, j]], X[:, g[i, j+1]], X[:, g[i+1, j+1]], X[:, g[i+1, j]]
            for t in ((a, b, c), (a, c, d))
                n = cross(t[2] - t[1], t[3] - t[1])
                push!(T, dot(n, (t[1] + t[2] + t[3]) / 3 - ce) >= 0 ? t : (t[1], t[3], t[2]))
            end
        end
    end
    return T
end

# Closest point on a triangle (Ericson, Real-Time Collision Detection 5.1.5).
function closest_on_tri(p, a, b, c)
    ab, ac, ap = b - a, c - a, p - a
    d1, d2 = dot(ab, ap), dot(ac, ap); (d1 <= 0 && d2 <= 0) && return a
    bp = p - b; d3, d4 = dot(ab, bp), dot(ac, bp); (d3 >= 0 && d4 <= d3) && return b
    vc = d1 * d4 - d3 * d2
    (vc <= 0 && d1 >= 0 && d3 <= 0) && return a + d1 / (d1 - d3) * ab
    cp = p - c; d5, d6 = dot(ab, cp), dot(ac, cp); (d6 >= 0 && d5 <= d6) && return c
    vb = d5 * d2 - d1 * d6
    (vb <= 0 && d2 >= 0 && d6 <= 0) && return a + d2 / (d2 - d6) * ac
    va = d3 * d6 - d5 * d4
    (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) && return b + (d4 - d3) / ((d4 - d3) + (d5 - d6)) * (c - b)
    den = 1 / (va + vb + vc)
    return a + ab * (vb * den) + ac * (vc * den)
end

struct Implicit
    T::Vector{NTuple{3,Vector{Float64}}}
    N::Vector{Vector{Float64}}
    tree::KDTree
end
function Implicit(T)
    N = [normalize(cross(t[2] - t[1], t[3] - t[1])) for t in T]
    Implicit(T, N, KDTree(reduce(hcat, [(t[1] + t[2] + t[3]) / 3 for t in T])))
end
# φ(p): signed distance (point-to-plane at the closest point: the closest triangle's outward normal),
# searching the k triangles with the nearest centroids.
function phi(S::Implicit, p; k=24)
    best, bd, bi = Inf, Inf, 0
    for i in knn(S.tree, p, k)[1]
        q = closest_on_tri(p, S.T[i]...)
        d = norm(p - q)
        d < bd && ((bd, best, bi) = (d, dot(S.N[i], p - q), i))
    end
    return bd < 1e-14 ? 0.0 : sign(best) * bd
end
