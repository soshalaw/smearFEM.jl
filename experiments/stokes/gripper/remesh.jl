# Remeshing a deformed body: its narrow-band signed distance on a grid (the perception-like field of
# `sd_field`), then `mesh_from_field` through `field_stokes`. Inside = in one of the 8 straight sub-tets of a
# Tet10 (split through its mid-nodes: the deformed P2 edges are curved); distance = to the 4 straight
# sub-triangles of each Tri6 of the free surface (the table plane is sealed by the mesher).

# Tet10 node order of the meshes here: corners 1-4, mid-nodes 5 (1,2), 6 (2,3), 7 (1,3), 8 (1,4), 9 (2,4), 10
# (3,4).
const _SUBTETS = ((1, 5, 7, 8), (5, 2, 6, 9), (7, 6, 3, 10), (8, 9, 10, 4),
                  (7, 9, 5, 8), (7, 9, 8, 10), (7, 9, 10, 6), (7, 9, 6, 5))
const _SUBTRIS = ((1, 4, 6), (4, 2, 5), (6, 5, 3), (4, 5, 6))

# Distance from p to triangle (a, b, c), all 3-tuples (Ericson, Real-Time Collision Detection, 5.1.5); tuples
# keep the inner loop free of allocations.
_sub(u, v) = (u[1] - v[1], u[2] - v[2], u[3] - v[3])
_dot(u, v) = u[1] * v[1] + u[2] * v[2] + u[3] * v[3]
_len(u) = sqrt(_dot(u, u))
_axpy(u, t, v) = (u[1] - t * v[1], u[2] - t * v[2], u[3] - t * v[3])        # u − t v
function _tri_distance(p, a, b, c)
    ab, ac, ap = _sub(b, a), _sub(c, a), _sub(p, a)
    d1, d2 = _dot(ab, ap), _dot(ac, ap)
    (d1 <= 0 && d2 <= 0) && return _len(ap)
    bp = _sub(p, b)
    d3, d4 = _dot(ab, bp), _dot(ac, bp)
    (d3 >= 0 && d4 <= d3) && return _len(bp)
    vc = d1 * d4 - d3 * d2
    (vc <= 0 && d1 >= 0 && d3 <= 0) && return _len(_axpy(ap, d1 / (d1 - d3), ab))
    cp = _sub(p, c)
    d5, d6 = _dot(ab, cp), _dot(ac, cp)
    (d6 >= 0 && d5 <= d6) && return _len(cp)
    vb = d5 * d2 - d1 * d6
    (vb <= 0 && d2 >= 0 && d6 <= 0) && return _len(_axpy(ap, d2 / (d2 - d6), ac))
    va = d3 * d6 - d5 * d4
    (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) &&
        return _len(_axpy(bp, (d4 - d3) / ((d4 - d3) + (d5 - d6)), _sub(c, b)))
    den = 1 / (va + vb + vc)
    return _len(_axpy(_axpy(ap, vb * den, ab), vc * den, ac))
end

_index_range(lo, hi, c0, Δ, n) = max(1, floor(Int, (lo - c0) / Δ) + 1):min(n, ceil(Int, (hi - c0) / Δ) + 1)

"""
    body_field(mdl, X; Δ=0.5, μ=3.0, depth=3.0, tz=3.0, margin=8.0) -> (phi, grid, tz)

The signed distance of the body (model `mdl` at node positions X) on a grid of spacing Δ over its bounding box
plus `margin`, in the convention of `sd_field`: the table at height tz in the grid, NaN below it, beyond μ
outside and beyond `depth` inside (the mesher fills enclosed NaN as inside, so a thin band suffices). For
`field_stokes` / `remesh`. The distances are threaded over the surface triangles.
"""
function body_field(mdl::Stokes, X::AbstractMatrix; Δ=0.5, μ=3.0, depth=3.0, tz=3.0, margin=8.0)
    T, F = mdl.mesh_x.IEN, mdl.mesh_u.IEN_sides
    size(T, 1) == 10 && size(F, 1) == 6 ||
        throw(ArgumentError("body_field needs Tet10 elements and Tri6 faces"))
    lo = [minimum(view(X, 1, :)) - margin, minimum(view(X, 2, :)) - margin, 0.0]
    shape = [ceil(Int, (maximum(view(X, 1, :)) + margin - lo[1]) / Δ) + 1,
             ceil(Int, (maximum(view(X, 2, :)) + margin - lo[2]) / Δ) + 1,
             ceil(Int, (maximum(view(X, 3, :)) + tz + margin) / Δ) + 1]
    grid = PerceptionGrid(lo, Δ, [0, 0, 0], shape)
    xs, ys, zs = smearFEM._grid_centres(grid)
    Y = copy(X)
    Y[3, :] .+= tz                                                  # body coordinates → grid coordinates
    inside = falses(shape...)
    for e in axes(T, 2), st in _SUBTETS
        P = [Y[:, T[k, e]] for k in st]
        A = hcat(P[2] - P[1], P[3] - P[1], P[4] - P[1])
        abs(det(A)) < 1e-14 && continue
        Ai = inv(A)
        rng = [_index_range(minimum(p[a] for p in P), maximum(p[a] for p in P), lo[a], Δ, shape[a])
               for a in 1:3]
        for k in rng[3], j in rng[2], i in rng[1]
            inside[i, j, k] && continue
            λ = Ai * ([xs[i], ys[j], zs[k]] - P[1])
            all(>=(-1e-12), λ) && sum(λ) <= 1 + 1e-12 && (inside[i, j, k] = true)
        end
    end
    reach = max(μ, depth)
    pt(k) = (Y[1, k], Y[2, k], Y[3, k])
    chunks = collect(Iterators.partition(axes(F, 2), cld(size(F, 2), Threads.nthreads())))
    parts = [fill(Inf, shape...) for _ in chunks]
    Threads.@threads for ch in eachindex(chunks)
        dist = parts[ch]
        for f in chunks[ch], (a, b, c) in _SUBTRIS
            pa, pb, pc = pt(F[a, f]), pt(F[b, f]), pt(F[c, f])
            band(q) = _index_range(min(pa[q], pb[q], pc[q]) - reach, max(pa[q], pb[q], pc[q]) + reach,
                                   lo[q], Δ, shape[q])
            for k in band(3), j in band(2), i in band(1)
                d = _tri_distance((xs[i], ys[j], zs[k]), pa, pb, pc)
                d < dist[i, j, k] && (dist[i, j, k] = d)
            end
        end
    end
    dist = reduce((u, v) -> min.(u, v), parts)
    phi = Array{Float32}(undef, shape...)
    for k in axes(phi, 3), j in axes(phi, 2), i in axes(phi, 1)
        d = inside[i, j, k] ? -dist[i, j, k] : dist[i, j, k]
        phi[i, j, k] = (zs[k] < tz || d > μ || d < -depth) ? NaN : d
    end
    return phi, grid, tz
end

# Area of the free surface (the straight sub-triangles of its Tri6 faces).
function _free_area(m::Stokes)
    X, F = m.mesh_x.NodeList, m.mesh_u.IEN_sides
    A = 0.0
    for f in axes(F, 2), (a, b, c) in _SUBTRIS
        A += norm(cross(X[:, F[b, f]] - X[:, F[a, f]], X[:, F[c, f]] - X[:, F[a, f]])) / 2
    end
    return A
end

_volume(m::Stokes) = mesh_volume(m, smearFEM.StokesBasisCache(m))

"""
    remesh(mdl, X; elem_size, Δ, η=mdl.η[1], conform=true, keep_volume=false, vol_tol=1e-3) -> Stokes

A new model of the body at node positions X: its signed distance field (`body_field`, spacing Δ) meshed again
with elements of size `elem_size` mm. Without `conform` (`mesh_from_field`'s boundary nodes on the zero
crossings, sharp edges kept) marching cubes bevels the convex edges again at every remesh: −1 % volume per
remesh at Δ 1, −0.4 % at Δ 0.5, against +0.3 % / +0.06 % with it (three remeshes of the cube: outline IoU
0.989 / 0.999). With `keep_volume` the field is offset by δ = ΔV / (free-surface area) and meshed once more
when the volume is off by more than `vol_tol` (it keeps the volume but pushes flat faces out: the outline
drifts).
"""
function remesh(mdl::Stokes, X::AbstractMatrix; elem_size, Δ, η=mdl.η[1], conform::Bool=true,
                keep_volume::Bool=false, vol_tol=1e-3)
    phi, grid, tz = body_field(mdl, X; Δ)
    m = field_stokes(phi, grid, tz; elem_size, η, conform)
    keep_volume || return m
    Xm = mdl.mesh_x.NodeList
    mdl.mesh_x.NodeList = Matrix{Float64}(X)
    V0 = _volume(mdl)
    mdl.mesh_x.NodeList = Xm
    V = _volume(m)
    abs(V / V0 - 1) <= vol_tol && return m
    δ = (V0 - V) / _free_area(m)
    m2 = field_stokes(phi .- Float32(δ), grid, tz; elem_size, η, conform)
    @info "remesh: volume $(round(100 * (V / V0 - 1), digits=2)) % → offset $(round(δ, digits=3)) mm → " *
          "$(round(100 * (_volume(m2) / V0 - 1), digits=2)) %"
    return m2
end
