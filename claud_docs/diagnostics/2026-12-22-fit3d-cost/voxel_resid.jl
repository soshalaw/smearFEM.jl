include("/tmp/claude-0/s/755775517163/scratchpad/fit3d/implicit.jl")
using Statistics
grids, elems = face_grids(mdl.mesh_x, pos_gt[1])
z0 = pos_gt[1][3, side]; inner = findall((z0 .> 1e-6) .& (z0 .< h - 1e-6))
for k in (1, 6)
    X = pos_gt[k]; S = Implicit(triangles(X, grids, elems, mdl.mesh_x.IEN))
    c = vec(sum(pos_gt[1][1:2, side]; dims=2)) / length(side); w = 29.0
    f = test_field((x, y, z) -> phi(S, [x, y, z]), (c[1] - w, c[2] - w, -3.0), (c[1] + w, c[2] + w, h + 3), 1.0)
    pts, nrm = zero_crossings(f.phi, f.grid)
    # accuracy of the crossings themselves: φ at each crossing, and its normal vs the surface normal there
    dφ = [phi(S, pts[:, j]) for j in axes(pts, 2)]
    println("frame $k: $(size(pts,2)) crossings, |φ(crossing)| rms $(round(sqrt(mean(abs2, dφ)), sigdigits=3)) max $(round(maximum(abs, dφ), sigdigits=3))")
    sn = smearFEM._side_normals(mdl, X)[:, inner]; st = X[:, side[inner]]
    pr = smearFEM._gated_pairs(gate, st, sn, pts, nrm)
    u = [dot(nrm[:, o], st[:, s] - pts[:, o]) for (s, o) in eachrow(pr)]
    ang = [acosd(clamp(dot(nrm[:, o], sn[:, s] / norm(sn[:, s])), -1, 1)) for (s, o) in eachrow(pr)]
    println("   rim-free gated pairs $(size(pr,1)) / $(length(inner)): residual rms $(round(sqrt(mean(abs2, u)), sigdigits=3)) max $(round(maximum(abs, u), sigdigits=3)); normal angle mean $(round(mean(ang), digits=2))° max $(round(maximum(ang), digits=2))°")
    # residual vs node height
    zs = st[3, pr[:, 1]]
    for (lo, hi) in ((0, 5), (5, 35), (35, 41))
        sel = (zs .>= lo) .& (zs .< hi)
        any(sel) && println("     z $lo-$hi: n $(count(sel)) rms $(round(sqrt(mean(abs2, u[sel])), sigdigits=3)) mean $(round(mean(u[sel]), sigdigits=3))")
    end
end
