include("/tmp/claude-0/s/755775517163/scratchpad/fit3d/implicit.jl")
using Statistics
grids, elems = face_grids(mdl.mesh_x, pos_gt[1])
function phi_all(S, p)
    bd, best = Inf, 0.0
    for i in eachindex(S.T)
        q = closest_on_tri(p, S.T[i]...); d = norm(p - q)
        d < bd && ((bd, best) = (d, dot(S.N[i], p - q)))
    end
    bd < 1e-14 ? 0.0 : sign(best) * bd
end
X = pos_gt[1]; S = Implicit(triangles(X, grids, elems, mdl.mesh_x.IEN))
A = reduce(hcat, [norm(t[2]-t[1]) for t in S.T]); println("triangle edge length: median $(median(A)) max $(maximum(A))")
c = vec(sum(X[1:2, side]; dims=2)) / length(side)
function scan(S, c)
    xs, zs = (c[1]-29):1.0:(c[1]+29), -3.0:1.0:43.0
    n = bad = signbad = 0; worst = 0.0
    for x in xs, y in (c[2]-29):1.0:(c[2]+29), z in zs
        a = phi_all(S, [x, y, z]); abs(a) > 3 && continue
        b = phi(S, [x, y, z]); n += 1
        abs(a - b) > 1e-9 && (bad += 1; worst = max(worst, abs(a - b)); sign(a) != sign(b) && (signbad += 1))
    end
    return n, bad, signbad, worst
end
n, bad, signbad, worst = scan(S, c)
println("voxels in band $n: k=24 differs from brute force at $bad (sign wrong at $signbad), worst |Δφ| $worst")
