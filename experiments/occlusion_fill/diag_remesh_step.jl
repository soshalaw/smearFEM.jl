# Why does the interior remesh give up at step 20 (STL path, curved)? For the bad surface-layer elements: apex height over
# its surface triangle, the Laplacian move, and pushing the interior corner inward. A diagnostic of one run: its
# inputs live under resolve_data_path("output/occlusion_fill") (override with SMEAR_DIAG_DIR).
include(joinpath(@__DIR__, "trace_fold.jl"))
using LinearAlgebra
S = get(ENV, "SMEAR_DIAG_DIR", resolve_data_path("output/occlusion_fill")); T = S * "/stl_dough_24112026"
field, ps = read_stl_field(T*"/field.h5"), read_probe_samples(S*"/carreau5_rigid_top_py_my/indentor/indentor_samples.csv")
r = median(norm.(eachcol(ps.points)))
steps = trajectory_steps(field, read_trajectory(T*"/trajectory_d15_20261203/path/indentor_trajectory.csv"), r)
mesh = read_saved_mesh(T*"/mesh_a", field.phi, field.grid; elem_size=ELEM_SIZE)
t = trace_step(mesh, field.grid, steps, ps, 20; edges=:curved)
IEN = t.mesh.IEN
fixed = falses(t.mesh.nNodes); for f in smearFEM._boundary_faces(t.mesh); fixed[f.nodes] .= true; end
Gq = get_volume_basis_functions(t.mesh)[2]; o = smearFEM._orientation(t.X_before, IEN, Gq)
for e in (411, 2673)
    c = IEN[1:4, e]; surf = filter(a->fixed[a], c); intr = filter(a->!fixed[a], c)
    println("element $e corners surface=$surf interior=$intr")
    for (lab, X) in (("before", t.X_before), ("after", t.X_after))
        println("  $lab: corner-tet quality $(round(smearFEM._corner_quality(X, IEN, e, o), digits=3))")
        if length(intr) == 1 && length(surf) == 3
            a, b, c3 = (X[:, s] for s in surf); n = normalize(cross(b - a, c3 - a)); cen = (a + b + c3) / 3
            h = dot(X[:, intr[1]] - cen, n)
            println("    apex height over its surface triangle (signed along the normal): $(round(h, digits=3)) mm; triangle edge ≈ $(round(norm(b-a), digits=2)) mm")
        end
    end
    # what does the smoothing see: ring of the interior corner and the Laplacian target
    for a in intr
        els = [k for k in axes(IEN,2) if a in IEN[1:4,k]]
        ring = unique(b for k in els for b in IEN[1:4,k] if b != a)
        tgt = sum(b->t.X_after[:,b], ring)/length(ring)
        println("    node $a: $(length(els)) elements, ring $(length(ring)) corners ($(count(b->fixed[b], ring)) on the surface); Laplacian target is $(round(norm(tgt - t.X_after[:,a]), digits=3)) mm from it, $(round(norm(tgt - t.X_after[:,a]),digits=3))")
        Y = copy(t.X_after)
        println("    worst corner quality of its elements now: $(round(minimum(k->smearFEM._corner_quality(Y, IEN, k, o), els), digits=4))")
        for ω in (1.0, 0.5)
            Y[:,a] = t.X_after[:,a] + ω*(tgt - t.X_after[:,a])
            println("      ω=$ω → $(round(minimum(k->smearFEM._corner_quality(Y, IEN, k, o), els), digits=4))")
        end
        # scan: move the node inward along -n, how deep until its elements' worst corner quality peaks
        if length(surf) == 3
            a1, b1, c1 = (t.X_after[:, s] for s in surf); n = normalize(cross(b1 - a1, c1 - a1)); h0 = dot(t.X_before[:,a] - sum(t.X_before[:, q] for q in surf)/3, normalize(cross(t.X_before[:,surf[2]]-t.X_before[:,surf[1]], t.X_before[:,surf[3]]-t.X_before[:,surf[1]]))); n = (dot(n, normalize(cross(t.X_before[:,surf[2]]-t.X_before[:,surf[1]], t.X_before[:,surf[3]]-t.X_before[:,surf[1]]))) * sign(h0)) >= 0 ? n : -n  # n points to the side the apex was on before = into the dough
            for d in (0.0, 0.5, 1.0, 1.5, 2.0, 3.0)
                Y = copy(t.X_after); Y[:,a] = t.X_after[:,a] + d*n
                println("      push $d mm away from the surface triangle → worst corner quality of its elements $(round(minimum(k->smearFEM._corner_quality(Y, IEN, k, o), els), digits=4)) (element $e: $(round(smearFEM._corner_quality(Y, IEN, e, o), digits=4)))")
            end
        end
    end
end
