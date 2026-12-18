# The gripper-letters demo (experiments/stokes/gripper/): cube model, finger placement and pinches, outlines
# and the planner. The library side (RoundedBoxProbe, simulate_probes) is tested in probe_fingers_test.jl.
using smearFEM, Test, LinearAlgebra

include(joinpath(@__DIR__, "..", "experiments", "stokes", "gripper", "gripper.jl"))
include(joinpath(@__DIR__, "..", "experiments", "stokes", "gripper", "outline.jl"))
include(joinpath(@__DIR__, "..", "experiments", "stokes", "gripper", "planner.jl"))

@testset "gripper letters" begin
    @testset "cube model" begin
        m = cube_model(elem_size=5.0, Δ=1.0)
        # marching cubes bevels the 12 sharp edges by ~1 voxel: 1.7 % short at Δ 1 (0.55 % at the plant's Δ
        # 0.5)
        @test mesh_volume(m, smearFEM.StokesBasisCache(m)) ≈ 64000 rtol=0.02
        @test all(isapprox.(extrema(m.mesh_x.NodeList[1, :]), (-20.0, 20.0); atol=0.01))
        @test all(m.mesh_x.NodeList[3, :] .>= 0)
        @test !isempty(m.mesh_u.IEN_sides)
    end

    @testset "outline and letters" begin
        m = cube_model(elem_size=5.0, Δ=1.0)
        X = m.mesh_x.NodeList
        r = body_raster(X)
        sh = shadow(m, X, r)
        @test count(sh) * r.h^2 ≈ 1600 rtol=0.02
        @test match_score(sh, sh, r)[1] == 1.0
        t = letter_mask(:X, r; shift=(2.0, -1.5))
        @test match_score(t, :X, r)[2] == (2.0, -1.5)
        # the letter is scaled to the shadow's area (incompressible: a pinch moves material, keeps the area)
        rb = Raster(-30.0, -30.0, 0.25, 240, 240)
        tb = letter_mask(:X, rb; shift=(1.0, 0.5), scale=1.25)
        @test count(tb) * rb.h^2 ≈ 1.25^2 * 1024 rtol=0.01
        ib, sb, kb = match_score(tb, :X, rb)
        @test sb == (1.0, 0.5)
        @test kb ≈ 1.25 rtol=0.005
        @test ib > 0.99
        @test match_score(sh, :X, r)[3] ≈ sqrt(count(sh) * r.h^2 / 1024) rtol=1e-12
        @test match_score(sh, sh, r)[3] == 1.0
        for (L, A) in ((:X, 1024), (:M, 1288), (:A, 1176), (:S, 1320))
            @test count(letter_mask(L, r)) * r.h^2 ≈ A rtol=0.01
        end
        @test mask_centroid(letter_mask(:S, r), r) ≈ [0.0, 0.0] atol=r.h          # S is point-symmetric
        @test mask_centroid(letter_mask(:X, r; shift=(3.0, 0.0)), r) ≈ [3.0, 0.0] atol=r.h
        # the raster follows a body that drifted (Review Focus 5)
        Xd = X .+ [30.0, 0.0, 0.0]
        rd = body_raster(Xd)
        @test rd.x0 ≈ r.x0 + 30
        @test count(shadow(m, Xd, rd)) == count(sh)
        @test 0.55 < match_score(sh, :X, r)[1] < 0.65          # cube vs the X scaled to 1600 mm²: 0.595
    end

    @testset "finger placement and pinches" begin
        m = cube_model(elem_size=5.0, Δ=1.0)
        g = Gripper()
        p = place_fingers(m, g, PinchAction(0, 0, 4), [0.0, 0.0])
        @test p.xA[1] ≈ -(20 + 2.5) atol=0.6                            # bevel and discretisation
        @test p.xB[1] ≈ 20 + 2.5 atol=0.6
        @test p.xA[2:3] ≈ [0.0, 27.5] && p.xB[2:3] ≈ [0.0, 27.5]
        @test p.d == 4
        @test place_fingers(m, g, PinchAction(0, 30, 4), [0.0, 0.0]) === nothing      # line misses the cube
        @test place_fingers(m, g, PinchAction(0, 0, 50), [0.0, 0.0]).d ≈ (45 - 5 - 8) / 2 atol=1.2
        q = place_fingers(m, g, PinchAction(90, 0, 4), [0.0, 0.0])                    # along y: A at −y
        @test q.xA[2] ≈ -(20 + 2.5) atol=0.6
        @test q.xB[2] ≈ 20 + 2.5 atol=0.6

        r = run_pinch(m, g, PinchAction(0, 0, 2), [0.0, 0.0])
        @test r.d_done ≈ 2 atol=1e-9
        @test !r.res.folded
        @test r.res.probe_position[:, 1, end] - r.xA ≈ [2.0, 0.0, 0.0]
        @test r.res.probe_position[:, 2, end] - r.xB ≈ [-2.0, 0.0, 0.0]
        @test r.res.force[1, 1, end] > 0 && r.res.force[1, 2, end] < 0
        @test_throws ErrorException run_pinch(m, Gripper(zhi=40.5), PinchAction(0, 0, 2), [0.0, 0.0])

        # a corner-against-face pinch: nodes snapping onto the oblique finger invert elements at a node only,
        # which is no fold (det J keeps its sign at the quadrature points) and does not trigger a remesh
        θb = atand(20.0, -40.0)
        mc = cube_model(elem_size=5.0, Δ=1.0)
        rc = run_pinch(mc, g, PinchAction(θb, dot([20.0, 0.0], [-sind(θb), cosd(θb)]), 2), [0.0, 0.0];
                       stop_quality=0.15)
        @test isapprox(rc.d_done, 2; atol=1e-9) && !rc.res.stopped && !rc.res.folded && rc.remeshes == 0
        # Gmsh (API path) gives another cube mesh on each call; most show node-only inversions here
        sum(rc.res.node_inversions) > 0 ||
            @warn "no node-only inversion on this cube mesh: the check above is vacuous"

        commit_shape!(m, r.res.pos3D[end])
        @test m.mesh_x.initial_state == r.res.pos3D[end] && m.mesh_u.NodeList == r.res.pos3D[end]
        @test place_fingers(m, g, PinchAction(0, 0, 4), [0.0, 0.0]).xA[1] > -(20 + 2.5) + 1.5   # in the notch
    end

    @testset "interior nodes cleared from a finger" begin
        m = cube_model(elem_size=5.0, Δ=1.0)
        g = Gripper()
        probe = finger_probe(g, 0.0)
        x = [-20.0 + 2.5 - 3.0, 0.0, 27.5]          # the finger 3 mm into the -x face: some nodes inside it
        X0 = copy(m.mesh_x.initial_state)
        cands = _candidates(m, g)
        dist(Xc, k) = probe_level_set(probe, Xc[:, k] .- x)
        inner = setdiff(axes(X0, 2), cands)
        @test any(k -> dist(X0, k) < 0.5, inner)
        _clear_fingers!(m, cands, probe, [x]; clear=0.5)
        X = m.mesh_x.initial_state
        @test all(k -> dist(X, k) >= 0.5 - 1e-9, inner)
        @test X[:, cands] == X0[:, cands]
        far = [k for k in inner if dist(X0, k) >= 0.5]
        @test X[:, far] == X0[:, far]
    end

    @testset "remeshing" begin
        vol(m) = mesh_volume(m, smearFEM.StokesBasisCache(m))
        m = cube_model(elem_size=5.0, Δ=1.0)
        X = m.mesh_x.NodeList
        r = body_raster(X)
        m2 = remesh(m, X; elem_size=4.0, Δ=1.0)
        @test vol(m2) ≈ vol(m) rtol=0.01                                 # the cube is already bevelled once
        @test match_score(shadow(m2, m2.mesh_x.NodeList, r), shadow(m, X, r), r; search=0.0)[1] >= 0.98
        @test all(m2.mesh_x.NodeList[3, :] .>= 0) && !isempty(m2.mesh_u.IEN_sides)

        g = Gripper()
        p = run_pinch(m, g, PinchAction(0, 0, 4), [0.0, 0.0])
        Xp = p.res.pos3D[end]
        commit_shape!(m, Xp)
        rp = body_raster(Xp)
        m3 = remesh(m, Xp; elem_size=4.0, Δ=1.0)
        @test vol(m3) ≈ vol(m) rtol=0.01
        @test match_score(shadow(m3, m3.mesh_x.NodeList, rp), shadow(m, Xp, rp), rp; search=0.0)[1] >= 0.97

        # remeshing while deforming: a quality floor of 0.9 stops the run early and often
        mA, mB = cube_model(elem_size=5.0, Δ=1.0), nothing
        plain = run_pinch(mA, g, PinchAction(0, 0, 4), [0.0, 0.0])
        mB = cube_model(elem_size=5.0, Δ=1.0)
        q = run_pinch(mB, g, PinchAction(0, 0, 4), [0.0, 0.0]; stop_quality=0.9, elem_size=5.0, Δ=1.0)
        @test q.remeshes >= 1
        @test q.d_done ≈ 4 atol=1e-9
        @test q.res.probe_position[:, 1, end] - q.xA ≈ [4.0, 0.0, 0.0] atol=1e-9
        @test q.res.probe_position[:, 2, end] - q.xB ≈ [-4.0, 0.0, 0.0] atol=1e-6      # re-touch tolerance
        Xe, Xq = plain.res.pos3D[end], q.res.pos3D[end]
        re = body_raster(Xe)
        @test match_score(shadow(q.model, Xq, re), shadow(mA, Xe, re), re; search=0.0)[1] >= 0.95
        @test length(q.frames) == length(q.models) && q.models[end] === q.model
    end

    @testset "planner" begin
        g = Gripper()
        m = cube_model(elem_size=5.0, Δ=1.0)
        X = copy(m.mesh_x.initial_state)
        r0 = body_raster(X)
        known = run_pinch(m, g, PinchAction(0, 0, 4), [0.0, 0.0])
        target = shadow(known.model, known.frames[end], r0)
        cube = cube_model(elem_size=5.0, Δ=1.0)
        Xc = copy(cube.mesh_x.initial_state)
        cs = candidates(shadow(cube, Xc, r0), r0, [0.0, 0.0])
        @test PinchAction(0.0, 0.0, 4.0) in cs && PinchAction(90.0, 0.0, 2.0) in cs
        @test all(c -> abs(c.s) <= 24, cs)
        best, log = plan_pinch(cube, Xc, target, g; K=6, planner_elem=5.0, Δ=1.0, raster=r0)
        @test best.θ == 0 && abs(best.s) <= 4 && best.d == 4
        @test maximum(r.iou_pred for r in log if r.ok) >= 0.95
        @test length(log) == 6 && issorted([r.rank_pre for r in log])
        @test cube.mesh_x.initial_state == Xc                               # the plant is untouched
        # an action that failed on the plant is not offered again
        ex = Set([(best.θ, best.s, best.d)])
        best2, log2 = plan_pinch(cube, Xc, target, g; K=2, planner_elem=5.0, Δ=1.0, raster=r0, exclude=ex)
        @test all(r -> (r.θ, r.s, r.d) ∉ ex, log2)
        @test (best2.θ, best2.s, best2.d) ∉ ex
    end
end
