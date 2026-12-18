# Contour cost functions: residual/Jacobian construction and the ContourCost types.
# Pure geometry — no FEM solve — so this is cheap enough for runtests.jl.

using smearFEM, LinearAlgebra, Random, Test
include("field_helpers.jl")

@testset "cost_functions" begin
    Random.seed!(1)
    nθ  = 2
    sim = [rand(2, 40) for _ in 1:3]
    obs = [rand(2, 55) for _ in 1:3]
    du  = [rand(2, 40, nθ) for _ in 1:3]

    # The pre-refactor inline computation, verbatim. ClosestPointCost must reproduce it
    # bit-for-bit, or every previously recorded cost and every λ calibrated against one
    # silently shifts.
    function reference(sim_frames, obs_frames, dudθ)
        cost, dcost, d2cost = Float64[], [], []
        for (obs_t, sim_t, du_tdθ) in zip(obs_frames, sim_frames, dudθ)
            pairs = match_points(sim_t, obs_t)
            pSim, qSim = sim_t[1,:], sim_t[2,:]
            dpSim, dqSim = du_tdθ[1,:,:], du_tdθ[2,:,:]
            pObs, qObs = obs_t[1,:], obs_t[2,:]
            u = [(pSim[pairs[:,1]] - pObs[pairs[:,2]]); (qSim[pairs[:,1]] - qObs[pairs[:,2]])]
            J = [dpSim[pairs[:,1],:]; dqSim[pairs[:,1],:]]
            push!(cost,   (u'*u)/(2*length(pairs)))
            push!(dcost,  (J'*u)/length(pairs))
            push!(d2cost, (J'*J)/length(pairs))
        end
        return cost, dcost, d2cost
    end

    @testset "ClosestPointCost reproduces the historical numbers" begin
        rc, rd, rh = reference(sim, obs, du)
        nc, nd, nh, _ = contour_cost(sim, obs, du)          # default cost
        @test nc == rc
        @test all(nd .== rd)
        @test all(nh .== rh)

        ec, ed, eh, _ = contour_cost(sim, obs, du; cost=ClosestPointCost())
        @test ec == nc                                        # explicit == implicit default
        @test all(ed .== nd)
        @test all(eh .== nh)
    end

    @testset "ChamferCost" begin
        cc, cd, ch, cp = contour_cost(sim, obs, du; cost=ChamferCost())
        oc, _, _, _    = contour_cost(sim, obs, du)

        @test all(isfinite, cc)
        @test all(x -> all(isfinite, x), cd)
        @test all(x -> all(isfinite, x), ch)
        @test length(cc) == length(sim)
        # Gauss-Newton Hessians must stay symmetric PSD for the Newton solve to be sane.
        @test all(h -> isapprox(h, h'; rtol=1e-12), ch)
        @test all(h -> minimum(eigvals(Symmetric(h))) > -1e-10, ch)
        # Both correspondences are returned (forward and reverse).
        @test cp[1] isa Tuple && length(cp[1]) == 2
        @test cc != oc                                        # genuinely a different cost

        # The defining property: symmetric in its arguments, where one-sided is not.
        s1, _ = contour_cost(sim, obs; cost=ChamferCost())
        s2, _ = contour_cost(obs, sim; cost=ChamferCost())
        @test isapprox(s1, s2; rtol=1e-12)
        o1, _ = contour_cost(sim, obs; cost=ClosestPointCost())
        o2, _ = contour_cost(obs, sim; cost=ClosestPointCost())
        @test !isapprox(o1, o2; rtol=1e-6)
    end

    @testset "ChamferCost normalizes each direction by its own point count" begin
        # Same curve, three samplings. The observed contour is the one that varies in
        # practice — a segmentation returns every boundary pixel, a projected mesh returns
        # its nodes — so the cost must not move when only that sampling does.
        circle(n, r, dx=0.0) = permutedims(hcat([dx + r*cos(t) for t in range(0, 2π, length=n+1)[1:n]],
                                                [r*sin(t) for t in range(0, 2π, length=n+1)[1:n]]))
        # Resolved finely enough that the polygon discretization is not what is being
        # measured; only the observed sampling changes, by a factor of eight.
        ring = circle(400, 100.0)
        c_sparse, _ = contour_cost([ring], [circle(800,  102.0)]; cost=ChamferCost())
        c_dense,  _ = contour_cost([ring], [circle(6400, 102.0)]; cost=ChamferCost())
        # Not exact: the reverse term measures to the simulated *vertices*, not to the edges
        # between them, so a percent of sampling dependence survives the normalization. What
        # it no longer does is drift with the reverse term's share of the residual vector,
        # which over this 8× change would have moved the pooled cost by tens of percent.
        @test isapprox(c_sparse[1], c_dense[1]; rtol=2e-2)

        # With both directions weighted equally and the sampling matched, the symmetric cost
        # collapses onto the one-directional one — which is what lets a `λ` calibrated on
        # ClosestPointCost carry over to a Chamfer fit.
        shifted = circle(400, 100.0, 3.0)
        ch, _ = contour_cost([shifted], [ring]; cost=ChamferCost())
        cp, _ = contour_cost([shifted], [ring]; cost=ClosestPointCost())
        @test isapprox(ch[1], cp[1]; rtol=1e-12)
    end

    @testset "gradients match finite differences" begin
        # The sim contour is an explicit function of θ = (radius, x-offset), so `dudθ` is
        # exact and the FEM solve is out of the picture: what is under test is only the
        # residual/Jacobian algebra. It has teeth for `ChamferCost` in particular, whose
        # per-direction weights multiply `u` and `J` — apply them to one and not the other
        # and `Jᵀu` stops being the gradient of `uᵀu`, which no cost-value test would catch.
        circle(n, r, dx) = permutedims(hcat([dx + r*cos(t) for t in range(0, 2π, length=n+1)[1:n]],
                                            [     r*sin(t) for t in range(0, 2π, length=n+1)[1:n]]))
        function sens(n)
            φ = range(0, 2π, length=n+1)[1:n]
            d = zeros(2, n, 2)
            d[1, :, 1] = cos.(φ); d[2, :, 1] = sin.(φ)   # ∂p/∂radius
            d[1, :, 2] .= 1.0                            # ∂p/∂x-offset
            return d
        end

        θ, hstep = [97.0, 3.0], 1e-5
        for c in (ClosestPointCost(), ChamferCost()),
            (nsim, nobs) in ((400, 2000), (60, 2900))    # the second: ~48 obs per sim point
            ref = circle(nobs, 100.0, 0.0)
            C(p) = contour_cost([circle(nsim, p[1], p[2])], [ref]; cost=c)[1][1]
            _, dc, _, _ = contour_cost([circle(nsim, θ[1], θ[2])], [ref], [sens(nsim)]; cost=c)

            g_fd = map(eachindex(θ)) do i
                e = zeros(length(θ)); e[i] = hstep * abs(θ[i])
                (C(θ .+ e) - C(θ .- e)) / (2e[i])
            end
            @test isapprox(vec(dc[1]), g_fd; rtol=1e-5)
        end
    end

    @testset "both costs vanish on identical clouds" begin
        z = [rand(2, 30)]
        for c in (ClosestPointCost(), ChamferCost())
            zc, _ = contour_cost(z, z; cost=c)
            @test zc[1] == 0.0
        end
    end

    # The reporting counterpart of ChamferCost. Kept next to the costs deliberately: the
    # whole point of the squared metric is that it can be read against an optimization cost.
    @testset "chamfer_sq_distance_kdtree" begin
        Random.seed!(2)
        a, b = rand(40, 2), rand(55, 2)

        mp  = sum(minimum(sum((b .- permutedims(p)).^2, dims=2)) for p in eachrow(a)) / size(a, 1)
        mg  = sum(minimum(sum((a .- permutedims(q)).^2, dims=2)) for q in eachrow(b)) / size(b, 1)
        ref = 0.5 * (mp + mg)

        sq = chamfer_sq_distance_kdtree(a, b)
        @test isapprox(sq, ref; rtol=1e-12)                       # matches brute force
        @test isapprox(sq, chamfer_sq_distance_kdtree(b, a); rtol=1e-12)   # symmetric
        @test chamfer_sq_distance_kdtree(a, a) == 0.0

        # Squaring is not a post-hoc transform of the unsquared metric: the mean of squares
        # is not the square of the mean, so one cannot be recovered from the other.
        @test !isapprox(sq, chamfer_distance_kdtree(a, b)^2; rtol=1e-6)

        _, c_sq, _ = compare_pt_clouds([a], [b])
        _, c_un, _ = compare_pt_clouds([a], [b]; squared_chamfer=false)
        @test c_sq[1] == sq                                        # squared by default
        @test c_un[1] == chamfer_distance_kdtree(a, b)             # opt-out still works
    end

    @testset "3D: a 2D contour lifted to z = 0 costs what it did in 2D" begin
        # Same divisors in both dimensions, so a λ calibrated on 2D contours keeps its meaning.
        lift(m)  = vcat(m, zeros(1, size(m, 2)))
        liftd(d) = cat(d, zeros(1, size(d, 2), size(d, 3)); dims=1)
        for c in (ClosestPointCost(), ChamferCost())
            c2, d2, h2, _ = contour_cost(sim, obs, du; cost=c)
            c3, d3, h3, _ = contour_cost(lift.(sim), lift.(obs), liftd.(du); cost=c)
            @test c3 ≈ c2
            @test all(d3 .≈ d2)
            @test all(h3 .≈ h2)
        end
        # n × 3 layout is read like 3 × n
        a, _ = contour_cost(lift.(sim), lift.(obs))
        b, _ = contour_cost(permutedims.(lift.(sim)), permutedims.(lift.(obs)))
        @test a == b
    end

    @testset "3D: mixing 2D and 3D frames is an error" begin
        lift(m) = vcat(m, zeros(1, size(m, 2)))
        @test_throws ArgumentError contour_cost(sim, lift.(obs))
    end

    @testset "GatedClosestPointCost" begin
        # Observed: the field φ = z, whose zero crossings are a 1 mm grid on the plane z = 0 with
        # normals +z. Simulated nodes sit 0.3 mm above grid points, normals +z, so every accepted
        # pair has residual (0, 0, 0.3).
        obs_f = test_field((x, y, z) -> z, (0.0, 0.0, -2.5), (20.0, 20.0, 2.5), 1.0)
        plane, _ = zero_crossings(obs_f.phi, obs_f.grid)
        up(n) = repeat([0.0, 0.0, 1.0], 1, n)
        gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
        q = reduce(hcat, [[x, y, 0.3] for x in 5.0:2.0:15.0 for y in 5.0:2.0:15.0])
        n = size(q, 2)

        @testset "the observed frame is a field; its crossings are what is matched" begin
            @test size(plane, 2) == 21^2 && all(plane[3, :] .≈ 0.0)
            c_field, _ = contour_cost([(; points=q, normals=up(n))], [obs_f]; cost=gate)
            c_pts, _ = contour_cost([(; points=q, normals=up(n))],
                                    [(; points=plane, normals=up(size(plane, 2)))]; cost=gate)
            @test c_field == c_pts
        end

        @testset "accepted pairs: paper-1 normalization over them only" begin
            c, _ = contour_cost([(; points=q, normals=up(n))], [obs_f]; cost=gate)
            @test c[1] ≈ 0.3^2 / 4                     # uᵀu/(2·2n_acc)
        end

        @testset "a node with no observed point inside its patch is excluded" begin
            far = hcat(q, [10.0, 10.0, 2.6])           # 2.6 mm above the plane: outside ±2.5
            c, _ = contour_cost([(; points=far, normals=up(n + 1))], [obs_f]; cost=gate)
            @test c[1] ≈ 0.3^2 / 4                     # unchanged: the far node does not count
            cp, _ = contour_cost([far], [plane])
            @test cp[1] > c[1]                         # the ungated cost does count it
        end

        @testset "hidden surface (NaN field) gives no pairs there" begin
            hid = test_field((x, y, z) -> z, (0.0, 0.0, -2.5), (20.0, 20.0, 2.5), 1.0;
                             hidden=(x, y, z) -> x > 9.5)
            _, _, _, pairs = contour_cost([(; points=q, normals=up(n))], [hid], [zeros(3, n, 2)]; cost=gate)
            kept = pairs[1][:, 1]
            @test all(q[1, kept] .< 9.5 + 2.5)         # nodes farther than half a patch lose their pair
            @test !isempty(kept) && length(kept) < n
        end

        @testset "the patch is a cube, and the closest point inside it is taken" begin
            pairs(pts; g=gate) = smearFEM._gated_pairs(g, zeros(3, 1), up(1), pts, up(size(pts, 2)))
            # (2.4, 2.4, 2.4) is 4.16 mm away but inside the cube; (2.6, 0, 0) is nearer but outside.
            @test pairs([2.4 2.6; 2.4 0.0; 2.4 0.0]) == [1 1]
            # (2.0, 0, 0) inside and nearer than (2.4, 2.4, 2.4): the nearer one wins.
            @test pairs([2.4 2.0; 2.4 0.0; 2.4 0.0]) == [1 2]
            @test isempty(pairs(reshape([2.6, 0.0, 0.0], 3, 1)))
        end

        @testset "radius gate: a ball instead of the cube" begin
            ball = GatedClosestPointCost(; radius=5.0, max_angle_deg=5.0)
            pairs(pts, g) = smearFEM._gated_pairs(g, zeros(3, 1), up(1), pts, up(size(pts, 2)))
            @test pairs(reshape([4.9, 0.0, 0.0], 3, 1), ball) == [1 1]   # outside the 5 mm cube
            @test isempty(pairs(reshape([4.9, 0.0, 0.0], 3, 1), gate))
            @test isempty(pairs(reshape([3.0, 3.0, 3.0], 3, 1), ball))   # 5.2 mm away
            # on fields: the plane 4.9 mm below a node is inside the ball, outside the cube
            node = (; points=reshape([10.0, 10.0, 4.9], 3, 1), normals=up(1))
            c, _ = contour_cost([node], [obs_f]; cost=ball)
            @test c[1] ≈ 4.9^2 / 4
            @test_logs (:warn, r"no accepted pairs"i) contour_cost([node], [obs_f]; cost=gate)
        end

        @testset "normals must agree within max_angle_deg" begin
            tilt(deg) = [sind(deg), 0.0, cosd(deg)]
            for (deg, kept) in ((4.0, true), (6.0, false), (180.0, false))
                nq = hcat(up(n), tilt(deg))            # the last node's normal is tilted
                qq = hcat(q, [10.0, 10.0, 0.5])
                c, _ = contour_cost([(; points=qq, normals=nq)], [obs_f]; cost=gate)
                expected = kept ? (n * 0.3^2 + 0.5^2) / (4 * (n + 1)) : 0.3^2 / 4
                @test c[1] ≈ expected
            end
            # a flipped field: normals point the other way, nothing is kept
            flipped = (; phi=-obs_f.phi, grid=obs_f.grid)
            @test_logs (:warn, r"no accepted pairs"i) contour_cost([(; points=q, normals=up(n))], [flipped];
                                                                    cost=gate)
        end

        @testset "an observed point without a normal is never accepted" begin
            nan_n = up(2)
            nan_n[:, 1] .= NaN
            pts = [0.0 1.0; 0.0 0.0; 0.0 0.0]           # the nearer one has no normal
            # the closest point is checked, not the closest one that passes: the node drops out
            @test isempty(smearFEM._gated_pairs(gate, zeros(3, 1), up(1), pts, nan_n))
            @test smearFEM._gated_pairs(gate, zeros(3, 1), up(1), pts[:, 2:2], nan_n[:, 2:2]) == [1 1]
        end

        @testset "Jacobian rows come from accepted nodes only" begin
            far = hcat(q, [10.0, 10.0, 2.6])
            dq = zeros(3, n + 1, 2)
            dq[3, :, 1] .= 1.0                         # θ₁ lifts every node
            dq[1, :, 2] .= 1.0                         # θ₂ slides every node along x
            _, d, h, pairs = contour_cost([(; points=far, normals=up(n + 1))], [obs_f], [dq]; cost=gate)
            @test d[1][1] ≈ 0.3 / 2                    # Jᵀu/ndiv = n·0.3/(2n)
            @test abs(d[1][2]) < 1e-12
            @test h[1] ≈ [0.5 0.0; 0.0 0.0]            # JᵀJ/ndiv: one row nᵀ∂x/∂θ per pair, the far node
            @test size(pairs[1], 1) == n               # absent; sliding along the surface is not seen
        end

        @testset "the residual is the distance along the crossing's normal" begin
            # nodes shifted along the plane, off the crossings' 1 mm grid: the cost does not change
            shifted = q .+ [0.37, -0.21, 0.0]
            c, _ = contour_cost([(; points=shifted, normals=up(n))], [obs_f]; cost=gate)
            @test c[1] ≈ 0.3^2 / 4
            _, _, _, pairs = contour_cost([(; points=shifted, normals=up(n))], [obs_f], [zeros(3, n, 2)];
                                          cost=gate)
            @test size(pairs[1], 1) == n
        end

        @testset "gradient matches finite differences on a sphere field" begin
            # sim nodes on a sphere of radius θ₁ shifted by θ₂ along x, the field that of radius 20
            function sphere(m, r, dx)
                k = 0:m-1
                z = 1 .- 2 .* (k .+ 0.5) ./ m
                ρ = sqrt.(1 .- z .^ 2)
                φ = π * (3 - sqrt(5)) .* k
                return permutedims(hcat(dx .+ r .* ρ .* cos.(φ), r .* ρ .* sin.(φ), r .* z))
            end
            unit = sphere(300, 1.0, 0.0)
            sens = zeros(3, 300, 2)
            sens[:, :, 1] = unit
            sens[1, :, 2] .= 1.0
            ball_f = test_field((x, y, z) -> sqrt(x^2 + y^2 + z^2) - 20.0, (-23.0, -23.0, -23.0),
                                (23.0, 23.0, 23.0), 0.5)
            frame(p) = (; points=sphere(300, p[1], p[2]), normals=unit)
            θ, hstep = [19.6, 0.2], 1e-5
            C(p) = contour_cost([frame(p)], [ball_f]; cost=gate)[1][1]
            _, dc, _, _ = contour_cost([frame(θ)], [ball_f], [sens]; cost=gate)
            g_fd = map(eachindex(θ)) do i
                e = zeros(2); e[i] = hstep * abs(θ[i])
                (C(θ .+ e) - C(θ .- e)) / (2e[i])
            end
            @test isapprox(vec(dc[1]), g_fd; rtol=1e-5)
        end

        @testset "a frame without accepted pairs is skipped, with a warning" begin
            none = (; points=reshape([10.0, 10.0, 9.0], 3, 1), normals=up(1))
            ok = (; points=q, normals=up(n))
            c = @test_logs (:warn, r"no accepted pairs"i) match_mode=:any contour_cost(
                [ok, none, ok], [obs_f, obs_f, obs_f]; cost=gate)[1]
            @test length(c) == 2
            @test all(c .≈ 0.3^2 / 4)
        end

        @testset "argument checks" begin
            @test_throws ArgumentError GatedClosestPointCost(; patch=0.0, max_angle_deg=5.0)
            @test_throws ArgumentError GatedClosestPointCost(; radius=0.0, max_angle_deg=5.0)
            @test_throws ArgumentError GatedClosestPointCost(; patch=5.0, radius=5.0, max_angle_deg=5.0)
            @test_throws ArgumentError GatedClosestPointCost(; max_angle_deg=5.0)   # one of the two needed
            @test_throws ArgumentError GatedClosestPointCost(; patch=5.0, max_angle_deg=0.0)
            @test_throws ArgumentError GatedClosestPointCost(; patch=5.0, max_angle_deg=181.0)
            @test_throws ArgumentError contour_cost([q], [obs_f]; cost=gate)      # sim frame has no normals
            @test_throws ArgumentError contour_cost([(; points=q, normals=up(n))], [plane]; cost=gate)  # no field
        end

        @testset "frames with points and normals work for the other costs too" begin
            obs_pts = (; points=plane, normals=up(size(plane, 2)))
            c1, _ = contour_cost([(; points=q, normals=up(n))], [obs_pts])
            c2, _ = contour_cost([q], [plane])
            @test c1 == c2
        end
    end

    @testset "NormalSearchCost" begin
        search = NormalSearchCost(; reach=10.0, max_angle_deg=5.0)
        gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
        # as for the gated cost: the plane z = 0 (crossings on a 1 mm grid), nodes 0.3 mm above it
        obs_f = test_field((x, y, z) -> z, (0.0, 0.0, -2.5), (20.0, 20.0, 2.5), 1.0)
        plane, _ = zero_crossings(obs_f.phi, obs_f.grid)
        up(n) = repeat([0.0, 0.0, 1.0], 1, n)
        q = reduce(hcat, [[x, y, 0.3] for x in 5.0:2.0:15.0 for y in 5.0:2.0:15.0])
        n = size(q, 2)

        @testset "T3: nodes δ off an analytic cylinder: each residual is δ" begin
            R, δ = 20.0, 0.3
            cyl = test_field((x, y, z) -> hypot(x, y) - R, (-24.0, -24.0, -5.0), (24.0, 24.0, 5.0), 0.5)
            a = range(0, 2π; length=41)[1:end-1]
            radial = permutedims(hcat(cos.(a), sin.(a), zeros(length(a))))
            nodes = (R + δ) .* radial .+ [0.0, 0.0, 0.37]
            cyl_obs = smearFEM._observed_frame(search, cyl)
            @test cyl_obs.width == 0.5                   # the field's voxel size is the corridor's width
            sim_f = (; points=nodes, normals=radial)
            u, _, _, _, pairs = smearFEM._frame_residuals(search, sim_f, cyl_obs, nodes, cyl_obs.points,
                                                          nothing)
            @test size(pairs, 1) == length(a)            # every node finds the side under it
            @test maximum(abs.(u .- δ)) < 0.01           # crossings on the grid: within 0.01 mm
            # Jacobian rows are n_c·∂x/∂θ: θ₁ moves the nodes radially, θ₂ along z (along the surface)
            dq = zeros(3, length(a), 2)
            dq[:, :, 1] = radial
            dq[3, :, 2] .= 1.0
            _, J, _, _, _ = smearFEM._frame_residuals(search, sim_f, cyl_obs, nodes, cyl_obs.points, dq)
            @test maximum(abs.(J[:, 1] .- 1.0)) < 0.01
            @test maximum(abs.(J[:, 2])) < 1e-6
            # the cost the same way: uᵀu/(2·2n)
            c, _ = contour_cost([(; points=nodes, normals=radial)], [cyl]; cost=search)
            @test isapprox(c[1], δ^2 / 4; rtol=0.05)
        end

        @testset "T3: gradient matches finite differences on a sphere field" begin
            function sphere(m, r, dx)
                k = 0:m-1
                z = 1 .- 2 .* (k .+ 0.5) ./ m
                ρ = sqrt.(1 .- z .^ 2)
                φ = π * (3 - sqrt(5)) .* k
                return permutedims(hcat(dx .+ r .* ρ .* cos.(φ), r .* ρ .* sin.(φ), r .* z))
            end
            unit = sphere(300, 1.0, 0.0)
            sens = zeros(3, 300, 2)
            sens[:, :, 1] = unit
            sens[1, :, 2] .= 1.0
            ball_f = test_field((x, y, z) -> sqrt(x^2 + y^2 + z^2) - 20.0, (-23.0, -23.0, -23.0),
                                (23.0, 23.0, 23.0), 0.5)
            frame(p) = (; points=sphere(300, p[1], p[2]), normals=unit)
            θ, hstep = [19.6, 0.2], 1e-5
            C(p) = contour_cost([frame(p)], [ball_f]; cost=search)[1][1]
            _, dc, _, _ = contour_cost([frame(θ)], [ball_f], [sens]; cost=search)
            g_fd = map(eachindex(θ)) do i
                e = zeros(2); e[i] = hstep * abs(θ[i])
                (C(θ .+ e) - C(θ .- e)) / (2e[i])
            end
            @test isapprox(vec(dc[1]), g_fd; rtol=1e-5)
        end

        @testset "T4: near a rim the patch takes the top face, the normal search the side" begin
            # a side node just under a rim, outward normal +x; the nearest crossing is on the top face
            rim_node = (; points=zeros(3, 1), normals=reshape([1.0, 0.0, 0.0], 3, 1))
            top, side = [0.05, 0.0, 0.2], [0.3, 0.0, -0.05]
            rim_obs = (; points=hcat(top, side), normals=[0.0 1.0; 0.0 0.0; 1.0 0.0], width=0.5)
            any_angle = GatedClosestPointCost(; patch=5.0, max_angle_deg=90.0)
            @test smearFEM._gated_pairs(any_angle, rim_node.points, rim_node.normals, rim_obs.points,
                                        rim_obs.normals) == [1 1]
            m = smearFEM._patch_matches(gate, rim_node.points, rim_node.normals, rim_obs.points,
                                        rim_obs.normals)
            @test m.matched == [0] && m.seen == [true]      # the 5° gate then drops the node
            _, _, _, pairs = contour_cost([rim_node], [rim_obs], [zeros(3, 1, 2)]; cost=search)
            @test pairs[1] == [1 2]
        end

        @testset "argument checks" begin
            @test_throws ArgumentError NormalSearchCost(; reach=0.0, max_angle_deg=5.0)
            @test_throws ArgumentError NormalSearchCost(; reach=10.0, max_angle_deg=0.0)
            @test_throws ArgumentError NormalSearchCost(; reach=10.0, max_angle_deg=181.0)
            @test_throws ArgumentError NormalSearchCost(; reach=10.0, max_angle_deg=5.0, width=0.0)
            # frames of crossings need a width from the frame or the cost
            bare = (; points=plane, normals=up(size(plane, 2)))
            sim_q = (; points=q, normals=up(n))
            @test_throws ArgumentError contour_cost([sim_q], [bare]; cost=search)
            with_width = NormalSearchCost(; reach=10.0, max_angle_deg=5.0, width=1.0)
            c, _ = contour_cost([sim_q], [bare]; cost=with_width)
            @test c[1] ≈ 0.3^2 / 4
            @test_throws ArgumentError contour_cost([q], [obs_f]; cost=search)   # sim frame has no normals
        end
    end

    @testset "3D gradients match finite differences" begin
        # A sphere, θ = (radius, x-offset), so ∂p/∂θ is exact: only the residual/Jacobian
        # algebra is under test, as in the 2D testset above.
        function sphere(n, r, dx)
            k = 0:n-1
            z = 1 .- 2 .* (k .+ 0.5) ./ n            # Fibonacci sphere: near-uniform points
            ρ = sqrt.(1 .- z .^ 2)
            φ = π * (3 - sqrt(5)) .* k
            return permutedims(hcat(dx .+ r .* ρ .* cos.(φ), r .* ρ .* sin.(φ), r .* z))
        end
        function sens(n)
            d = zeros(3, n, 2)
            d[:, :, 1] = sphere(n, 1.0, 0.0)         # ∂p/∂radius
            d[1, :, 2] .= 1.0                        # ∂p/∂x-offset
            return d
        end

        θ, hstep = [97.0, 3.0], 1e-5
        for c in (ClosestPointCost(), ChamferCost())
            ref = sphere(6000, 100.0, 0.0)
            C(p) = contour_cost([sphere(300, p[1], p[2])], [ref]; cost=c)[1][1]
            _, dc, _, _ = contour_cost([sphere(300, θ[1], θ[2])], [ref], [sens(300)]; cost=c)
            g_fd = map(eachindex(θ)) do i
                e = zeros(length(θ)); e[i] = hstep * abs(θ[i])
                (C(θ .+ e) - C(θ .- e)) / (2e[i])
            end
            @test isapprox(vec(dc[1]), g_fd; rtol=1e-5)
        end
    end

    @testset "outlier frames are skipped" begin
        for c in (ClosestPointCost(), ChamferCost())
            full, _    = contour_cost(sim, obs; cost=c)
            skipped, _ = contour_cost(sim, obs; outliers=[2], cost=c)
            @test length(skipped) == length(full) - 1
            @test skipped == full[[1, 3]]
        end
    end
end
