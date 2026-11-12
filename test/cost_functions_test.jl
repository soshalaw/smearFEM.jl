# Contour cost functions: residual/Jacobian construction and the ContourCost types.
# Pure geometry — no FEM solve — so this is cheap enough for runtests.jl.

using smearFEM, LinearAlgebra, Random, Test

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
        # Observed: a 1 mm grid on the plane z = 0, normals +z. Simulated nodes sit 0.3 mm above
        # grid points, normals +z, so every accepted pair has residual (0, 0, 0.3).
        g = 0.0:1.0:20.0
        plane = reduce(hcat, [[x, y, 0.0] for x in g for y in g])
        up(n) = repeat([0.0, 0.0, 1.0], 1, n)
        obs_f = (; points=plane, normals=up(size(plane, 2)))
        gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
        q = reduce(hcat, [[x, y, 0.3] for x in 5.0:2.0:15.0 for y in 5.0:2.0:15.0])
        n = size(q, 2)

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

        @testset "the patch is a cube, and the closest point inside it is taken" begin
            node = (; points=reshape([0.0, 0.0, 0.0], 3, 1), normals=up(1))
            # (2.4, 2.4, 2.4) is 4.16 mm away but inside the cube; (2.6, 0, 0) is nearer but outside.
            pts = [2.4 2.6; 2.4 0.0; 2.4 0.0]
            c, _ = contour_cost([node], [(; points=pts, normals=up(2))]; cost=gate)
            @test c[1] ≈ 3 * 2.4^2 / 4
            # (2.0, 0, 0) inside and nearer than (2.4, 2.4, 2.4): the nearer one wins.
            pts2 = [2.4 2.0; 2.4 0.0; 2.4 0.0]
            c2, _ = contour_cost([node], [(; points=pts2, normals=up(2))]; cost=gate)
            @test c2[1] ≈ 2.0^2 / 4
        end

        @testset "radius gate: a ball instead of the cube" begin
            ball = GatedClosestPointCost(; radius=5.0, max_angle_deg=5.0)
            node = (; points=reshape([0.0, 0.0, 0.0], 3, 1), normals=up(1))
            inside = (; points=reshape([4.9, 0.0, 0.0], 3, 1), normals=up(1))   # outside the 5 mm cube
            c, _ = contour_cost([node], [inside]; cost=ball)
            @test c[1] ≈ 4.9^2 / 4
            @test_logs (:warn, r"no accepted pairs"i) contour_cost([node], [inside]; cost=gate)
            outside = (; points=reshape([3.0, 3.0, 3.0], 3, 1), normals=up(1))  # 5.2 mm away
            @test_logs (:warn, r"no accepted pairs"i) contour_cost([node], [outside]; cost=ball)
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
        end

        @testset "an observed point without a normal is never accepted" begin
            nan_n = up(size(plane, 2))
            nan_n[:, findfirst(i -> plane[1, i] == 10.0 && plane[2, i] == 10.0, 1:size(plane, 2))] .= NaN
            qq = hcat(q, [10.0, 10.0, 0.5])
            c, _ = contour_cost([(; points=qq, normals=up(n + 1))], [(; points=plane, normals=nan_n)];
                                cost=gate)
            @test c[1] ≈ 0.3^2 / 4
        end

        @testset "Jacobian rows come from accepted nodes only" begin
            far = hcat(q, [10.0, 10.0, 2.6])
            dq = zeros(3, n + 1, 2)
            dq[3, :, 1] .= 1.0                         # θ₁ lifts every node
            dq[1, :, 2] .= 1.0                         # θ₂ slides every node along x
            _, d, h, pairs = contour_cost([(; points=far, normals=up(n + 1))], [obs_f], [dq]; cost=gate)
            @test d[1][1] ≈ 0.3 / 2                    # Jᵀu/ndiv = n·0.3/(2n)
            @test abs(d[1][2]) < 1e-12
            @test h[1] ≈ [0.5 0.0; 0.0 0.5]            # JᵀJ/ndiv, the far node absent
            @test size(pairs[1], 1) == n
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
        end

        @testset "frames with points and normals work for the other costs too" begin
            c1, _ = contour_cost([(; points=q, normals=up(n))], [obs_f])
            c2, _ = contour_cost([q], [plane])
            @test c1 == c2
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
