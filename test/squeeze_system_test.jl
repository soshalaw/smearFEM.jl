using smearFEM
using Test
using LinearAlgebra
using SparseArrays
using Random

# Internals of the fixed-pattern solver behind `simulate` (src/solver/squeeze_system.jl).
const SQ = smearFEM

@testset "squeeze system" begin

    r, h = 25.0, 40.0
    η, β = 100.0, 100.0
    sim_time, dt = 1.0, 0.1
    nsteps = round(Int, sim_time / dt)
    F = -9518.61 * ones(nsteps)
    conditions = Conditions(camera_matrix=get_camera_matrix(), obj_pose=[150.0, 0.0, 20.0],
                            viewing_angles=[0.0, 45.0])
    problem(cparam, control) = def_problem(Cylinder(r, h), 6, η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2,
                                           β, cparam, control, "constant", sim_time, dt;
                                           GMESH_MESH=false)

    @testset "assembled system" begin
        model, scene = problem(F, "force")
        cache = smearFEM.StokesBasisCache(model)
        sys = SQ._squeeze_system(model, scene)
        SQ._assemble_squeeze_system!(sys, model, cache, η, β)
        K = sys.K

        # the matrix the solver used to build with sparse products, unknowns [q_f; μ; p]
        b = SQ.apply_boundary_conditions(model, cache)
        A = η * assemble_system_A(model, cache) + β * b
        B = assemble_system_B(model, cache)
        T = [sparse(scene.C_uc) sparse(scene.q_d[:top])]
        Z = spzeros(size(B, 2), size(B, 2))
        M = [T' * A * T T' * B; B' * T Z]
        Mb = [T' * b * T spzeros(size(T, 2), size(B, 2)); spzeros(size(B, 2), size(T, 2)) Z]
        nf, np = sys.nf, sys.np
        perm = [1:nf; (nf + 2):(nf + 1 + np); nf + 1]
        @test norm(M[perm, perm] - K, 1) <= 1e-12 * norm(K, 1)
        @test norm(Mb[perm, perm] - sys.dKdβ, 1) <= 1e-12 * norm(Mb, 1)

        # residuals are evaluated as K'x
        @test norm(K - K', 1) <= 1e-14 * norm(K, 1)
    end

    @testset "homogeneity in (η, β)" begin
        # simulate derives ∂/∂η from ∂/∂β: η ∂x/∂η + β ∂x/∂β = -[u; 0] under force control,
        # [0; p; 0] under velocity control
        for control in ("force", "velocity")
            model, scene = problem(F, control)
            cache = smearFEM.StokesBasisCache(model)
            sys = SQ._squeeze_system(model, scene)
            SQ._assemble_squeeze_system!(sys, model, cache, 1.0, 0.0)
            K10 = copy(sys.K)
            SQ._assemble_squeeze_system!(sys, model, cache, 0.0, 0.0)
            Ā = K10 - sys.K
            SQ._assemble_squeeze_system!(sys, model, cache, η, β)
            n, nf, np = size(sys.K, 1), sys.nf, sys.np
            rhs = zeros(n); rhs[end] = 1.0
            control == "velocity" && SQ._prescribe_plate_velocity!(sys, rhs)
            x = sys.K \ rhs
            dη, dβ = -(Ā * x), -(sys.dKdβ * x)
            if control == "velocity"
                dη[end] = 0.0; dβ[end] = 0.0
            end
            sη, sβ = sys.K \ dη, sys.K \ dβ
            expected = control == "force" ? -copy(x) : zero(x)
            expected[(nf + 1):(nf + np)] = control == "force" ? zeros(np) : x[(nf + 1):(nf + np)]
            @test norm(η * sη + β * sβ - expected) <= 1e-10 * norm(expected)
        end
    end

    @testset "force and velocity control agree" begin
        model_f, scene_f = problem(F, "force")
        out_f = simulate(model_f, scene_f, conditions)
        v = out_f[1] ./ dt                  # plate velocity of each force-controlled step
        model_v, scene_v = problem(v, "velocity")
        out_v = simulate(model_v, scene_v, conditions)
        @test out_v[1] ≈ out_f[1] rtol=1e-12
        for t in eachindex(out_f[4])
            @test out_v[4][t] ≈ out_f[4][t] rtol=1e-8          # node positions
            @test out_v[6][t] ≈ out_f[6][t] rtol=1e-6          # pressure
        end
    end

    @testset "velocity-control sensitivities vs finite differences" begin
        v = -10.0 * ones(nsteps)
        model, scene = problem(v, "velocity")
        _, _, _, pos3D, _, _, grad3D = simulate(model, scene, conditions)
        Δ = 1e-3
        fd(θset!) = begin
            θset!(+Δ); p = simulate(model, scene, conditions)[4]
            θset!(-Δ); m = simulate(model, scene, conditions)[4]
            θset!(0.0)
            [(p[t] - m[t]) / (2Δ) for t in eachindex(p)]
        end
        fd_η = fd(d -> (model.η = [η + d]))
        fd_β = fd(d -> (scene.β = [β + d]))
        # After one step the geometry does not depend on θ yet, so the sensitivities — which
        # leave out ∂K/∂x·∂x/∂θ, as they always have — are exact there; at 25 % compression
        # later steps differ from finite differences by ~1 %.
        @test grad3D[2][:, :, 1] ≈ fd_η[2] atol=1e-6 rtol=1e-4
        @test grad3D[2][:, :, 2] ≈ fd_β[2] atol=1e-6 rtol=1e-4
    end

    @testset "contour sensitivities of a rotated view vs finite differences" begin
        # the views turn the object about z; its sensitivities must turn with it
        model, scene = problem(F, "force")
        function contours()
            out = simulate(model, scene, conditions)
            return project_contours(model, out[4], conditions; grad3D=out[7])
        end
        borders, grads, _ = contours()
        Δ = 1e-3
        model.η = [η + Δ]; borders_p, _, _ = contours()
        model.η = [η - Δ]; borders_m, _, _ = contours()
        model.η = [η]
        for v in eachindex(conditions.viewing_angles)
            fd = (borders_p[2][v] - borders_m[2][v]) / (2Δ)   # border points after one step (exact there)
            @test grads[2][v][1:2, :, 1] ≈ fd atol=1e-8
        end
    end

    @testset "repeatable and prediction-only" begin
        model, scene = problem(F, "force")
        a = simulate(model, scene, conditions)
        b = simulate(model, scene, conditions)
        @test all(a[k] == b[k] for k in eachindex(a))        # the cached system keeps no state between calls
        c = simulate(model, scene, conditions; sensitivities=false)
        @test length(c[7]) == 1
        for t in eachindex(a[4])
            @test c[4][t] ≈ a[4][t] rtol=1e-8
        end
    end

    @testset "contours projected after the solve" begin
        model, scene = problem(F, "force")
        _, _, _, pos3D, _, _, grad3D = simulate(model, scene, conditions)
        borders, grads, pos2D = project_contours(model, pos3D, conditions; grad3D=grad3D)
        @test length(borders) == length(grads) == length(pos2D) == length(pos3D)
        @test all(length(b) == length(conditions.viewing_angles) for b in borders)
        @test all(all(iszero, g) for g in grads[1])      # the initial contour is θ-independent
        borders0, grads0, pos2D0 = project_contours(model, pos3D, conditions)
        @test isempty(grads0) && borders0 == borders && pos2D0 == pos2D
        c = simulate(model, scene, conditions; sensitivities=false)
        @test_throws DimensionMismatch project_contours(model, c[4], conditions; grad3D=c[7])
    end

    @testset "UMFPACK backend" begin
        # MKL Pardiso is used wherever MKL is available, so force the fallback explicitly
        model, scene = problem(F, "force")
        a = simulate(model, scene, conditions)
        sys = SQ._cached_squeeze_system(model, scene)
        sys.lu = SQ._Umfpack(nothing)
        b = simulate(model, scene, conditions)
        @test sys.lu isa SQ._Umfpack
        for t in eachindex(a[4])
            @test b[4][t] ≈ a[4][t] rtol=1e-8                       # node positions
            @test b[7][t] ≈ a[7][t] rtol=1e-6 atol=1e-12            # their sensitivities
        end
    end

    @testset "unsupported boundary drives" begin
        model, scene = problem(F, "force")
        @test_throws ArgumentError simulate(model, scene, conditions; μu_btm=1.0)
        @test_throws ArgumentError simulate(model, scene, conditions; μu_side=1.0)
    end

    @testset "mesh quality" begin
        # a regular P2 tet (smearFEM's Tet2 order = VTK's: vertices, then edges 12 23 13 14 24 34)
        V = [1.0 1 1; 1 -1 -1; -1 1 -1; -1 -1 1]'
        X = hcat(V, [(V[:, a] + V[:, b]) / 2 for (a, b) in ((1, 2), (2, 3), (1, 3), (1, 4), (2, 4), (3, 4))]...)
        tet = set_model(Cylinder(r, h), 2.0, [η], :Tet, 2, 3, :Tet, 1, 1, :Tet, 2)
        ΔN = smearFEM.StokesBasisCache(tet).bf_volume[6]
        quality(X, IEN=reshape(1:size(X, 2), :, 1)) = mesh_quality(X, IEN, ΔN)
        @test quality(X).mean_ratio[1] ≈ 1 && quality(X).scaled_jacobian[1] ≈ 1
        @test quality(3X).mean_ratio[1] ≈ 1                        # scale-invariant
        mirrored = X[:, [2, 1, 3, 4, 5, 7, 6, 9, 8, 10]]           # vertices 1, 2 swapped: det J < 0 throughout
        @test quality(mirrored).mean_ratio[1] ≈ 1
        @test quality(X .* [1, 1, 0.05]).mean_ratio[1] < 0.3       # flattened
        bent = copy(X); bent[:, 5] .+= [0, 0, 2]                    # a mid-node pushed out: a curved element
        @test 0 < quality(bent).scaled_jacobian[1] < 1
        # one of three elements turned inside out against the mesh's orientation
        q = quality(hcat(X, X .+ 5, mirrored .+ 10), hcat(1:10, 11:20, 21:30))
        @test q.mean_ratio[1:2] ≈ [1, 1] && q.mean_ratio[3] ≈ -1

        model, scene = problem(F, "force")
        quality_t = simulate(model, scene, conditions; sensitivities=false)[9]
        @test length(quality_t) == nsteps + 1
        @test all(q -> 0 < q.min_mean_ratio <= q.median_mean_ratio <= 1 && 0 < q.min_scaled_jacobian <= 1, quality_t)
    end
    @testset "force-controlled shear" begin
        βt = 250.0                                    # top slip ≠ bottom slip, so a swap shows
        Fs = [F'; 2000.0 * ones(nsteps)'; -700.0 * ones(nsteps)']
        shear(cparam, control; βtop=[βt]) = def_problem(Cylinder(r, h), 6, η, :Hex, 2, 3, :Hex, 1, 1,
                                                        :Hex, 2, β, cparam, control, "constant", sim_time, dt;
                                                        GMESH_MESH=false, β_top=βtop)

        # The Section 7 block system built separately: the old sparse products, with the plate's
        # tangential velocities U_t appended and the top slip energy ½β_t (a - Û U)ᵀ M_t (a - Û U).
        model, scene = shear(Fs, "force")
        cache = smearFEM.StokesBasisCache(model)
        sys = SQ._squeeze_system(model, scene)
        @test sys.nplate == 3
        SQ._assemble_squeeze_system!(sys, model, cache, η, β, βt)
        K = sys.K
        nf, np = sys.nf, sys.np
        b = SQ.apply_boundary_conditions(model, cache)
        A = assemble_system_A(model, cache)
        B = assemble_system_B(model, cache)
        ID = model.mesh_u.ID
        top = unique(vec(model.mesh_u.IEN_top))
        btm = unique(vec(model.mesh_u.IEN_bottom))
        @test isempty(intersect(top, btm))
        on(nodes) = (d = falses(size(b, 1)); d[vec(ID[:, nodes])] .= true; d)
        Mt = b .* (on(top) * on(top)')
        Mb = b .* (on(btm) * on(btm)')
        @test norm(Mt + Mb - b, 1) <= 1e-14 * norm(b, 1)
        U = spzeros(size(b, 1), 2)
        for i in 1:2, m in top
            U[ID[i, m], i] = 1.0
        end
        E = [η*A + β*Mb + βt*Mt  -βt*Mt*U; -βt*U'*Mt  βt*U'*Mt*U]
        T = blockdiag(sparse([sparse(scene.C_uc) sparse(scene.q_d[:top])]), sparse(1.0I, 2, 2))
        Bx = [B; spzeros(2, size(B, 2))]
        M = [T'*E*T T'*Bx; Bx'*T spzeros(np, np)]
        perm = [1:nf; (nf + 4):(nf + 3 + np); (nf + 1):(nf + 3)]
        @test norm(M[perm, perm] - K, 1) <= 1e-12 * norm(K, 1)
        @test norm(K - K', 1) <= 1e-14 * norm(K, 1)
        # the slip on the plate's normal motion is zero: M_t â_n = 0
        an = sparse(scene.q_d[:top])[:, 1]
        @test norm(Mt * an) <= 1e-14 * norm(Mt, 1)

        # one solve at the initial geometry
        rhs = zeros(size(K, 1)); rhs[(nf + np + 1):end] = Fs[:, 1]
        x = K \ rhs
        a = sparse([sparse(scene.C_uc) sparse(scene.q_d[:top])]) * x[[1:nf; nf + np + 1]]
        Ut = x[(nf + np + 2):(nf + np + 3)]
        # force balance from the momentum rows: the bottom carries what the plate pushes
        Ub = spzeros(size(b, 1), 2)
        for i in 1:2, m in btm
            Ub[ID[i, m], i] = 1.0
        end
        @test β * (Ub' * Mb * a) ≈ Fs[2:3, 1] rtol=1e-8
        @test βt * (U' * Mt * (U * Ut - a)) ≈ Fs[2:3, 1] rtol=1e-10
        # energy: the plate's power is dissipated in the fluid and in the two slip layers
        # (Bᵀa = 0, so the pressure does no work); every part is positive
        power = dot(Fs[:, 1], x[(nf + np + 1):end])
        d_visc = η * dot(a, A * a)
        d_top = βt * dot(U * Ut - a, Mt * (U * Ut - a))
        d_btm = β * dot(a, Mb * a)
        @test norm(B' * a) <= 1e-10 * norm(B, 1) * norm(a)
        @test d_visc > 0 && d_top > 0 && d_btm > 0
        @test d_visc + d_top + d_btm ≈ power rtol=1e-10

        @testset "slip limits" begin
            # A stiff top slip layer drags the top fluid with the plate, in M_t's sense: with 2×2
            # Gauss points on 9-node faces M_t is singular (rank 144 of 169 here), so the
            # nodal gap levels off at ~2 % while the slip traction it leaves vanishes like 1/β_t.
            gaps = map((1e2, 1e4, 1e6)) do βs
                SQ._assemble_squeeze_system!(sys, model, cache, η, β, βs)
                y = sys.K \ rhs
                ay = sparse([sparse(scene.C_uc) sparse(scene.q_d[:top])]) * y[[1:nf; nf + np + 1]]
                norm(Mt * (U * y[(nf + np + 2):end] - ay)) / norm(Mt * U * y[(nf + np + 2):end])
            end
            @test gaps[2] < 2e-2 * gaps[1] && gaps[3] < 2e-2 * gaps[2]
            # no shear force on a symmetric mesh: the plate does not slide
            SQ._assemble_squeeze_system!(sys, model, cache, η, β, βt)
            r0 = copy(rhs); r0[(nf + np + 2):end] .= 0.0
            y = sys.K \ r0
            @test maximum(abs.(y[(nf + np + 2):end])) <= 1e-10 * abs(y[nf + np + 1])
        end

        @testset "three unit responses = one direct solve" begin
            out = simulate(model, scene, conditions)
            @test out[10][:, 1] ≈ x[(nf + np + 1):end] * dt rtol=1e-8
            @test out[1] == out[10][1, :]
            @test size(out[7][end]) == (3, size(model.mesh_x.NodeList, 2), 3)
        end

        @testset "homogeneity in (η, β_t, β_b)" begin
            SQ._assemble_squeeze_system!(sys, model, cache, 1.0, 0.0, 0.0)
            K10 = copy(sys.K)
            SQ._assemble_squeeze_system!(sys, model, cache, 0.0, 0.0, 0.0)
            Ā = K10 - sys.K
            SQ._assemble_squeeze_system!(sys, model, cache, η, β, βt)
            x = sys.K \ rhs
            sη = sys.K \ -(Ā * x)
            st = sys.K \ -(sys.dKdβ_top * x)
            sb = sys.K \ -(sys.dKdβ_btm * x)
            expected = -copy(x); expected[(nf + 1):(nf + np)] .= 0.0
            @test norm(η * sη + βt * st + β * sb - expected) <= 1e-10 * norm(expected)
        end

        @testset "mixed control replays the force-controlled run" begin
            out_f = simulate(model, scene, conditions)
            v = out_f[10] ./ dt
            for control in (["force", "velocity", "velocity"], ["velocity", "force", "velocity"],
                            fill("velocity", 3))
                c = [control[d] == "force" ? Fs[d, k] : v[d, k] for d in 1:3, k in 1:nsteps]
                m2, s2 = shear(c, control)
                out_m = simulate(m2, s2, conditions)
                @test out_m[10] ≈ out_f[10] rtol=1e-8
                for t in eachindex(out_f[4])
                    @test out_m[4][t] ≈ out_f[4][t] rtol=1e-8
                end
            end
        end

        @testset "sensitivities vs finite differences" begin
            _, _, _, _, _, _, grad3D = simulate(model, scene, conditions)
            Δ = 1e-3
            fd(θset!) = begin
                θset!(+Δ); p = simulate(model, scene, conditions)[4]
                θset!(-Δ); m = simulate(model, scene, conditions)[4]
                θset!(0.0)
                (p[2] - m[2]) / (2Δ)                      # after one step, where they are exact
            end
            @test grad3D[2][:, :, 1] ≈ fd(d -> (model.η = [η + d])) atol=1e-8 rtol=1e-4
            @test grad3D[2][:, :, 2] ≈ fd(d -> (scene.β_top = [βt + d])) atol=1e-8 rtol=1e-4
            @test grad3D[2][:, :, 3] ≈ fd(d -> (scene.β = [β + d])) atol=1e-8 rtol=1e-4
        end

        @testset "plate drawn in the animations" begin
            out = simulate(model, scene, conditions; sensitivities=false)
            X0 = out[4][1]
            top = vec(model.mesh_x.IEN_top)
            pl = plate_frames(X0, top, out[10])
            @test length(pl.centres) == length(out[4]) == nsteps + 1
            @test pl.centres[1] ≈ [0.0, 0.0, h] atol=1e-9          # on the cylinder's top face
            @test pl.centres[end] - pl.centres[1] ≈ vec(sum(out[10]; dims=2))[[2, 3, 1]]
            @test pl.half > r && pl.thickness > 0
            @test_throws DimensionMismatch plate_frames(X0, top, out[10][1:2, :])
            bp = bottom_plate_frame(X0, vec(model.mesh_x.IEN_bottom))
            @test length(bp.centres) == 1 && isapprox(bp.centres[1], [0.0, 0.0, 0.0]; atol=1e-9)   # on the table
            @test bp.below && !pl.below && bp.half == pl.half && bp.thickness == pl.thickness
        end

        @testset "input checks" begin
            # no top slip: nothing holds a force-controlled plate tangentially
            @test_throws ArgumentError simulate(shear(Fs, "force"; βtop=[0.0])..., conditions)
            @test_throws DimensionMismatch shear(Fs[1:2, :], "force")
            @test !shear_active(problem(F, "force")[2])
            @test problem(F, "force")[2].control == ["force", "velocity", "velocity"]
        end

        @testset "simple shear of a thin block: closed-form plate speed" begin
            # An infinite layer sheared by τ = F/L² moves its plate at τ (1/β_t + h/η + 1/β_b). A
            # finite block's free sides add an error ~ h/L: it halves as the block widens, toward 0.
            hb, βs = 10.0, (50.0, 200.0)
            err = map((40.0, 80.0)) do L
                m, s = def_problem(Cuboid(L, L, hb), 8, η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, βs[2],
                                   [0.0; 2.0e4; 0.0;;], "force", "constant", dt, dt; GMESH_MESH=false,
                                   β_top=[βs[1]])
                o = simulate(m, s, conditions; sensitivities=false)
                @test maximum(abs, o[10][[1, 3], 1]) <= 1e-12 * abs(o[10][2, 1])   # no other motion
                (o[10][2, 1] / dt) / (2.0e4 / L^2 * (1 / βs[1] + hb / η + 1 / βs[2])) - 1
            end
            @test 0 < err[2] < 0.03
            @test 1.7 < err[1] / err[2] < 2.6                 # first order in h/L
            @test abs(2 * err[2] - err[1]) < 0.01             # extrapolated to L/h → ∞
        end

        @testset "rotating or mirroring the shear force maps the run" begin
            # The structured cylinder mesh is invariant under a 90° turn and x -> -x, so the run
            # driven by the turned (mirrored) force is the turned (mirrored) run, sensitivities too.
            Fsym = [F[1]; 30000.0; -15000.0] .* ones(3, nsteps)
            model, s0 = shear(Fsym, "force")
            X0 = model.mesh_x.NodeList
            run(s) = (o = simulate(model, s, conditions); (pos=o[4], grad=o[7], plate=o[10]))
            A = run(s0)
            for (f, Fmap) in ((x -> [-x[2], x[1], x[3]], [1 0 0; 0 0 -1; 0 1 0]),
                              (x -> [-x[1], x[2], x[3]], [1 0 0; 0 -1 0; 0 0 1]))
                P = [findmin(norm(X0[:, i] - f(X0[:, j])) for i in axes(X0, 2)) for j in axes(X0, 2)]
                @test maximum(first, P) <= 1e-9                # the mesh maps onto itself
                P = last.(P)
                X = run(shear(Fmap * Fsym, "force")[2])
                mapped(Y) = reduce(hcat, f.(eachcol(Y)))
                @test norm(X.plate - Fmap * A.plate) <= 1e-12 * norm(A.plate)
                @test all(norm(X.pos[k][:, P] - mapped(A.pos[k])) <= 1e-12 * norm(A.pos[k]) for k in 1:nsteps)
                @test all(norm(X.grad[k][:, P, l] - mapped(A.grad[k][:, :, l])) <= 1e-10 * norm(A.grad[k][:, :, l])
                          for k in 2:nsteps for l in 1:3)
            end
        end

        @testset "code paths under shear" begin
            model, s = shear(Fs, "force")
            a = simulate(model, s, conditions)
            # repeatable, and prediction-only moves the nodes the same way
            @test all(a[k] == simulate(model, s, conditions)[k] for k in eachindex(a))
            c = simulate(model, s, conditions; sensitivities=false)
            @test all(isapprox(c[4][k], a[4][k]; rtol=1e-8) for k in eachindex(a[4]))
            @test c[10] ≈ a[10] rtol=1e-8
            # per-step histories holding one value = the scalars
            _, s_hist = def_problem(Cylinder(r, h), 6, η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, β, Fs, "force",
                                    "bulk_viscosity", sim_time, dt; viscosity_model="constant",
                                    GMESH_MESH=false, β_top=fill(βt, nsteps))
            model_h, _ = shear(Fs, "force")
            model_h.η = fill(η, nsteps)
            d = simulate(model_h, s_hist, conditions)
            @test all(isapprox(d[4][k], a[4][k]; rtol=1e-12) for k in eachindex(a[4]))
            @test all(isapprox(d[7][k], a[7][k]; rtol=1e-10, atol=1e-14) for k in eachindex(a[7]))
            # contour sensitivities of a rotated view (45°) after one step, vs finite differences
            borders, grads, _ = project_contours(model, a[4], conditions; grad3D=a[7])
            fd(set!, Δ) = begin
                set!(+Δ); bp = project_contours(model, simulate(model, s, conditions)[4], conditions)[1]
                set!(-Δ); bm = project_contours(model, simulate(model, s, conditions)[4], conditions)[1]
                set!(0.0)
                [(bp[2][v] - bm[2][v]) / (2Δ) for v in eachindex(conditions.viewing_angles)]
            end
            dη = fd(δ -> (model.η = [η + δ]), 1e-3)
            dβt = fd(δ -> (s.β_top = [βt + δ]), 1e-3)
            for v in eachindex(conditions.viewing_angles)
                @test grads[2][v][1:2, :, 1] ≈ dη[v] rtol=1e-5 atol=1e-9
                @test grads[2][v][1:2, :, 2] ≈ dβt[v] rtol=1e-5 atol=1e-9
            end
            # UMFPACK (every Mac) = Pardiso
            sys = SQ._cached_squeeze_system(model, s)
            sys.lu = SQ._Umfpack(nothing)
            b = simulate(model, s, conditions)
            @test sys.lu isa SQ._Umfpack
            @test all(isapprox(b[4][k], a[4][k]; rtol=1e-8) for k in eachindex(a[4]))
            @test all(isapprox(b[7][k], a[7][k]; rtol=1e-6, atol=1e-12) for k in eachindex(a[7]))
            @test b[10] ≈ a[10] rtol=1e-8
        end

        @testset "exact sensitivities over a whole run" begin
            # (∂K/∂X · W) x, matrix-free, vs a central difference of the assembled matrix
            for cparam in (F, Fs)
                model, s = shear(cparam, "force")
                cache_s = smearFEM.StokesBasisCache(model)
                sys_s = SQ._squeeze_system(model, s)
                X0 = copy(model.mesh_x.NodeList)
                ztop, zbtm = maximum(X0[3, :]), minimum(X0[3, :])
                W = randn(MersenneTwister(3), size(X0)...)
                W[3, abs.(X0[3, :] .- ztop) .< 1e-9] .= 0.3        # the top stays flat, the bottom on the table
                W[3, abs.(X0[3, :] .- zbtm) .< 1e-9] .= 0.0
                xs = randn(MersenneTwister(4), size(sys_s.K, 1))
                y = [zeros(size(sys_s.K, 1))]
                SQ._assemble_squeeze_system!(sys_s, model, cache_s, η, β, βt)
                SQ._shape_products!(y, sys_s, model, cache_s, [W], xs, η, β, βt, SQ.ShapeProductBuffers(sys_s, model, 1))
                ε = 1e-5 / maximum(abs, W)
                Kpm = map((1, -1)) do sgn
                    model.mesh_x.NodeList = X0 + sgn * ε * W
                    SQ._assemble_squeeze_system!(sys_s, model, cache_s, η, β, βt)
                    copy(sys_s.K)
                end
                model.mesh_x.NodeList = X0
                fdK = (Kpm[1] - Kpm[2]) * xs / (2ε)
                @test norm(y[1] - fdK) <= 1e-7 * norm(fdK)
            end
            # whole-run sensitivities vs central differences of whole runs, force and mixed control
            for (cparam, ctrl) in ((Fs, "force"), ([-0.5; 30000.0; -15000.0] .* ones(3, nsteps), ["velocity", "force", "force"]))
                θ0 = [η, βt, β]
                runθ(θ; kw...) = begin
                    m, sc = def_problem(Cylinder(r, h), 6, θ[1], :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, θ[3], cparam, ctrl,
                                        "constant", sim_time, dt; GMESH_MESH=false, β_top=[θ[2]])
                    simulate(m, sc, conditions; kw...)
                end
                ex = runθ(θ0)
                fr = runθ(θ0; frozen_geometry=true)
                for i in 1:3
                    δ = 1e-4 * θ0[i]
                    tp = copy(θ0); tp[i] += δ; tm = copy(θ0); tm[i] -= δ
                    P = runθ(tp; sensitivities=false)[4]; M = runθ(tm; sensitivities=false)[4]
                    for k in 2:(nsteps + 1)
                        fdk = (P[k] - M[k]) / (2δ)
                        @test norm(ex[7][k][:, :, i] - fdk) <= 1e-6 * norm(fdk)
                    end
                    @test fr[7][2][:, :, i] == ex[7][2][:, :, i]         # one step: the same
                    fdN = (P[end] - M[end]) / (2δ)
                    @test norm(fr[7][end][:, :, i] - fdN) > 1e-3 * norm(fdN)   # frozen is not exact later
                end
            end
            # UMFPACK gives the same exact sensitivities
            model, s = shear(Fs, "force")
            a = simulate(model, s, conditions)
            SQ._cached_squeeze_system(model, s).lu = SQ._Umfpack(nothing)
            b = simulate(model, s, conditions)
            @test all(isapprox(b[7][k], a[7][k]; rtol=1e-6, atol=1e-12) for k in eachindex(a[7]))
        end

        @testset "zero shear force = the old model on a symmetric mesh" begin
            # [F; 0; 0] frees the plate tangentially with no force; the vector F holds it. On this
            # symmetric mesh a normal force pushes nothing sideways, so the two agree to round-off.
            # (On an unsymmetric Tet mesh they differ by ~1e-6 relative: held vs free plate.)
            model, s_vec = problem(F, "force")
            _, s_tied = problem([F'; zeros(2, nsteps)], "force")
            mB, s_sep = shear([F'; zeros(2, nsteps)], "force"; βtop=[β])
            @test mB.mesh_u.NodeList == model.mesh_u.NodeList && mB.mesh_u.IEN == model.mesh_u.IEN
            run(s) = (o = simulate(model, s, conditions); (pos=o[4], grad=o[7], plate=o[10]))   # one model
            A = run(s_vec)
            rel(a, b) = norm(b) == 0 ? norm(a) : norm(a - b) / norm(b)
            for (s, tol) in ((s_tied, 1e-12), (s_sep, 1e-8))
                X = run(s)
                @test maximum(abs, X.plate[2:3, :]) <= 1e-12 * maximum(abs, A.plate[1, :])
                @test all(rel(X.pos[k], A.pos[k]) <= 1e-12 for k in eachindex(A.pos))
                @test all(rel(X.grad[k][:, :, 1], A.grad[k][:, :, 1]) <= tol for k in eachindex(A.grad))
                # with β_top given separately, ∂/∂β_t + ∂/∂β_b is the tied ∂/∂β
                gβ(G) = size(G, 3) == 3 ? G[:, :, 2] + G[:, :, 3] : G[:, :, 2]
                @test all(rel(gβ(X.grad[k]), A.grad[k][:, :, 2]) <= tol for k in eachindex(A.grad))
            end
        end

        @testset "shear near no-slip (β 1e8): solves to round-off" begin
            # entries β·area ~ 2e11 next to η·h ~ 6e2: the residual stalls near 1e-8 ‖b‖ (it threw
            # "lagged solve did not converge"); the backward error is at round-off
            Ut = map((1e7, 1e8)) do βv
                m, s = def_problem(Cylinder(25.0, 40.0), 4, 100.0, :Tet, 2, 3, :Tet, 1, 1, :Tet, 2, βv,
                                   repeat([-9518.61, 3000.0, 0.0], 1, 2), "force", "constant", 0.2, 0.1;
                                   GMESH_MESH=true)
                o = simulate(m, s, Conditions(); sensitivities=true)
                @test all(isfinite, o[7][end])
                o[10][:, end]
            end
            @test norm(Ut[2] - Ut[1]) <= 1e-5 * norm(Ut[1])      # slip length η/β → 0: no-slip limit
        end
    end
end
