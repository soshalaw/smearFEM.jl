using smearFEM
using Test
using LinearAlgebra
using SparseArrays

# The rigid probe of arbitrary shape (src/solver/probe.jl, probe_system.jl;
# probe_arbitrary_surface.pdf).
const PR = smearFEM

@testset "probe" begin

    r, h = 25.0, 40.0
    η, β = 100.0, 100.0
    dt = 0.1
    problem(cparam, control, sim_time; β_top=Float64[]) =
        def_problem(Cylinder(r, h), 6, η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, β, cparam, control, "constant",
                    sim_time, dt; GMESH_MESH=false, β_top=β_top)

    @testset "level sets" begin
        unit = eachcol(Matrix(1.0I, 3, 3))
        fd(f, y; ε=1e-6) = hcat([(f(y .+ ε .* e) .- f(y .- ε .* e)) ./ 2ε for e in unit]...)
        y = [0.7, -1.3, -2.1]
        for p in (FlatProbe(), SphereProbe(3.0), EllipsoidProbe(4.0, 2.5, 3.0))
            g = probe_gradient(p, y)
            @test vec(fd(y -> [probe_level_set(p, y)], y)) ≈ g rtol = 1e-8
            @test fd(y -> probe_gradient(p, y), y) ≈ probe_hessian(p, y) rtol = 1e-7 atol = 1e-9
            n = probe_normal(p, y)
            @test norm(n) ≈ 1
            @test dot(n, g) < 0                       # into the probe: against ∇φ
        end
        # the lowest point of a sphere and the flat plate: n = e_z (material below)
        @test probe_normal(SphereProbe(2.0), [0.0, 0.0, -2.0]) ≈ [0, 0, 1]
        @test probe_normal(FlatProbe(), [5.0, 1.0, 0.0]) == [0, 0, 1]
        @test_throws ArgumentError SphereProbe(0.0)
        @test_throws ArgumentError EllipsoidProbe(1.0, -1.0, 1.0)
    end

    @testset "flat probe = the top plate of simulate" begin
        sim_time = 0.5
        nsteps = round(Int, sim_time / dt)
        conditions = Conditions(camera_matrix=get_camera_matrix(), obj_pose=[150.0, 0.0, 20.0],
                                viewing_angles=[0.0])
        F = fill(-9518.61, nsteps)
        shear = vcat(F', fill(2000.0, 1, nsteps), fill(-1000.0, 1, nsteps))
        cases = (("squeeze, force", F, "force", Float64[]),
                 ("squeeze, velocity", fill(-1.0, nsteps), "velocity", Float64[]),
                 ("shear force, β_top ≠ β", shear, "force", [50.0]),
                 ("mixed: n velocity, t force", vcat(fill(-1.0, 1, nsteps), shear[2:3, :]),
                  ["velocity", "force", "force"], [50.0]))
        for (label, cparam, control, β_top) in cases
            @testset "$label" begin
                model, scene = problem(cparam, control, sim_time; β_top=β_top)
                out = simulate(model, scene, conditions; sensitivities=false)
                pos, plate = out[4], out[10]
                res = simulate_probe(model, scene, FlatProbe())
                # the old solver iterates to a relative residual of 1e-9
                for k in 2:length(pos)
                    @test norm(res.pos3D[k] - pos[k]) <= 1e-7 * norm(pos[k] - pos[1])
                end
                moved = res.probe_position[:, 2:end] .- res.probe_position[:, 1]
                plate_xyz = cumsum(plate[[2, 3, 1], :], dims=2)
                @test norm(moved - plate_xyz) <= 1e-7 * norm(plate_xyz)
                # a force-driven direction gets exactly its force
                for (j, row) in enumerate((2, 3, 1))
                    scene.control[row] == "force" &&
                        @test res.force[j, :] ≈ scene.cParam[row, 1:nsteps] rtol = 1e-10
                end
            end
        end
    end

    @testset "curved probes" begin
        sim_time = 0.3
        nsteps = round(Int, sim_time / dt)
        push = vcat(fill(-5000.0, 1, nsteps), zeros(2, nsteps))       # rows n (z), t1 (x), t2 (y)
        β_c = 80.0
        probes = (("sphere", SphereProbe(50.0), [0.0, 0.0, h + 47.0], :sphere),
                  ("spheroid", EllipsoidProbe(30.0, 30.0, 20.0), [0.0, 0.0, h + 17.0], :spheroid),
                  ("ellipsoid off-axis", EllipsoidProbe(35.0, 25.0, 20.0), [2.0, -1.0, h + 17.0], :general))
        for (label, probe, x_p, kind) in probes
            @testset "$label" begin
                model, scene = problem(push, "force", sim_time; β_top=[β_c])
                faces = indent_mesh!(model, probe, x_p)
                @test length(faces) >= 4
                X0 = model.mesh_x.NodeList
                cn = unique(vec(model.mesh_u.IEN_top[:, faces]))
                @test all(k -> abs(probe_level_set(probe, X0[:, k] .- x_p)) < 1e-9, cn)
                # the pressure mesh moved with its velocity nodes
                Xp = model.mesh_p.NodeList
                @test all(k -> minimum(norm(X0[:, j] - Xp[:, k]) for j in axes(X0, 2)) < 1e-12, axes(Xp, 2))

                res = simulate_probe(model, scene, probe; x_p=x_p, faces=faces)
                # the first solve uses the faces' nodes; nodes that enter the probe join later
                @test sort(res.contact_history[1]) == sort(cn)
                @test all(i -> issubset(res.contact_history[i - 1], res.contact_history[i]),
                          2:length(res.contact_history))
                @test issubset(res.contact_history[end], res.contact_nodes)

                # one step's system, rebuilt: identities of the formulation (Sections 2-3)
                reset_model!(model)
                cache = PR.StokesBasisCache(model)
                sys = PR._probe_system(model, scene, faces)
                PR._assemble_probe_system!(sys, model, cache, probe, x_p, η, β, β_c)
                C = PR._probe_unit_responses!(sys)
                @test C ≈ res.resistance[1] rtol = 1e-12
                @test norm(C - C') <= 1e-12 * norm(C)
                @test minimum(eigvals(Symmetric(C))) > 0
                @test norm(sys.K - sys.K') <= 1e-14 * norm(sys.K, 1)
                u = res.probe_velocity[:, 1]
                @test res.force[:, 1] ≈ C * u rtol = 1e-10
                @test res.force[:, 1] ≈ [0, 0, -5000.0] rtol = 1e-10
                z = sys.Z * u
                v = PR._probe_nodal_velocity(sys, z)
                λ = z[(sys.nf + sys.np + 1):end]
                # no penetration: n_k·(v_k - u_p) = 0 at every contact node
                @test maximum(abs(dot(sys.normals[:, i], v[:, k] - u)) for (i, k) in enumerate(sys.cnodes)) <=
                      1e-12 * norm(u)
                # power: F·u_p = viscous + table slip + probe slip dissipation
                a = z[1:sys.nf]
                D = dot(a, sys.K[1:sys.nf, 1:sys.nf] * a) - 2dot(a, sys.G[1:sys.nf, :] * u) +
                    dot(u, sys.ESE * u)
                @test dot(res.force[:, 1], u) ≈ D rtol = 1e-12
                @test all(<(0), λ)                       # compression everywhere under the probe
                # nodal forces sum to F; the moment's normal part vanishes only on a sphere about x_p
                f = PR._probe_nodal_forces(sys, v, λ, u)
                @test vec(sum(f, dims=2)) ≈ res.force[:, 1] rtol = 1e-12
                Mn = sum(cross(X0[:, k] .- x_p, λ[i] .* sys.normals[:, i])
                         for (i, k) in enumerate(sys.cnodes))
                scale = 5000.0 * r
                if kind == :sphere
                    @test norm(Mn) <= 1e-12 * scale
                elseif kind == :spheroid
                    @test abs(Mn[3]) <= 1e-12 * scale     # rotation about the axis: no normal moment
                else
                    @test norm(Mn) > 1e-3 * scale
                end
                # an axisymmetric push stays vertical; an off-axis ellipsoid slides and tilts
                if kind == :general
                    @test norm(res.probe_velocity[1:2, :]) > 1e-2 * norm(res.probe_velocity[3, :])
                    @test norm(res.moment[:, 1]) > 1e-3 * scale
                else
                    @test norm(res.probe_velocity[1:2, :]) <= 1e-10 * norm(res.probe_velocity[3, :])
                    @test norm(res.moment) <= 1e-10 * scale
                end

                # mixed control reproduces the force-driven run: z by force, x and y by its velocity
                mixed = deepcopy(scene)
                mixed.cParam = vcat(push[1:1, :], res.probe_velocity[1:2, :])
                mixed.control = ["force", "velocity", "velocity"]
                resm = simulate_probe(model, mixed, probe; x_p=x_p, faces=faces)
                @test resm.probe_velocity ≈ res.probe_velocity rtol = 1e-10
                @test resm.force ≈ res.force rtol = 1e-9 atol = 1e-8 * 5000
                # and velocity control gives back the force
                vel = deepcopy(scene)
                vel.cParam = res.probe_velocity[[3, 1, 2], :]
                vel.control = fill("velocity", 3)
                resv = simulate_probe(model, vel, probe; x_p=x_p, faces=faces)
                @test resv.force ≈ res.force rtol = 1e-9 atol = 1e-8 * 5000
            end
        end
    end

    @testset "sensitivities" begin
        conditions = Conditions(camera_matrix=get_camera_matrix(), obj_pose=[150.0, 0.0, 20.0],
                                viewing_angles=[0.0])
        rel(a, b) = norm(a - b) / norm(b)

        @testset "flat probe = simulate's exact sensitivities" begin
            sim_time = 0.3
            nsteps = round(Int, sim_time / dt)
            F = fill(-9518.61, nsteps)
            shear = vcat(fill(-1.0, 1, nsteps), fill(2000.0, 1, nsteps), fill(-1000.0, 1, nsteps))
            for (label, cparam, control, β_top) in (("squeeze, one β", F, "force", Float64[]),
                                                    ("mixed shear, β_top ≠ β", shear,
                                                     ["velocity", "force", "force"], [50.0]))
                @testset "$label" begin
                    model, scene = problem(cparam, control, sim_time; β_top=β_top)
                    g = simulate(model, scene, conditions)[7]
                    S = simulate_probe(model, scene, FlatProbe(); sensitivities=true).sensitivity
                    @test S.θ == (isempty(β_top) ? (:η, :β) : (:η, :β_c, :β_b))
                    @test size(S.pos3D[end]) == size(g[end])
                    @test all(k -> rel(S.pos3D[k], g[k]) <= 1e-7, 2:length(g))
                end
            end
        end

        # off-axis ellipsoid: every direction and parameter couples, and the normals turn
        probe, x_p, β_c = EllipsoidProbe(35.0, 25.0, 20.0), [2.0, -1.0, h + 17.0], 80.0
        sim_time = 0.3
        nsteps = round(Int, sim_time / dt)
        θ0 = (η, β_c, β)
        function set_param!(model, scene, j, v)
            j == 1 && (model.η = model.η isa AbstractVector ? [v] : v)
            j == 2 && (scene.β_top = [v])
            j == 3 && (scene.β = scene.β isa AbstractVector ? [v] : v)
        end
        # central differences of whole runs, relative step 1e-5
        function fd_runs(model, scene, faces, j)
            ε = 1e-5 * θ0[j]
            run(v) = (set_param!(model, scene, j, v);
                      simulate_probe(model, scene, probe; x_p=x_p, faces=faces))
            rp, rm = run(θ0[j] + ε), run(θ0[j] - ε)
            set_param!(model, scene, j, θ0[j])
            return map(f -> (getfield(rp, f) - getfield(rm, f)) / 2ε,
                       (pos=:pos3D, xp=:probe_position, up=:probe_velocity, F=:force, M=:moment))
        end

        @testset "curved probe under force: whole-run finite differences" begin
            push = vcat(fill(-5000.0, 1, nsteps), fill(800.0, 1, nsteps), fill(-300.0, 1, nsteps))
            model, scene = problem(push, "force", sim_time; β_top=[β_c])
            faces = indent_mesh!(model, probe, x_p)
            res = simulate_probe(model, scene, probe; x_p=x_p, faces=faces, sensitivities=true)
            S = res.sensitivity
            @test S.θ == (:η, :β_c, :β_b)
            for j in 1:3
                fd = fd_runs(model, scene, faces, j)
                @test rel(S.pos3D[end][:, :, j], fd.pos[end]) <= 1e-5
                @test rel(S.probe_position[:, j, :], fd.xp) <= 1e-5
                @test rel(S.probe_velocity[:, j, :], fd.up) <= 1e-5
                @test rel(S.moment[:, j, :], fd.M) <= 1e-5
                @test norm(S.force[:, j, :]) <= 1e-10 * 5000 / θ0[j]      # the force is prescribed
            end
            # step 1, frozen geometry: η∂_η + β_c∂_βc + β_b∂_βb = -1 on the velocities
            @test sum(θ0[j] .* S.probe_velocity[:, j, 1] for j in 1:3) ≈ -res.probe_velocity[:, 1] rtol =
                  1e-10
            # paper 1's frozen geometry: exact after one step only
            Sf = simulate_probe(model, scene, probe; x_p=x_p, faces=faces, sensitivities=true,
                                frozen_geometry=true).sensitivity
            @test Sf.pos3D[2] ≈ S.pos3D[2] rtol = 1e-12
            @test rel(Sf.pos3D[end], S.pos3D[end]) > 1e-4
        end

        @testset "curved probe under velocity: homogeneity of the whole run" begin
            vel = vcat(fill(-1.0, 1, nsteps), fill(0.3, 1, nsteps), fill(-0.2, 1, nsteps))
            model, scene = problem(vel, "velocity", sim_time; β_top=[β_c])
            faces = indent_mesh!(model, probe, x_p)
            res = simulate_probe(model, scene, probe; x_p=x_p, faces=faces, sensitivities=true)
            S = res.sensitivity
            # the motion does not depend on θ's scale, the forces scale with it
            @test norm(sum(θ0[j] .* S.pos3D[end][:, :, j] for j in 1:3)) <= 1e-10 * norm(S.pos3D[end])
            @test norm(S.probe_position) == 0
            @test sum(θ0[j] .* S.force[:, j, :] for j in 1:3) ≈ res.force rtol = 1e-10
            @test sum(θ0[j] .* S.moment[:, j, :] for j in 1:3) ≈ res.moment rtol = 1e-10
            fd = fd_runs(model, scene, faces, 2)
            @test rel(S.force[:, 2, :], fd.F) <= 1e-5
            @test rel(S.pos3D[end][:, :, 2], fd.pos[end]) <= 1e-5
        end
    end

    @testset "contact set update" begin
        rel(a, b) = norm(a - b) / norm(b)
        dist(p, X, k, x_p) = PR._probe_distance(p, X, k, x_p)
        problem_dt(cparam, control, Δt, probe, x_p; ne=6) = begin
            model, scene = def_problem(Cylinder(r, h), ne, η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, β, cparam,
                                       control, "constant", Δt * size(cparam, 2), Δt; GMESH_MESH=false,
                                       β_top=[80.0])
            indent_mesh!(model, probe, x_p)
            model, scene
        end
        # the contact set of each step's end: the next step's, or the run's last
        set_after(res, it) = it < length(res.contact_history) ? res.contact_history[it + 1] :
                                                                 res.contact_nodes

        @testset "closest point on the probe and its Jacobian" begin
            unit = eachcol(Matrix(1.0I, 3, 3))
            fd(f, y; ε=1e-6) = hcat([(f(y .+ ε .* e) .- f(y .- ε .* e)) ./ 2ε for e in unit]...)
            cases = ((FlatProbe(), ([0.4, -0.7, 0.2], [1.0, 2.0, -0.3])),
                     (SphereProbe(3.0), ([0.4, -0.7, -2.6], [1.0, 0.5, -3.2])),
                     (EllipsoidProbe(4.0, 2.5, 3.0), ([0.3, 0.5, -2.7], [1.0, -0.5, -3.3], [3.2, 1.0, -1.0])))
            for (p, ys) in cases, y in ys
                z, J = PR._closest_point(p, y)
                L = PR._probe_size(p)
                @test abs(dist(p, reshape(z, 3, 1), 1, zeros(3))) <= 1e-12 * L        # on the surface
                g = probe_gradient(p, z)
                @test norm(cross(y - z, g)) <= 1e-10 * norm(y - z) * norm(g)          # along its normal
                @test fd(y -> PR._closest_point(p, y)[1], y) ≈ J rtol = 1e-6 atol = 1e-8
                @test norm(J * probe_normal(p, z)) <= 1e-10                          # n moves y off, not z
            end
        end

        @testset "flat probe: update on = update off" begin
            F = vcat(fill(-9518.61, 1, 4), fill(2000.0, 1, 4), fill(-1000.0, 1, 4))
            model, scene = problem(F, "force", 0.4; β_top=[50.0])
            on = simulate_probe(model, scene, FlatProbe())
            off = simulate_probe(model, scene, FlatProbe(); contact_update=false)
            @test sort(on.contact_nodes) == sort(off.contact_nodes)
            @test all(k -> rel(on.pos3D[k], off.pos3D[k]) <= 1e-12, 2:length(on.pos3D))
            @test on.probe_velocity ≈ off.probe_velocity rtol = 1e-12
            @test maximum(on.projection) <= 1e-12 * h
        end

        # R 16.7 sphere 4 mm deep pushed with 12 kN: rings of nodes join at steps 17 and 18
        probe, x_p = SphereProbe(16.7), [0.0, 0.0, h + 16.7 - 4.0]
        L = PR._probe_size(probe)
        push = vcat(fill(-12000.0, 1, 20), zeros(2, 20))

        @testset "nodes entering the probe join the contact" begin
            model, scene = problem_dt(push, "force", dt, probe, x_p)
            res = simulate_probe(model, scene, probe; x_p=x_p)
            hist = res.contact_history
            @test all(i -> issubset(hist[i - 1], hist[i]), 2:length(hist))
            @test length(res.contact_nodes) >= length(hist[1]) + 12
            first_entry = findfirst(i -> length(hist[i]) > length(hist[i - 1]), 2:length(hist)) + 1
            for it in 1:20
                X, xp = res.pos3D[it + 1], res.probe_position[:, it + 1]
                @test maximum(k -> abs(dist(probe, X, k, xp)), set_after(res, it)) <= 1e-12 * L   # on it
                @test minimum(k -> dist(probe, X, k, xp), axes(X, 2)) >= -1e-9 * L               # none in it
            end
            # one step late: a joining node had gone in by at most one step's motion, then moved out
            @test maximum(res.projection) <= dt * maximum(norm.(eachcol(res.velocity[end])))
            @test maximum(res.projection[1:(first_entry - 2)]) <= 1e-4
            # more contact, more resistance: the push slows at once, then changes smoothly again
            u = abs.(res.probe_velocity[3, :])
            @test u[first_entry] < 0.9 * u[first_entry - 1]
            @test all(i -> abs(u[i] / u[i - 1] - 1) < 0.01, 2:(first_entry - 1))
            # without the update the same push leaves nodes inside the probe
            reset_model!(model)
            off = simulate_probe(model, scene, probe; x_p=x_p, contact_update=false)
            X, xp = off.pos3D[end], off.probe_position[:, end]
            @test minimum(k -> dist(probe, X, k, xp), axes(X, 2)) < -0.05
            @test off.contact_nodes == hist[1]
        end

        @testset "contact nodes off the contact faces" begin
            # 2 mm deep, the footprint is inside one face: nodes in contact, no contact face
            x2 = [0.0, 0.0, h + 16.7 - 2.0]
            model, scene = problem_dt(vcat(fill(-1.0, 1, 1), zeros(2, 1)), "velocity", dt, probe, x2)
            res = simulate_probe(model, scene, probe; x_p=x2)
            start = res.contact_history[1]
            @test !isempty(start)
            reset_model!(model)
            cand = PR._contact_candidates(model, PR._probe_dofs(model, scene)[3])
            sys = PR._probe_system(model, scene, cand, in(Set(start)).(cand))
            @test isempty(sys.faces)
            PR._assemble_probe_system!(sys, model, PR.StokesBasisCache(model), probe, x2, η, β, 80.0)
            C = PR._probe_unit_responses!(sys)
            @test C ≈ res.resistance[1] rtol = 1e-12
            @test norm(C - C') <= 1e-12 * norm(C)
            @test minimum(eigvals(Symmetric(C))) > 0
            u = res.probe_velocity[:, 1]
            z = sys.Z * u
            v = PR._probe_nodal_velocity(sys, z)
            λ = z[(sys.nf + sys.np + 1):end]
            @test all(==(0), λ[.!sys.active])                       # the candidates not in contact
            @test maximum(abs(dot(sys.normals[:, k], v[:, sys.cnodes[k]] - u))
                          for k in findall(sys.active)) <= 1e-12 * norm(u)
            a = z[1:sys.nf]
            D = dot(a, sys.K[1:sys.nf, 1:sys.nf] * a) - 2dot(a, sys.G[1:sys.nf, :] * u) + dot(u, sys.ESE * u)
            @test dot(res.force[:, 1], u) ≈ D rtol = 1e-12
            @test norm(sys.ESE) == 0                                 # no contact face, no probe slip
        end

        @testset "sensitivities with nodes joining: whole-run finite differences" begin
            # off-axis ellipsoid, z by velocity and x, y by force: nodes join at steps 3, 4, 6, 7, 8
            pe, xe = EllipsoidProbe(35.0, 25.0, 20.0), [2.0, -1.0, h + 17.0]
            cp = vcat(fill(-1.0, 1, 8), fill(500.0, 1, 8), fill(-300.0, 1, 8))
            control = ["velocity", "force", "force"]
            model, scene = problem_dt(cp, control, dt, pe, xe)
            res = simulate_probe(model, scene, pe; x_p=xe, sensitivities=true)
            hist = res.contact_history
            @test length(res.contact_nodes) > length(hist[1]) && length(hist[end]) > length(hist[2])
            S = res.sensitivity
            θ0 = (η, 80.0, β)
            set!(j, v) = j == 1 ? (model.η = model.η isa AbstractVector ? [v] : v) :
                         j == 2 ? (scene.β_top = [v]) : (scene.β = scene.β isa AbstractVector ? [v] : v)
            for j in 1:3
                ε = 1e-5 * θ0[j]
                rp, rm = map((θ0[j] + ε, θ0[j] - ε)) do v
                    set!(j, v)
                    simulate_probe(model, scene, pe; x_p=xe)
                end
                set!(j, θ0[j])
                # the same contact history at ±ε: the derivative holds the discrete set fixed
                @test rp.contact_history == hist && rm.contact_history == hist
                @test rp.contact_nodes == res.contact_nodes == rm.contact_nodes
                @test rel(S.pos3D[end][:, :, j], (rp.pos3D[end] - rm.pos3D[end]) / 2ε) <= 1e-5
                @test rel(S.probe_position[:, j, :], (rp.probe_position - rm.probe_position) / 2ε) <= 1e-5
                @test rel(S.force[:, j, :], (rp.force - rm.force) / 2ε) <= 1e-5
                @test rel(S.moment[:, j, :], (rp.moment - rm.moment) / 2ε) <= 1e-5
            end

            @testset "two windows = one run" begin
                reset_model!(model)
                w1, w2 = deepcopy(scene), deepcopy(scene)
                w1.cParam, w2.cParam = cp[:, 1:4], cp[:, 5:8]
                w1.sim_time = w2.sim_time = 4dt
                r1 = simulate_probe(model, w1, pe; x_p=xe)
                update_model!(model)
                r2 = simulate_probe(model, w2, pe; x_p=r1.probe_position[:, end], nodes=r1.contact_nodes)
                @test vcat(r1.contact_history, r2.contact_history) == hist
                @test r2.contact_nodes == res.contact_nodes
                @test rel(r2.pos3D[end], res.pos3D[end]) <= 1e-12
                @test rel(hcat(r1.force, r2.force), res.force) <= 1e-12
            end
        end

        @testset "start checks" begin
            model, scene = problem(vcat(fill(-1.0, 1, 1), zeros(2, 1)), "velocity", dt)
            sphere, xs = SphereProbe(50.0), [0.0, 0.0, h + 47.0]       # 3 mm into the unfitted mesh
            X0 = model.mesh_x.NodeList
            top = unique(vec(model.mesh_u.IEN_top))
            centre = top[argmin([norm(X0[1:2, k]) for k in top])]
            @test_throws ArgumentError simulate_probe(model, scene, sphere; x_p=xs)      # touches no node
            @test_throws ArgumentError simulate_probe(model, scene, sphere; x_p=xs, nodes=[centre])  # inside
            table = first(unique(vec(model.mesh_u.IEN_bottom)))
            @test_throws ArgumentError simulate_probe(model, scene, FlatProbe(); nodes=[table])
        end

        @testset "fold check" begin
            model, _ = problem(fill(-1.0, 1), "velocity", dt)
            X = copy(model.mesh_x.NodeList)
            IEN = model.mesh_x.IEN
            grads = PR._fold_check_gradients(:Hex, 2)
            @test length(grads) == 35                                   # 27 nodes + 8 Gauss points
            det0 = zeros(length(grads), size(IEN, 2))
            for e in axes(IEN, 2)
                PR._element_dets!(view(det0, :, e), X, IEN, e, grads)
            end
            sgn = vec(sign.(sum(det0, dims=1)))
            det0 .*= sgn'
            # the structured cylinder has elements with det J < 0 along one edge: skipped, not folds
            @test any(<(0), det0)
            @test PR._fold_check_nodes(:Hex, 2) == 27
            @test PR._check_folds(X, IEN, axes(IEN, 2), grads, det0, sgn, 1, 27) == 0
            e = 1
            nodes = IEN[:, e]
            c = sum(X[3, nodes]) / length(nodes)
            X[3, nodes] .= 2c .- X[3, nodes]                           # the element turned inside out
            @test_throws ErrorException PR._check_folds(X, IEN, [e], grads, det0, sgn, 1, 27)
            Xn = copy(model.mesh_x.NodeList)                           # a valid mesh with one NaN node
            Xn[1, nodes[1]] = NaN
            @test_throws ErrorException PR._check_folds(Xn, IEN, [e], grads, det0, sgn, 1, 27)
        end

        @testset "fold check: a Tet10 inverted at a corner only is counted, not a fold" begin
            model, _ = def_problem(Cylinder(r, h), 6, η, :Tet, 2, 3, :Tet, 1, 1, :Tet, 2, β, fill(-1.0, 1),
                                   "velocity", "constant", dt, dt; GMESH_MESH=true)
            X = copy(model.mesh_x.NodeList)
            IEN = model.mesh_x.IEN
            grads = PR._fold_check_gradients(:Tet, 2)
            n_nodes = PR._fold_check_nodes(:Tet, 2)
            @test (length(grads), n_nodes) == (14, 10)
            det0 = zeros(length(grads), size(IEN, 2))
            for e in axes(IEN, 2)
                PR._element_dets!(view(det0, :, e), X, IEN, e, grads)
            end
            sgn = vec(sign.(sum(det0, dims=1)))
            det0 .*= sgn'
            # an edge a-b with its mid-node m at the midpoint, found by position (no assumption on the
            # Tet10 node order; curved boundary edges are skipped)
            mid(e, a, b) = findfirst(k -> isapprox(X[:, k], (X[:, a] + X[:, b]) / 2; atol=1e-9), IEN[5:10, e])
            e = findfirst(e -> mid(e, IEN[1, e], IEN[2, e]) !== nothing, axes(IEN, 2))
            a, b = IEN[1, e], IEN[2, e]
            m = IEN[4 + mid(e, a, b), e]
            @test PR._check_folds(X, IEN, [e], grads, det0, sgn, 1, n_nodes) == 0
            # past the quarter point det J changes sign at corner a, the quadrature points stay valid
            X[:, m] = X[:, a] + 0.2 * (X[:, b] - X[:, a])
            d = PR._element_dets!(zeros(length(grads)), X, IEN, e, grads) .* sgn[e]
            @test any(<=(0), d[1:n_nodes]) && all(>(0), d[(n_nodes + 1):end])
            @test PR._check_folds(X, IEN, [e], grads, det0, sgn, 1, n_nodes) == 1
            # the whole element inside out is a fold
            nodes = IEN[:, e]
            c = sum(X[3, nodes]) / length(nodes)
            X[3, nodes] .= 2c .- X[3, nodes]
            @test_throws ErrorException PR._check_folds(X, IEN, [e], grads, det0, sgn, 1, n_nodes)
        end

        @testset "Gmsh Tet cylinder: side faces in the contact pool" begin
            model, _ = def_problem(Cylinder(r, h), 6, η, :Tet, 2, 3, :Tet, 1, 1, :Tet, 2, β, fill(-1.0, 1),
                                   "velocity", "constant", dt, dt; GMESH_MESH=true)
            pool, ntop = PR._contact_pool(model)
            @test size(pool, 2) > ntop
            N_s, ΔN_s, _, _, _, _, w = PR.StokesBasisCache(model).bf_surface
            area(F) = PR._contact_face_mass!(zeros(1), ones(Int, size(F, 1), size(F, 1), size(F, 2)), F,
                                             model.mesh_x.NodeList, N_s, ΔN_s, w)[1]
            @test area(pool[:, 1:ntop]) ≈ π * r^2 rtol = 1e-3
            @test area(pool[:, (ntop + 1):end]) ≈ 2π * r * h rtol = 1e-3

            # a 6 mm sphere touching the wall at one node, pushed in along -x at 1 mm/s
            n = 10
            model, scene = def_problem(Cylinder(r, h), 6, η, :Tet, 2, 3, :Tet, 1, 1, :Tet, 2, β,
                                       vcat(zeros(1, n), fill(-1.0, 1, n), zeros(1, n)), "velocity",
                                       "constant", 0.2n, 0.2; GMESH_MESH=true, β_top=[80.0])
            X0 = model.mesh_x.NodeList
            side = model.mesh_u.side_nodes
            k = side[argmin([abs(X0[3, j] - h / 2) + abs(atan(X0[2, j], X0[1, j])) for j in side])]
            sphere = SphereProbe(6.0)
            xs = X0[:, k] .+ 6.0 .* [X0[1, k], X0[2, k], 0.0] ./ norm(X0[1:2, k])
            res = simulate_probe(model, scene, sphere; x_p=xs)
            @test res.contact_history[1] == [k]
            @test length(res.contact_nodes) > 1
            for it in 1:n
                X, xp = res.pos3D[it + 1], res.probe_position[:, it + 1]
                @test minimum(j -> dist(sphere, X, j, xp), axes(X, 2)) >= -1e-9 * 6.0
            end
            @test all(<(0), res.force[1, :])                         # the wall resists the push
            @test norm(res.moment) <= 1e-9 * norm(res.force) * 6.0   # normal forces through the centre
            # under force control one touching node cannot hold a force in every direction
            scene.cParam = vcat(zeros(1, n), fill(-1500.0, 1, n), zeros(1, n))
            scene.control = fill("force", 3)
            @test_throws ErrorException simulate_probe(model, scene, sphere; x_p=xs)
        end
    end

    @testset "structured cylinder side faces" begin
        model, _ = problem(fill(-1.0, 1), "velocity", dt)
        sides = model.mesh_u.IEN_sides
        @test size(sides, 1) == 9 && size(sides, 2) > 0
        X = model.mesh_u.initial_state
        @test all(isapprox.(hypot.(X[1, vec(sides)], X[2, vec(sides)]), r; rtol=1e-9))
        # corner normal (corners 1, 2, 4) points away from the axis
        outward = map(axes(sides, 2)) do f
            a, b, d = (X[:, sides[i, f]] for i in (1, 2, 4))
            n = cross(b - a, d - a)
            dot(n, [a[1], a[2], 0.0]) > 0
        end
        @test all(outward)
    end

    @testset "release off is the line's probe" begin
        n = 4
        model, scene = def_problem(Cylinder(r, h), 6, η, :Tet, 2, 3, :Tet, 1, 1, :Tet, 2, β,
                                   vcat(zeros(1, n), fill(-1.0, 1, n), zeros(1, n)), "velocity", "constant",
                                   0.2n, 0.2; GMESH_MESH=true, β_top=[80.0])
        X0 = model.mesh_x.NodeList
        k = argmin([abs(X0[3, j] - h / 2) + abs(atan(X0[2, j], X0[1, j])) for j in model.mesh_u.side_nodes])
        k = model.mesh_u.side_nodes[k]
        xs = X0[:, k] .+ 6.0 .* [X0[1, k], X0[2, k], 0.0] ./ norm(X0[1:2, k])
        default = simulate_probe(model, scene, SphereProbe(6.0); x_p=xs)
        off = simulate_probe(model, scene, SphereProbe(6.0); x_p=xs, release=false)
        @test off.released == [Int[] for _ in 1:n]
        @test off.node_inversions == default.node_inversions
        @test off.pos3D == default.pos3D && off.contact_history == default.contact_history
    end

    @testset "node release" begin
        rel(a, b) = norm(a - b) / norm(b)
        hexp(cparam, control; ne=6) =
            def_problem(Cylinder(r, h), ne, η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, β, cparam, control,
                        "constant", dt * size(cparam, 2), dt; GMESH_MESH=false, β_top=[80.0])
        tetp(cparam, control) =
            def_problem(Cylinder(r, h), 6, η, :Tet, 2, 3, :Tet, 1, 1, :Tet, 2, β, cparam, control,
                        "constant", dt * size(cparam, 2), dt; GMESH_MESH=true, β_top=[80.0])
        zrow(v) = vcat(reshape(v, 1, :), zeros(2, length(v)))          # rows n, t1, t2 = z, x, y

        @testset "exact face mass and recovered pressure" begin
            for (shape, ne) in ((:Hex, 6), (:Tet, 6))
                model, scene = shape == :Hex ? hexp(zrow([-1.0]), "velocity") : tetp(zrow([-1.0]), "velocity")
                X = model.mesh_x.NodeList
                F = model.mesh_u.IEN_top
                nodes = sort(unique(vec(F)))
                lo = Dict(k => i for (i, k) in enumerate(nodes))
                fs = model.mesh_u.surface_element_shape
                M = PR._exact_face_mass(F, X, fs, lo)
                @test isapprox(sum(M), π * r^2; rtol=shape == :Hex ? 1e-3 : 1e-2)    # faceted disk
                @test isposdef(Matrix(Symmetric(M)))                              # the code's rule is not
                if shape == :Tet       # ∫N_vertex = 0 exactly on a straight face (rim faces are curved)
                    straight(f) = all(norm(X[:, F[3 + a, f]] - (X[:, F[a, f]] + X[:, F[a % 3 + 1, f]]) / 2) <
                                      1e-9 for a in 1:3)
                    f = findfirst(straight, axes(F, 2))
                    Mf = PR._exact_face_mass(F[:, f:f], X, fs, lo)
                    @test maximum(abs, vec(sum(Mf, dims=2))[[lo[k] for k in F[1:3, f]]]) <= 1e-12 * sum(Mf)
                end
            end
            # a uniform and a linear pressure on the Hex top: λ = M p back to p. The side faces are taken out
            # of the pool: with them, faces at the rim carry λ = 0 at their inactive nodes and smooth p there.
            model, scene = hexp(zrow([-1.0]), "velocity")
            model.mesh_u.IEN_sides = Matrix{Int}(undef, 0, 0)
            sys = PR._probe_system(model, scene, collect(axes(model.mesh_u.IEN_top, 2)))
            X = model.mesh_x.NodeList
            lo = Dict(k => i for (i, k) in enumerate(sys.cnodes))
            M = PR._exact_face_mass(sys.pool, X, :Quad, lo)
            for p in (fill(-2.0, sys.nc), [-1.0 - 0.03X[1, k] + 0.02X[2, k] for k in sys.cnodes])
                pc, on_face = PR._recovered_contact_pressure(sys, X, M * p, :Quad)
                @test all(on_face) && rel(pc, p) <= 1e-12
            end
        end

        @testset "a pull releases every node, a push none (Hex, flat probe and sphere)" begin
            cp = zrow([-1.0, -1.0, -1.0, 1.0, 1.0, 1.0])
            for (probe, x_p) in ((FlatProbe(), nothing), (SphereProbe(50.0), [0.0, 0.0, h + 47.0]))
                model, scene = hexp(cp, "velocity")
                probe isa FlatProbe || indent_mesh!(model, probe, x_p)
                kw = probe isa FlatProbe ? (;) : (; x_p=x_p)
                bil = simulate_probe(model, scene, probe; kw...)
                res = simulate_probe(model, scene, probe; release=true, kw...)
                @test all(isempty, res.released[1:3])
                @test rel(res.pos3D[4], bil.pos3D[4]) <= 1e-14 && res.force[:, 1:4] == bil.force[:, 1:4]
                @test all(>(0), bil.contact_pressure[4])                  # bilateral: tension at the pull
                @test res.released[4] == bil.contact_history[4]           # all of it leaves
                @test isempty(res.contact_nodes) && all(isempty, res.contact_history[5:6])
                @test maximum(abs, res.force[:, 5:6]) == 0 && maximum(abs, res.velocity[6]) <= 1e-12
                @test res.pos3D[7] == res.pos3D[5]                        # the material stays put
                @test res.probe_position[3, 7] ≈ res.probe_position[3, 4] + 3dt
            end
            # under force control the probe cannot pull once it let go
            model, scene = hexp(zrow([-9000.0, -9000.0, 9000.0, 9000.0]), "force")
            @test_throws ErrorException simulate_probe(model, scene, FlatProbe(); release=true)
            @test_throws ArgumentError simulate_probe(model, scene, FlatProbe(); release=true,
                                                      contact_update=false)
        end

        @testset "Tet10: vertex multipliers under tension do not release nodes" begin
            model, scene = tetp(zrow([-1.0, -1.0, -1.0, 1.0]), "velocity")
            bil = simulate_probe(model, scene, FlatProbe())
            res = simulate_probe(model, scene, FlatProbe(); release=true, release_tol=1e-6)
            @test all(k -> count(>(0), bil.contact_pressure[k]) > 0, 1:3)  # λ_k > 0 at vertex nodes
            @test all(isempty, res.released[1:3])                         # recovered pressure < 0
            @test rel(res.pos3D[4], bil.pos3D[4]) <= 1e-14
            @test res.released[4] == bil.contact_history[4]               # the pull: every node, also
            @test count(>(0), bil.contact_pressure[4]) < length(res.released[4])  # those with λ_k < 0
            # a sphere pushed straight down: the contact edge's 1-5 % tension stays under the default
            sp, xs = SphereProbe(50.0), [0.0, 0.0, h + 47.0]
            model, scene = tetp(zrow(fill(-0.3, 10)), "velocity")
            indent_mesh!(model, sp, xs)
            @test all(isempty, simulate_probe(model, scene, sp; x_p=xs, release=true).released)
            @test any(!isempty, simulate_probe(model, scene, sp; x_p=xs, release=true,
                                               release_tol=1e-6).released)
        end

        @testset "sensitivities with nodes released: whole-run finite differences" begin
            pe, xe = EllipsoidProbe(35.0, 25.0, 20.0), [2.0, -1.0, h + 17.0]
            cp = vcat([-1.0 -1.0 -1.0 1.0 1.0], fill(0.5, 1, 5), fill(-0.3, 1, 5))
            model, scene = hexp(cp, "velocity")
            indent_mesh!(model, pe, xe)
            res = simulate_probe(model, scene, pe; x_p=xe, release=true, sensitivities=true)
            hist = res.contact_history
            @test length(hist[3]) > length(hist[1]) && !isempty(res.released[4]) && isempty(hist[5])
            S = res.sensitivity
            θ0 = (η, 80.0, β)
            set!(j, v) = j == 1 ? (model.η = model.η isa AbstractVector ? [v] : v) :
                         j == 2 ? (scene.β_top = [v]) : (scene.β = scene.β isa AbstractVector ? [v] : v)
            for j in 1:3
                ε = 1e-5 * θ0[j]
                rp, rm = map((θ0[j] + ε, θ0[j] - ε)) do v
                    set!(j, v)
                    simulate_probe(model, scene, pe; x_p=xe, release=true)
                end
                set!(j, θ0[j])
                @test rp.contact_history == hist && rm.contact_history == hist
                @test rp.released == res.released == rm.released
                @test rel(S.pos3D[end][:, :, j], (rp.pos3D[end] - rm.pos3D[end]) / 2ε) <= 1e-5
                @test rel(S.force[:, j, :], (rp.force - rm.force) / 2ε) <= 1e-5
                @test rel(S.moment[:, j, :], (rp.moment - rm.moment) / 2ε) <= 1e-5
            end

            @testset "two windows = one run (split before and after the release)" begin
                for split in (3, 4)
                    model, scene = hexp(cp, "velocity")          # update_model! moved the last one's start
                    indent_mesh!(model, pe, xe)
                    w1, w2 = deepcopy(scene), deepcopy(scene)
                    w1.cParam, w2.cParam = cp[:, 1:split], cp[:, (split + 1):5]
                    w1.sim_time, w2.sim_time = split * dt, (5 - split) * dt
                    r1 = simulate_probe(model, w1, pe; x_p=xe, release=true)
                    update_model!(model)
                    r2 = simulate_probe(model, w2, pe; x_p=r1.probe_position[:, end], nodes=r1.contact_nodes,
                                        release=true)
                    @test vcat(r1.contact_history, r2.contact_history) == hist
                    @test vcat(r1.released, r2.released) == res.released
                    @test rel(r2.pos3D[end], res.pos3D[end]) <= 1e-12
                    @test rel(hcat(r1.force, r2.force), res.force) <= 1e-12
                end
            end
        end
    end

    @testset "backends and meshes" begin
        probe, β_c = SphereProbe(50.0), 80.0
        rel(a, b) = norm(a - b) / norm(b)

        @testset "UMFPACK = Pardiso, geometric terms on" begin
            x_p = [1.0, 0.5, h + 48.0]
            model, scene = problem(fill(-3000.0, 1), "force", 0.1; β_top=[β_c])
            faces = indent_mesh!(model, probe, x_p)
            function one_step(umfpack)
                reset_model!(model)
                cache = PR.StokesBasisCache(model)
                sys = PR._probe_system(model, scene, faces)
                umfpack && (sys.lu = PR._Umfpack(nothing))
                PR._assemble_probe_system!(sys, model, cache, probe, x_p, η, β, β_c)
                C = PR._probe_unit_responses!(sys)
                u = C \ [500.0, -200.0, -3000.0]
                z = sys.Z * u
                v = PR._probe_nodal_velocity(sys, z)
                λ = z[(sys.nf + sys.np + 1):end]
                f = PR._probe_nodal_forces(sys, v, λ, u)
                sens = PR._ProbeSensitivity(sys, model)
                PR._gather_viscous!(sens, sys)
                for j in 1:3          # carried sensitivities, so the geometric terms act
                    sens.dX[j] .= 1e-3 .* sin.(reshape(1:length(v), size(v)) .* j)
                    sens.dxp[:, j] = [0.1, -0.2, 0.3] .* j
                end
                p = z[(sys.nf + 1):(sys.nf + sys.np)]
                PR._probe_shape_products!(sens, sys, model, cache, v, p, η, β)
                d = [PR._probe_step_derivative(sys, sens, model, cache, probe, j, x_p, z, v, λ, f, u, C,
                                               [1, 2, 3], β_c, true) for j in 1:3]
                return sys.lu, C, d
            end
            lp, Cp, dp = one_step(false)
            lu, Cu, du = one_step(true)
            @test lu isa PR._Umfpack
            @test rel(Cu, Cp) <= 1e-12
            for j in 1:3, k in (1, 2, 4)               # du_p, da, dM
                @test rel(du[j][k], dp[j][k]) <= 1e-10
            end
        end

        @testset "Tet P2/P1 mesh (Gmsh)" begin
            sim_time = 0.2
            nsteps = round(Int, sim_time / dt)
            tet(cparam, control) = def_problem(Cylinder(r, h), 6, η, :Tet, 2, 3, :Tet, 1, 1, :Tet, 2, β,
                                               cparam, control, "constant", sim_time, dt; GMESH_MESH=true,
                                               β_top=[50.0])
            shear = vcat(fill(-1.0, 1, nsteps), fill(2000.0, 1, nsteps), fill(-1000.0, 1, nsteps))
            model, scene = tet(shear, ["velocity", "force", "force"])
            @test model.mesh_u.volume_element_shape == :Tet
            conditions = Conditions(camera_matrix=get_camera_matrix(), obj_pose=[150.0, 0.0, 20.0],
                                    viewing_angles=[0.0])
            out = simulate(model, scene, conditions)
            res = simulate_probe(model, scene, FlatProbe(); sensitivities=true)
            for k in 2:(nsteps + 1)
                @test rel(res.pos3D[k], out[4][k]) <= 1e-9
                @test rel(res.sensitivity.pos3D[k], out[7][k]) <= 1e-7
            end
            # a sphere: β_c sensitivity against whole-run central differences
            x_p = [1.0, 0.5, h + 48.0]
            push = vcat(fill(-3000.0, 1, nsteps), fill(500.0, 1, nsteps), fill(-200.0, 1, nsteps))
            model, scene = tet(push, "force")
            faces = indent_mesh!(model, probe, x_p)
            @test minimum(first(PR.mesh_quality(model, PR.StokesBasisCache(model)))) > 0.2
            S = simulate_probe(model, scene, probe; x_p=x_p, faces=faces, sensitivities=true).sensitivity
            ε = 1e-5 * 50.0
            scene.β_top = [50.0 + ε]; rp = simulate_probe(model, scene, probe; x_p=x_p, faces=faces)
            scene.β_top = [50.0 - ε]; rm = simulate_probe(model, scene, probe; x_p=x_p, faces=faces)
            @test rel(S.pos3D[end][:, :, 2], (rp.pos3D[end] - rm.pos3D[end]) / 2ε) <= 1e-5
            @test rel(S.moment[:, 2, :], (rp.moment - rm.moment) / 2ε) <= 1e-5
        end

        @testset "mesh convergence of C (sphere covering the top face)" begin
            # R 50, 8 mm deep: the footprint (r 27) covers the top, so every mesh has the same contact
            # region. (A footprint inside the top face is resolved only to whole faces: the contact area,
            # and C with it, jumps with the mesh.)
            x_p = [0.0, 0.0, h + 42.0]
            Cs = map((4, 6, 8)) do ne
                model, scene = def_problem(Cylinder(r, h), ne, η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, β,
                                           fill(-1.0, 1), "force", "constant", 0.1, 0.1; GMESH_MESH=false,
                                           β_top=[β_c])
                faces = indent_mesh!(model, probe, x_p)
                reset_model!(model)
                sys = PR._probe_system(model, scene, faces)
                PR._assemble_probe_system!(sys, model, PR.StokesBasisCache(model), probe, x_p, η, β, β_c)
                C = PR._probe_unit_responses!(sys)
                # the cap's area, 2πR(R - √(R² - r²)), to third order in h (4.7e-4 at ne 4)
                @test sum(sys.m) ≈ 2π * 50 * (50 - sqrt(50^2 - r^2)) rtol = 6e-4 * (4 / ne)^3
                C
            end
            # decreasing towards the limit (first order: the rim is a singular point), within 0.2 % at ne 6
            @test Cs[1][3, 3] > Cs[2][3, 3] > Cs[3][3, 3]
            @test Cs[1][1, 1] > Cs[2][1, 1] > Cs[3][1, 1]
            @test abs(Cs[2][3, 3] / Cs[3][3, 3] - 1) < 1e-3
        end
    end

    @testset "immersed sphere: drag against the exact solution" begin
        # A slip sphere (radius a, the probe) translating inside a fixed no-slip sphere (radius b), Stokes
        # flow. Exact: ψ = sin²θ f(r), f = A r⁴ + B r² + C r + D/r (U = 1 along the axis), drag = -8πηC;
        # Navier slip on the sphere: η(6Aa + 6D/a⁴) = β_c(f'(a)/a + U). Basset's formula is its b → ∞ limit.
        function shell_drag(η, β_c, a, b)
            M = [b^4 b^2 b 1/b;
                 4b^3 2b 1 -1/b^2;
                 a^4 a^2 a 1/a;
                 (6η * a - 4β_c * a^2) (-2β_c) (-β_c / a) (6η / a^4 + β_c / a^3)]
            return -8π * η * (M \ [0.0, 0.0, -a^2 / 2, β_c])[3]
        end
        a, b, η_s = 5.0, 25.0, 100.0
        λ = a / b
        @test shell_drag(η_s, 1e12, a, b) ≈                   # no slip: Haberman's wall correction
              6π * η_s * a * (1 - λ^5) / (1 - 9λ / 4 + 5λ^3 / 2 - 9λ^5 / 4 + λ^6) rtol = 1e-9
        ℓ = 2.0                                                # Basset, to O(a/b) = 5e-6
        @test shell_drag(η_s, η_s / ℓ, a, 1e6) ≈ 6π * η_s * a * (1 + 2ℓ / a) / (1 + 3ℓ / a) rtol = 2e-5

        # Tet P2/P1 (curved P2 faces on both spheres), graded from h_in at the probe to 5 h_in at the wall;
        # the outer sphere's velocities fixed, every face of the inner one in contact
        function shell(h_in, dir)
            X, IEN, faces, nN, sets, ne = PR._get_mesh_data(joinpath(dir, "shell_$(h_in).msh");
                params=Dict{String,Any}("a" => a, "b" => b, "h_in" => h_in, "h_out" => 5h_in),
                template_path=joinpath(@__DIR__, "data", "probe", "sphere_shell.geo"), mesh_order=2,
                mesh_dim=3, body_group="Volume", body_dim=3, face_groups=["Top", "Bottom"],
                node_set_groups=["Top", "Bottom"])
            inner, outer = sets
            mesh(ndof) = PR.MeshgridCylinder(r=b, h=2b, NodeList=copy(X), IEN=IEN, IEN_top=faces[1],
                IEN_bottom=faces[2], IEN_sides=faces[2], ID=PR._dof_ids(ndof, nN), volume_element_shape=:Tet,
                basis_order=2, nNodes=nN, ne=ne, top_nodes=inner, bottom_nodes=outer, side_nodes=outer)
            corners = sort(unique(vec(IEN[1:4, :])))
            index = zeros(Int, nN)
            index[corners] = eachindex(corners)
            mesh_p = PR.MeshgridCylinder(r=b, h=2b, NodeList=X[:, corners], IEN=index[IEN[1:4, :]],
                IEN_top=index[faces[1][1:3, :]], IEN_bottom=index[faces[2][1:3, :]],
                IEN_sides=index[faces[2][1:3, :]], ID=PR._dof_ids(1, length(corners)),
                volume_element_shape=:Tet, basis_order=1, nNodes=length(corners), ne=ne)
            model = Stokes(ndim=3, mesh_x=mesh(1), mesh_u=mesh(3), nDof_u=3, mesh_p=mesh_p, nDof_p=1, η=[η_s])
            free = trues(3nN)
            free[vec([3(k - 1) + i for i in 1:3, k in outer])] .= false
            return model, sparse(1.0I, 3nN, 3nN)[:, free], size(faces[1], 2)
        end
        dir = mktempdir()
        errors = map((2.0, 1.4)) do h_in
            model, C_uc, nfaces = shell(h_in, dir)
            q0 = spzeros(size(C_uc, 1), 1)
            map((0.0, 0.1a, a, Inf)) do ℓ                      # slip length η/β_c; 0 = no slip
                β_c = ℓ == 0 ? 1e7 : η_s / ℓ
                scene = SqueezeFlow([1.0], [q0, q0, q0], C_uc, "velocity", dt, dt, "constant",
                                    reshape([-1.0, 0.0, 0.0], 3, 1), [β_c])
                sys = PR._probe_system(model, scene, collect(1:nfaces))
                PR._assemble_probe_system!(sys, model, PR.StokesBasisCache(model), SphereProbe(a), zeros(3),
                                           η_s, 1.0, β_c)
                C = PR._probe_unit_responses!(sys)
                exact = shell_drag(η_s, β_c, a, b)
                @test maximum(abs.(C - Diagonal(C))) < 1e-3 * exact      # isotropic
                maximum(abs.(diag(C) ./ exact .- 1))
            end
        end
        # 0.6–1.4 % at h_in 2 (2.5 elements per radius), 0.16–0.39 % at 1.4: order ~3.6 in the element size
        @test all(errors[1] .< 2.5e-2)
        @test all(errors[2] .< 6e-3)
        @test all(errors[2] .< errors[1] ./ 2.5)
    end

    @testset "fits with a probe (scene.probe)" begin
        # Noise-free synthetic fits on 3D side nodes: the forward model is simulate_probe with its
        # sensitivities. The truth runs 6 steps in one go; the windows run 3 + 3.
        probe, x_p = SphereProbe(50.0), [1.0, 0.5, h + 47.0]
        cp = vcat(fill(-5000.0, 1, 6), [fill(800.0, 1, 3) fill(-600.0, 1, 3)], fill(-300.0, 1, 6))
        function scenario(θ, cpw; shape=probe)
            model, scene = def_problem(Cylinder(r, h), 4, θ[1], :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, θ[end], cpw,
                                       "force", "constant", dt * size(cpw, 2), dt; GMESH_MESH=false,
                                       β_top=length(θ) == 3 ? [θ[2]] : Float64[])
            shape isa FlatProbe && return model, scene
            scene.probe = ProbeContact(shape; x_p=x_p, faces=indent_mesh!(model, shape, x_p))
            return model, scene
        end
        observe(model, gt) = Vector{AbstractArray}([x[:, model.mesh_u.side_nodes] for x in gt.pos3D])
        size_of(gt) = norm(gt.pos3D[end] - gt.pos3D[1])

        θ3 = [100.0, 50.0, 150.0]
        model, scene = scenario(θ3, cp)
        gt = simulate_probe(model, scene, probe; x_p=x_p, faces=scene.probe.faces)
        obs = observe(model, gt)

        # window 1: three parameters, committed mesh and probe = the truth at step 3
        model, scene = scenario([70.0, 80.0, 110.0], cp[:, 1:3])
        θ = [70.0, 80.0, 110.0]
        estimate_window(model, scene, Conditions(), obs[1:4], θ; method=:lm)
        @test θ ≈ θ3 rtol = 1e-6
        @test norm(model.mesh_x.NodeList - gt.pos3D[4]) < 1e-9 * size_of(gt)
        @test scene.probe.x_p ≈ gt.probe_position[:, 4] atol = 1e-9
        # window 2 predicted with window 1's estimate, then estimated from another start
        scene.cParam = cp[:, 4:6]
        pw = predict_window(model, scene, Conditions(), θ)
        @test maximum(norm.(pw.pos3D .- gt.pos3D[4:7])) < 1e-9 * size_of(gt)
        @test pw.force ≈ gt.force[:, 4:6] rtol = 1e-9
        @test pw.sensitivity.θ == (:η, :β_c, :β_b)
        θ = [80.0, 60.0, 130.0]
        estimate_window(model, scene, Conditions(), obs[4:7], θ; method=:lm)
        @test θ ≈ θ3 rtol = 1e-6
        @test norm(model.mesh_x.NodeList - gt.pos3D[7]) < 1e-9 * size_of(gt)

        # two parameters (slips tied), Gauss-Newton, and 2D camera contours
        model, scene = scenario([100.0, 100.0], cp[:, 1:3])
        gt2 = simulate_probe(model, scene, probe; x_p=x_p, faces=scene.probe.faces)
        model, scene = scenario([70.0, 130.0], cp[:, 1:3])
        st = fit_model(model, scene, Conditions(), observe(model, gt2), [70.0, 130.0]; method=:gn)
        @test st["θ"] ≈ [100.0, 100.0] rtol = 1e-6
        cam = Conditions(camera_matrix=get_camera_matrix(), obj_pose=[150.0, 0.0, 20.0], viewing_angles=[0.0])
        model, scene = scenario(θ3, cp[:, 1:3])
        contours = project_contours(model, gt.pos3D[1:4], cam)[1]
        model, scene = scenario([70.0, 80.0, 110.0], cp[:, 1:3])
        st = fit_model(model, scene, cam, contours, [70.0, 80.0, 110.0]; method=:lm)
        @test st["θ"] ≈ θ3 rtol = 1e-6

        # a flat probe fits as the top plate does: the same iterates
        stats = map((false, true)) do flat
            model, scene = scenario([70.0, 80.0, 110.0], cp[:, 1:3]; shape=FlatProbe())
            flat && (scene.probe = ProbeContact(FlatProbe()))
            fit_model(model, scene, Conditions(), obs[1:4], [70.0, 80.0, 110.0]; method=:gn)
        end
        @test stats[2]["cost_list"][1:3] ≈ stats[1]["cost_list"][1:3] rtol = 1e-6
        @test stats[2]["θ"] ≈ stats[1]["θ"] rtol = 1e-7
    end

    @testset "shear near no-slip (β 1e8): solves to round-off" begin
        # entries β·area next to η·h: the residual of the refinement stalls near 1e-9 ‖b‖ (the
        # loop stopped there after 5 rounds without a word); the backward error is at round-off
        U = map((1e7, 1e8)) do βv
            m, s = def_problem(Cylinder(r, h), 6, η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, βv,
                               repeat([-9518.61, 3000.0, 0.0], 1, 2), "force", "constant", 2dt, dt;
                               GMESH_MESH=false, β_top=[βv])
            res = simulate_probe(m, s, FlatProbe(); sensitivities=true)
            @test all(isfinite, res.sensitivity.pos3D[end])
            res.probe_velocity[:, end]
        end
        @test norm(U[2] - U[1]) <= 1e-5 * norm(U[1])           # slip length η/β → 0: no-slip limit
    end

    @testset "input checks" begin
        model, scene = problem(fill(-1000.0, 2), "force", 0.2)
        @test_throws ArgumentError simulate_probe(model, scene, SphereProbe(10.0))           # no x_p
        @test_throws ArgumentError simulate_probe(model, scene, SphereProbe(10.0); x_p=[0.0, 0.0, 100.0])
    end
end
