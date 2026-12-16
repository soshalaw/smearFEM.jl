using smearFEM
using Test
using LinearAlgebra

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
                @test sort(res.contact_nodes) == sort(cn)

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

    @testset "input checks" begin
        model, scene = problem(fill(-1000.0, 2), "force", 0.2)
        @test_throws ArgumentError simulate_probe(model, scene, SphereProbe(10.0))           # no x_p
        @test_throws ArgumentError simulate_probe(model, scene, SphereProbe(10.0); x_p=[0.0, 0.0, 100.0])
    end
end
