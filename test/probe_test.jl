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

    @testset "input checks" begin
        model, scene = problem(fill(-1000.0, 2), "force", 0.2)
        @test_throws ArgumentError simulate_probe(model, scene, SphereProbe(10.0))           # no x_p
        @test_throws ArgumentError simulate_probe(model, scene, SphereProbe(10.0); x_p=[0.0, 0.0, 100.0])
    end
end
