# Two-finger gripper on the level-set probe solver: the rounded-cuboid finger probe, several probes in one
# solve (claud_docs/specs/2026-12-18-gripper-letters-design.md).
using smearFEM
using Test
using LinearAlgebra

const PR = smearFEM

function fd_gradient(f, y; h=1e-6)
    return [(f(y .+ h .* (1:3 .== i)) - f(y .- h .* (1:3 .== i))) / 2h for i in 1:3]
end
function fd_jacobian(f, y; h=1e-6)
    return reduce(hcat, [(f(y .+ h .* (1:3 .== i)) .- f(y .- h .* (1:3 .== i))) ./ 2h for i in 1:3])
end

@testset "probe fingers" begin
    @testset "rounded box finger" begin
        f = RoundedBoxProbe([2.5, 5.0, 32.5], 2.0; yaw=deg2rad(30))
        pts = [f.R * p for p in ([3.0, 0.0, 0.0], [3.0, 4.5, 0.0], [3.1, 5.5, 33.0], [0.2, 0.1, 0.0],
                                 [-2.0, 4.0, 30.0])]
        for y in pts
            g = probe_gradient(f, y)
            @test norm(g) ≈ 1 atol=1e-12
            @test g ≈ fd_gradient(y -> probe_level_set(f, y), y) atol=1e-6
            @test probe_hessian(f, y) ≈ fd_jacobian(y -> probe_gradient(f, y), y) atol=1e-5
            z, J = PR._closest_point(f, y)
            @test abs(probe_level_set(f, z)) <= 1e-12
            @test J ≈ fd_jacobian(y -> PR._closest_point(f, y)[1], y) atol=1e-5
        end
        @test probe_level_set(f, f.R * [3.0, 0.0, 0.0]) ≈ 0.5                        # face
        @test probe_level_set(f, f.R * [3.5, 6.0, 0.0]) ≈ 3sqrt(2) - 2 atol=1e-12     # edge: q = (3, 3, ·)
        @test probe_level_set(f, [0.0, 0.0, 0.0]) ≈ -2.5                             # centre: nearest face
        @test probe_normal(f, f.R * [3.0, 0.0, 0.0]) ≈ -(f.R * [1.0, 0.0, 0.0])      # into the material side
        @test PR._probe_size(f) == 32.5
        @test_throws ArgumentError RoundedBoxProbe([2.0, 5.0, 30.0], 2.5)
        @test RoundedBoxProbe([2.5, 5.0, 30.0], 2.5).radius == 2.5                   # fully rounded side
    end
    @testset "far-node skip never skips a node inside or near" begin
        X = zeros(3, 1)
        x_p = [1.0, -2.0, 3.0]
        for p in (RoundedBoxProbe([2.5, 5.0, 32.5], 2.0; yaw=deg2rad(30)), SphereProbe(12.5))
            nfar = nbad = 0
            for _ in 1:20000
                X[:, 1] .= x_p .+ 90 .* (rand(3) .- 0.5)
                far = PR._far_from_probe(p, X, 1, x_p, 0.01)
                nfar += far
                nbad += far && PR._probe_distance(p, X, 1, x_p) <= 0.01
            end
            @test nbad == 0
            @test nfar > 10000
        end
        for p in (FlatProbe(), EllipsoidProbe(30.0, 15.0, 15.0))   # no distance bound: never skipped
            X[:, 1] .= [0.0, 0.0, 1e6]
            @test !PR._far_from_probe(p, X, 1, x_p, 0.01)
        end
    end
end

# A structured Hex box (mirror-symmetric mesh) with velocity control on all rows, free side faces in the pool.
function _finger_box(n_steps; dt=0.5)
    model, scene = def_problem(Cuboid(40.0, 40.0, 40.0), 4, 100.0, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, 1.0,
                               zeros(3, n_steps), ["velocity", "velocity", "velocity"], "constant",
                               n_steps * dt, dt;
                               GMESH_MESH=false, β_top=[100.0])
    return model, scene
end

@testset "probe system with two probes" begin
    model, scene = _finger_box(4)
    _, _, node_dofs = PR._probe_dofs(model, scene)
    cands = PR._contact_candidates(model, node_dofs)
    sys = PR._probe_system(model, scene, cands, falses(length(cands)); nprobe=2)
    @test sys.nprobe == 2
    @test size(sys.G, 2) == 6
    @test size(sys.ESE) == (6, 6)
    @test size(sys.Z, 2) == 6
    @test all(==(0), sys.owner)
    # with table contact every table node that slides (x, y free) is a candidate, not only the rim: a finger
    # reaching below the table overruns the first row of table nodes once it closes more than one element
    tab = PR._contact_candidates(model, node_dofs; table=true)
    sliding = [k for k in unique(vec(model.mesh_u.IEN_bottom))
               if node_dofs[1, k] != 0 && node_dofs[2, k] != 0]
    @test !isempty(setdiff(sliding, cands))
    @test issubset(sliding, tab) && issubset(cands, tab)
    @test sort(tab) == sort(union(cands, sliding))
end

# Two fingers touching the box's x faces, closing at 1 mm/s along x.
function _pinch_setup(n_steps)
    model, scene = _finger_box(n_steps)
    X = model.mesh_x.NodeList
    xc, yc = (minimum(X[1, :]) + maximum(X[1, :])) / 2, (minimum(X[2, :]) + maximum(X[2, :])) / 2
    half = (maximum(X[1, :]) - minimum(X[1, :])) / 2
    f = RoundedBoxProbe([2.5, 5.0, 32.5], 2.0)
    xps = [[xc - half - 2.5, yc, 27.5], [xc + half + 2.5, yc, 27.5]]
    u = [repeat([1.0, 0.0, 0.0], 1, n_steps), repeat([-1.0, 0.0, 0.0], 1, n_steps)]
    return model, scene, [f, f], xps, u, xc
end

@testset "simulate_probes" begin
    @testset "one probe = simulate_probe under velocity control" begin
        include(joinpath(@__DIR__, "..", "experiments", "stokes", "probe_meshes.jl"))
        _, probe, R = _probe("sphere_R25")
        model, scene, x_p, _ = setup(:cyl_tet, probe, R, 3, _force("z"))
        scene.control = ["velocity", "velocity", "velocity"]
        scene.cParam = repeat([-1.0, 0.2, -0.1], 1, 3)                 # rows z, x, y
        r1 = simulate_probe(model, scene, probe; x_p)
        r2 = simulate_probes(model, scene, [probe], [x_p]; probe_velocity=[repeat([0.2, -0.1, -1.0], 1, 3)],
                             table_contact=false)
        @test r2.steps_done == 3 && !r2.folded && !r2.stopped
        @test maximum(abs, r2.pos3D[end] - r1.pos3D[end]) <= 1e-10 * 40
        @test maximum(abs, r2.force[:, 1, :] - r1.force) <= 1e-9 * maximum(abs, r1.force)
        @test r2.probe_position[:, 1, end] ≈ r1.probe_position[:, end]
        @test r2.contact_history[end][1] == r1.contact_history[end]
    end

    @testset "centred pinch on a symmetric box" begin
        model, scene, probes, xps, u, xc = _pinch_setup(4)
        r = simulate_probes(model, scene, probes, xps; probe_velocity=u)
        @test r.steps_done == 4
        @test r.force[1, 1, end] ≈ -r.force[1, 2, end] rtol=1e-6
        @test r.force[1, 1, end] > 0                                    # finger A pushes towards +x
        X0, X = r.pos3D[1], r.pos3D[end]
        mirror = [argmin(vec(sum(abs2, X0 .- [2xc - X0[1, k], X0[2, k], X0[3, k]], dims=1)))
                  for k in axes(X0, 2)]
        @test maximum(abs, X[1, :] .- (2xc .- X[1, mirror])) <= 1e-8
        @test maximum(abs, X[2:3, :] .- X[2:3, mirror]) <= 1e-8
        @test abs(r.volume[end] / r.volume[1] - 1) < 1e-3
        table = Set(vec(model.mesh_u.IEN_bottom))                     # bottom_nodes leaves out the rim
        rim = [k for k in vcat(r.contact_nodes...) if k in table]
        @test !isempty(rim) && all(X[3, rim] .== X0[3, rim])          # rim in contact stays on the table
        for (o, nodes) in enumerate(r.contact_nodes), k in nodes
            y = X[:, k] .- r.probe_position[:, o, end]
            @test abs(probe_level_set(probes[o], y)) <= 1e-9 * 32.5
        end
    end

    @testset "reuse_analysis: fewer symbolic analyses, same pinch" begin
        model, scene, probes, xps, u, _ = _pinch_setup(6)
        a = simulate_probes(model, scene, probes, xps; probe_velocity=u)
        grows = count(i -> length(vcat(a.contact_history[i + 1]...)) >
                           length(vcat(a.contact_history[i]...)), 1:(a.steps_done - 1))
        @test grows >= 1                                  # the contact set grew, so the default re-analysed
        @test a.analyses == 1 + grows
        b = simulate_probes(model, scene, probes, xps; probe_velocity=u, reuse_analysis=true)
        @test b.analyses < a.analyses       # 2 of 3 here: one join perturbs a pivot (re-analysed)
        @test b.steps_done == a.steps_done
        @test b.contact_nodes == a.contact_nodes
        @test maximum(abs, b.pos3D[end] .- a.pos3D[end]) <= 1e-9 * 40
        @test b.force ≈ a.force rtol=1e-9
    end

    @testset "table rim needs table contact" begin
        model, scene, probes, xps, u, _ = _pinch_setup(2)
        @test_throws ErrorException simulate_probes(model, scene, probes, xps; probe_velocity=u,
                                                    table_contact=false)
    end

    @testset "a node on two probes" begin
        model, scene, probes, xps, u, _ = _pinch_setup(2)
        @test_throws ErrorException simulate_probes(model, scene, probes, [xps[1], xps[1]]; probe_velocity=u)
    end

    @testset "stop on element quality" begin
        model, scene, probes, xps, u, _ = _pinch_setup(4)
        r = simulate_probes(model, scene, probes, xps; probe_velocity=u, stop_quality=0.999)
        @test r.stopped && !r.folded
        @test r.steps_done == 1 && length(r.pos3D) == 2
    end
end
