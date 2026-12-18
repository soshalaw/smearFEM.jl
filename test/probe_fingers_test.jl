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
end

# A structured Hex box (mirror-symmetric mesh) with velocity control on all rows, free side faces in the pool.
function _finger_box(n_steps; dt=0.5)
    model, scene = def_problem(Cuboid(40.0, 40.0, 40.0), 4, 100.0, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, 1.0,
                               zeros(3, n_steps), ["velocity", "velocity", "velocity"], "constant", n_steps * dt, dt;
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
end
