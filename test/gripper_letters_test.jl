# The gripper-letters demo (experiments/stokes/gripper/): cube model, finger placement and pinches, outlines
# and the planner. The library side (RoundedBoxProbe, simulate_probes) is tested in probe_fingers_test.jl.
using smearFEM, Test, LinearAlgebra

include(joinpath(@__DIR__, "..", "experiments", "stokes", "gripper", "gripper.jl"))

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
end
