# volume_correspondences: the volume update's constraints from the gated matching on φ_s.

using smearFEM, LinearAlgebra, Test
include("field_helpers.jl")

@testset "volume_correspondences" begin
    gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
    λ, μ = lame_parameters(1.0, 0.3)
    cylinder() = meshgrid_cylinder(25.0, 40.0; element_shape=:Hex, basis_order=2, ne=3)
    side_of(X) = findall(hypot.(X[1, :], X[2, :]) .> 25.0 - 1e-6)
    field_r(R; hidden=(x, y, z) -> false) =
        test_field((x, y, z) -> hypot(x, y) - R, (-30.0, -30.0, -3.0), (30.0, 30.0, 43.0), 0.5; hidden)

    @testset "a cylinder 0.5 mm inside the measured surface" begin
        mdl = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
        X = copy(mdl.mesh.NodeList)
        side = side_of(X)
        nodes, normals, d = volume_correspondences(mdl, side, field_r(25.5); gate)
        # every side node off the rims is kept (at the rims the FE normal leans 45°)
        @test issubset(side[1e-6 .< X[3, side] .< 40.0 - 1e-6], nodes) && issubset(nodes, side)
        @test size(normals) == (3, length(nodes)) && length(d) == length(nodes)
        @test maximum(abs.(d .- 0.5)) < 0.01
        radial = vcat(X[1:2, nodes] ./ hypot.(X[1, nodes], X[2, nodes])', zeros(1, length(nodes)))
        @test minimum(vec(sum(normals .* radial; dims=1))) > cosd(1.0)
        # the constraints go straight into the volume update
        u = volume_update!(mdl, nodes, normals, d; β_table=1e-3)
        @test maximum(abs.(vec(sum(u[:, nodes] .* normals; dims=1)) .- d)) < 1e-10
    end

    @testset "d is the distance along the normal: tangential offsets drop out" begin
        # crossings of the plane z = 40.3 sit on a 0.7 mm grid that misses the nodes' x and y
        mesh = meshgrid_cuboid(20.0, 30.0, 40.0; element_shape=:Hex, basis_order=2, ne=3)
        mdl = LinearElasticity(mesh=mesh, λ=λ, μ=μ)
        X = mesh.NodeList
        lo, hi = minimum(X; dims=2), maximum(X; dims=2)
        top = findall(i -> X[3, i] > hi[3] - 1e-9 && all(lo[1:2] .+ 1e-6 .< X[1:2, i] .< hi[1:2] .- 1e-6),
                      axes(X, 2))
        plane = test_field((x, y, z) -> z - (hi[3] + 0.3), (lo[1] - 0.33, lo[2] - 0.33, hi[3] - 2.0),
                           (hi[1] + 1.0, hi[2] + 1.0, hi[3] + 2.0), 0.7)
        nodes, normals, d = volume_correspondences(mdl, top, plane; gate)
        @test sort(nodes) == sort(top)
        @test all(abs.(d .- 0.3) .< 1e-12)
        @test all(c -> c ≈ [0.0, 0.0, 1.0], eachcol(normals))
    end

    @testset "hidden surface leaves its nodes free" begin
        mdl = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
        X = mdl.mesh.NodeList
        side = side_of(X)
        nodes, _, _ = volume_correspondences(mdl, side, field_r(25.5; hidden=(x, y, z) -> y > 10.0); gate)
        @test all(X[2, nodes] .< 10.0 + 2.5)          # no crossing within half a patch
        @test any(X[2, side] .> 12.5) && !isempty(nodes)
    end

    @testset "normals facing the other way: no constraints, no error" begin
        mdl = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
        f = field_r(25.5)
        nodes, normals, d = volume_correspondences(mdl, side_of(mdl.mesh.NodeList), (; phi=-f.phi, grid=f.grid);
                                                   gate)
        @test isempty(nodes) && size(normals) == (3, 0) && isempty(d)
    end
end
