# zero_crossings: the zero level of a perception field, as smearPerception's voxels.zero_crossings.

using smearFEM, LinearAlgebra, Test
include("field_helpers.jl")

@testset "zero_crossings" begin
    # φ varies along x only, between two voxel layers; 3 × 3 columns so y and z have neighbours.
    grid = PerceptionGrid([0.0, 0.0, 0.0], 1.0, [0, 0, 0], [2, 3, 3])
    slab(a, b) = cat(fill(a, 1, 3, 3), fill(b, 1, 3, 3); dims=1)

    @testset "linear interpolation along the edge, normal from the gradient" begin
        pts, nrm = zero_crossings(slab(-0.25, 0.75), grid)
        @test size(pts) == (3, 9) && size(nrm) == (3, 9)
        @test all(pts[1, :] .≈ 0.25)                       # t = φ₀/(φ₀ − φ₁)
        @test sort(collect(zip(pts[2, :], pts[3, :]))) == sort([(y, z) for y in 0.0:2.0 for z in 0.0:2.0])
        @test all(c -> c ≈ [1.0, 0.0, 0.0], eachcol(nrm))  # out of the material (φ < 0 inside)
    end

    @testset "no crossing on an edge with an undefined end" begin
        phi = slab(-0.25, 0.75)
        phi[2, 1, 1] = NaN
        pts, _ = zero_crossings(phi, grid)
        @test size(pts, 2) == 8
        @test !any(c -> c[2] == 0.0 && c[3] == 0.0, eachcol(pts))
    end

    @testset "no crossing without a sign change" begin
        pts, nrm = zero_crossings(slab(0.25, 0.75), grid)
        @test size(pts) == (3, 0) && size(nrm) == (3, 0)
    end

    @testset "normal is NaN where the gradient is undefined" begin
        # one voxel thick in y and z: no neighbours there, so no gradient along them
        pts, nrm = zero_crossings(reshape([-0.25, 0.75], 2, 1, 1), PerceptionGrid(zeros(3), 1.0, [0, 0, 0], [2, 1, 1]))
        @test size(pts, 2) == 1
        @test all(isnan, nrm)
    end

    @testset "grid placement: x0, voxel size and offset" begin
        g = PerceptionGrid([10.0, 20.0, 30.0], 0.5, [1, 0, 0], [2, 3, 3])   # voxel 0 at x = 9.5
        pts, _ = zero_crossings(slab(-0.25, 0.75), g)
        @test all(pts[1, :] .≈ 9.5 + 0.25 * 0.5)
        @test extrema(pts[2, :]) == (20.0, 21.0) && extrema(pts[3, :]) == (30.0, 31.0)
    end

    @testset "a truncated cylinder field: points on the surface, normals radial" begin
        R, δ = 25.0, 1.0
        f = test_field((x, y, z) -> hypot(x, y) - R, (-30.0, -30.0, -2.0), (30.0, 30.0, 10.0), δ)
        pts, nrm = zero_crossings(f.phi, f.grid)
        @test size(pts, 2) > 1000
        r = hypot.(pts[1, :], pts[2, :])
        @test maximum(abs.(r .- R)) < δ^2 / (2R)          # r is not linear along an edge
        radial = vcat(pts[1:2, :] ./ r', zeros(1, size(pts, 2)))
        @test minimum(vec(sum(nrm .* radial; dims=1))) > cosd(1.0)
    end

    @testset "a Float32 field, as PerceptionStep carries" begin
        p64, n64 = zero_crossings(slab(-0.25, 0.75), grid)
        p32, n32 = zero_crossings(Float32.(slab(-0.25, 0.75)), grid)
        @test p32 ≈ p64 && n32 ≈ n64
        @test eltype(p32) == Float64
    end
end
