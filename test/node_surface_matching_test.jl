# The node-to-surface matching shared by the volume fill and NormalSearchCost (volume_fill.tex Part I):
# the nearest same-facing crossing along the node's normal, within the reach and the corridor's width.

using smearFEM, LinearAlgebra, Test

@testset "node-to-surface matching" begin
    # observed: a 1 mm grid of crossings on the plane z = 0, normals +z
    plane = reduce(hcat, [[x, y, 0.0] for x in 0.0:1.0:10.0 for y in 0.0:1.0:10.0])
    up(n) = repeat([0.0, 0.0, 1.0], 1, n)
    at_plane(x, y) = findfirst(c -> c[1] == x && c[2] == y, collect(eachcol(plane)))
    match(x, n, pts, nrm; reach=10.0, partial_patch=0.0) =
        smearFEM._match_along_normal(reshape(x, 3, 1), reshape(n, 3, 1), pts, nrm; reach, width=0.5,
                                     min_cos=cosd(5.0), partial_patch)
    node, ez = [5.3, 5.0, 2.0], [0.0, 0.0, 1.0]

    @testset "the crossing under the node, not a nearer one off the line" begin
        off_axis = [6.5, 5.0, 1.5]                  # 1.3 mm from the node, 1.2 mm off its normal line
        pts, nrm = hcat(plane, off_axis), up(size(plane, 2) + 1)
        m = match(node, ez, pts, nrm)
        @test m.matched == [at_plane(5.0, 5.0)] && m.v == [1.0]
    end

    @testset "a crossing facing the other way (the far side) is skipped" begin
        far_side = [5.3, 5.0, 1.0]                  # nearer along the normal, normal -z
        m = match(node, ez, hcat(plane, far_side), hcat(up(size(plane, 2)), -ez))
        @test m.matched == [at_plane(5.0, 5.0)]
    end

    @testset "beyond the reach: no match" begin
        m = match([5.3, 5.0, 11.0], ez, plane, up(size(plane, 2)))
        @test m.matched == [0] && m.v == [0.0]
        @test match([5.3, 5.0, 9.9], ez, plane, up(size(plane, 2))).v == [1.0]
    end

    @testset "normal off by more than the gate: in between, not matched" begin
        tilted = [sind(10.0), 0.0, cosd(10.0)]
        m = match(node, tilted, plane, up(size(plane, 2)))
        @test m.matched == [0] && m.v == [0.5]
        @test match(node, [sind(4.0), 0.0, cosd(4.0)], plane, up(size(plane, 2))).v == [1.0]
    end

    @testset "surface only in the partial patch: in between" begin
        side = reshape([6.5, 5.0, 2.0], 3, 1)       # off the line, inside a 4 mm cube round the node
        @test match(node, ez, side, reshape(ez, 3, 1); partial_patch=4.0).v == [0.5]
        @test match(node, ez, side, reshape(ez, 3, 1)).v == [0.0]
    end

    @testset "the fill's corridor search is this matching" begin
        xs = reduce(hcat, [[x, y, z] for x in 1.2:2.0:9.2 for y in 0.7:3.0:9.7
                                     for z in (-3.0, 0.4, 2.5, 12.0)])
        ns = reduce(hcat, [normalize([0.002 * k, -0.001 * k, 1.0]) for k in 1:size(xs, 2)])
        ns[:, 1:3:end] .*= -1                       # some nodes face away from the plane
        m = smearFEM._match_along_normal(xs, ns, plane, up(size(plane, 2)); reach=10.0, width=0.5,
                                         min_cos=cosd(5.0), partial_patch=4.0)
        v, u_obs = smearFEM._corridor_visibility(xs, ns, plane, up(size(plane, 2)), 0.5, 10.0, 4.0, cosd(5.0))
        @test v == m.v
        @test (m.matched .> 0) == (v .== 1)
        @test all(iszero, u_obs[:, m.matched .== 0])
        k = findall(>(0), m.matched)
        @test !isempty(k) && all(u_obs[3, k] .≈ -xs[3, k])   # onto the plane z = 0
    end
end
