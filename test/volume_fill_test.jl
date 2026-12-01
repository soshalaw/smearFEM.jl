# The volume update with hole filling (spec claud_docs/specs/2026-12-01-occlusion-fill-design.md): visibility
# v from the patch test, diffusion of the displacement, probe push-out, interior solve.

using smearFEM, LinearAlgebra, Test
include("field_helpers.jl")

# n points spread evenly over a sphere (Fibonacci lattice) and their outward normals
function sphere_samples(centre, r; n=2000)
    k = 0:n-1
    z = 1 .- (2k .+ 1) ./ n
    a = π * (3 - sqrt(5)) .* k
    s = sqrt.(1 .- z .^ 2)
    normals = permutedims(hcat(s .* cos.(a), s .* sin.(a), z))
    return (; points=centre .+ r .* normals, normals)
end

@testset "volume fill" begin
    gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
    λ, μ = lame_parameters(1.0, 0.3)
    cylinder() = meshgrid_cylinder(25.0, 40.0; element_shape=:Hex, basis_order=2, ne=3)
    side_of(X) = findall(hypot.(X[1, :], X[2, :]) .> 25.0 - 1e-6)
    off_rims(X, nodes) = 1e-6 .< X[3, nodes] .< 40.0 - 1e-6
    field_r(R; μ=1.5, hidden=(x, y, z) -> false) =
        test_field((x, y, z) -> hypot(x, y) - R, (-40.0, -40.0, -3.0), (40.0, 40.0, 43.0), 0.5; μ, hidden)
    # the closed cylinder r 25, h 40 (exact near its faces, which is all the patch sees)
    field_closed(; hidden=(x, y, z) -> false) =
        test_field((x, y, z) -> max(hypot(x, y) - 25.0, z - 40.0), (-30.0, -30.0, -3.0), (30.0, 30.0, 43.0), 0.5;
                   hidden)
    function visibility(mesh, nodes, field; probe=nothing, contact=false, cap=10.0)
        X = mesh.NodeList
        return smearFEM._visibility(gate, X[:, nodes], smearFEM._boundary_normals(mesh, X, nodes), field, probe,
                                    contact, cap)
    end

    @testset "v and targets" begin
        @testset "matched nodes as volume_correspondences" begin
            mesh = cylinder()
            X, side = mesh.NodeList, side_of(mesh.NodeList)
            f = field_r(25.5)
            v, u_obs = visibility(mesh, side, f)
            nodes, normals, d = volume_correspondences(LinearElasticity(mesh=mesh, λ=λ, μ=μ), side, f; gate)
            @test sort(side[v .== 1]) == sort(nodes)
            k = indexin(nodes, side)
            @test maximum(abs.(u_obs[:, k] .- normals .* d')) < 1e-9
            @test all(iszero, u_obs[:, v .< 1])
            @test all(v[.!off_rims(X, side)] .== 0.5)   # rims: surface in the patch, normals 45° off
        end

        @testset "hidden surface: no information, v = 0" begin
            mesh = cylinder()
            X, side = mesh.NodeList, side_of(mesh.NodeList)
            v, u_obs = visibility(mesh, side, field_r(25.5; hidden=(x, y, z) -> y > 10.0))
            far = X[2, side] .> 10.0 + 2.5 + 0.5        # no seen crossing within half a patch
            @test any(far) && all(v[far] .== 0) && all(iszero, u_obs[:, far])
            seen = (X[2, side] .< 5.0) .& off_rims(X, side)
            @test any(seen) && all(v[seen] .== 1)
        end

        @testset "prediction farther off than the patch: the patch grows" begin
            mesh = cylinder()
            X, side = mesh.NodeList, side_of(mesh.NodeList)
            f = field_r(31.0; μ=10.0)
            v, u_obs = visibility(mesh, side, f; cap=10.0)
            on = off_rims(X, side)
            @test all(v[on] .== 1)
            radial = X[1:2, side[on]] ./ hypot.(X[1, side[on]], X[2, side[on]])'
            @test maximum(abs.(vec(sum(u_obs[1:2, on] .* radial; dims=1)) .- 6.0)) < 0.05
            v0, _ = visibility(mesh, side, f; cap=0.0)
            @test all(v0 .== 0)
        end

        @testset "no growth where nothing was measured" begin
            mesh = cylinder()
            X, side = mesh.NodeList, side_of(mesh.NodeList)
            v, _ = visibility(mesh, side, field_r(31.0; μ=10.0, hidden=(x, y, z) -> y > 10.0); cap=10.0)
            @test all(v[X[2, side] .> 10.0] .== 0)
            seen = (X[2, side] .< 0.0) .& off_rims(X, side)
            @test all(v[seen] .== 1)
        end

        @testset "the probe is an observed surface while in contact" begin
            mesh = cylinder()
            X = mesh.NodeList
            top = findall(X[3, :] .> 40.0 - 1e-6)
            f = field_closed(; hidden=(x, y, z) -> hypot(x, y) < 12.0)
            probe = sphere_samples([0.0, 0.0, 56.0], 15.0)          # 1 mm above the top
            centre = findfirst(k -> norm(X[1:2, top[k]]) < 1e-9, eachindex(top))
            v, u_obs = visibility(mesh, top, f; probe, contact=true)
            @test v[centre] == 1
            @test norm(u_obs[:, centre] - [0.0, 0.0, 1.0]) < 0.05
            v_off, u_off = visibility(mesh, top, f; probe, contact=false)
            @test v_off[centre] == 0
            # cameras lead: a node matched to the field keeps its camera target
            # (top nodes of this mesh sit at radii 0, 8.3, 16.7 and 25 mm)
            ring = findall(k -> 15.0 < norm(X[1:2, top[k]]) < 20.0, eachindex(top))
            @test !isempty(ring) && all(v_off[ring] .== 1) && v[ring] == v_off[ring] && u_obs[:, ring] == u_off[:, ring]
        end

        @testset "an empty field: every node v = 0, no error" begin
            mesh = cylinder()
            f = field_r(25.5; hidden=(x, y, z) -> true)
            v, u_obs = visibility(mesh, side_of(mesh.NodeList), f)
            @test all(v .== 0) && all(iszero, u_obs)
        end
    end
end
