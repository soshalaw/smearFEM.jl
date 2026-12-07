# Node normals for matching nodes to the measured surface (src/optimization/node_normals.jl): each node's
# normal is the sum of the cross products of the boundary faces around it (owner, 2026-12-02). Before, ∂V/∂x
# was used, which vanishes at P2 corner nodes on flat faces, so those got arbitrary normals.

using smearFEM, LinearAlgebra, Random, Test
include("field_helpers.jl")

const R_CYL, H_CYL = 25.0, 40.0

cylinder_mesh(shape, order) = shape == :Hex ?
    meshgrid_cylinder(R_CYL, H_CYL; element_shape=:Hex, basis_order=order, ne=8) :
    meshgrid_cylinder(R_CYL, H_CYL; mesh_type=:unstructured, element_shape=:Tet, basis_order=order,
                      elem_size=10.0, mesh_path=joinpath(pkgdir(smearFEM), "mesh_files"))

# Nodes on the cylinder's top, bottom or side. Mid-nodes on straight edges lie up to ~0.1 mm inside r.
on_top(X) = X[3, :] .> H_CYL - 1e-3
on_bottom(X) = X[3, :] .< 1e-3
on_side(X) = hypot.(X[1, :], X[2, :]) .> R_CYL - 0.25
boundary_nodes(X) = findall(on_top(X) .| on_bottom(X) .| on_side(X))

# The boundary nodes more than `d` from a rim, and their true outward normals (columns).
function off_rim(X, d)
    ρ = hypot.(X[1, :], X[2, :])
    top, bottom, side = on_top(X), on_bottom(X), on_side(X)
    nodes = filter(boundary_nodes(X)) do a
        (top[a] || bottom[a]) ? ρ[a] < R_CYL - d : d < X[3, a] < H_CYL - d
    end
    truth = reduce(hcat, [top[a] ? [0.0, 0.0, 1.0] : bottom[a] ? [0.0, 0.0, -1.0] :
                          [X[1, a] / ρ[a], X[2, a] / ρ[a], 0.0] for a in nodes])
    return nodes, truth
end

# One element: the longest distance between two corners of any element.
function element_length(mesh)
    X, corners = mesh.NodeList, mesh.volume_element_shape == :Hex ? (1:8) : (1:4)
    return maximum(norm(X[:, mesh.IEN[i, e]] - X[:, mesh.IEN[j, e]]) for e in axes(mesh.IEN, 2)
                   for i in corners, j in corners)
end

# `nodes` moved by up to δ in random directions (seeded).
function perturbed(X, nodes, δ; rng=MersenneTwister(1))
    Y = copy(X)
    for a in nodes
        v = randn(rng, 3)
        Y[:, a] .+= δ * rand(rng) .* v ./ norm(v)
    end
    return Y
end

angle_deg(a, b) = acosd(clamp(dot(a, b) / (norm(a) * norm(b)), -1.0, 1.0))
worst_angle(n̂, truth) = maximum(angle_deg(n̂[:, k], truth[:, k]) for k in axes(truth, 2))

@testset "node normals" begin
    @testset "every node off the rims within 5° of the true normal, boundary moved by up to 0.05 mm" begin
        for (shape, order) in ((:Tet, 1), (:Tet, 2), (:Hex, 1), (:Hex, 2))
            mesh = cylinder_mesh(shape, order)
            X0 = mesh.NodeList
            X = perturbed(X0, boundary_nodes(X0), 0.05)
            nodes, truth = off_rim(X0, element_length(mesh))
            worst = worst_angle(smearFEM._boundary_normals(mesh, X, nodes), truth)
            @info "node normals: $shape P$order, $(length(nodes)) nodes, worst $(round(worst, digits=2))°"
            @test worst < 5.0
        end
    end

    @testset "a mirrored mesh (elements inside out): the normals still point out" begin
        mesh = cylinder_mesh(:Tet, 2)
        X = copy(mesh.NodeList)
        X[1, :] .*= -1
        nodes, truth = off_rim(X, element_length(mesh))
        @test worst_angle(smearFEM._boundary_normals(mesh, X, nodes), truth) < 5.0
    end

    @testset "the fill on the mesh's own surface moves no node more than one voxel" begin
        gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
        λ, μ = lame_parameters(1.0, 0.3)
        Δ = 0.5
        own = test_field((x, y, z) -> max(hypot(x, y) - R_CYL, z - H_CYL), (-30.0, -30.0, -3.0),
                         (30.0, 30.0, 43.0), Δ)
        mesh = cylinder_mesh(:Tet, 2)
        mesh.NodeList = perturbed(mesh.NodeList, boundary_nodes(mesh.NodeList), 0.05)
        X = mesh.NodeList
        free = findall(on_top(X) .| on_side(X))
        match = NormalSearchCost(; reach=10.0, max_angle_deg=5.0)
        r = volume_update!(LinearElasticity(mesh=mesh, λ=λ, μ=μ), own; gate, match, nodes=free)
        moved = maximum(norm.(eachcol(r.u[:, free])))
        @info "fill on its own surface: largest move $(round(moved, digits=3)) mm"
        @test moved < Δ
    end
end
