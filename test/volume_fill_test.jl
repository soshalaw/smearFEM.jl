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
        test_field((x, y, z) -> max(hypot(x, y) - 25.0, z - 40.0), (-30.0, -30.0, -3.0), (30.0, 30.0, 43.0),
                   0.5; hidden)
    function visibility(mesh, nodes, field; probe=nothing, contact=false, cap=10.0)
        X = mesh.NodeList
        n̂ = smearFEM._boundary_normals(mesh, X, nodes)
        return smearFEM._visibility(gate, X[:, nodes], n̂, field, probe, contact, cap)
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
            # the ball patch grows the same way, by its radius
            ball = GatedClosestPointCost(; radius=5.0, max_angle_deg=5.0)
            n̂ = smearFEM._boundary_normals(mesh, X, side)
            vb, ub = smearFEM._visibility(ball, X[:, side], n̂, f, nothing, false, 10.0)
            @test all(vb[on] .== 1) && maximum(abs.(ub[:, on] - u_obs[:, on])) < 0.05
            @test all(smearFEM._visibility(ball, X[:, side], n̂, f, nothing, false, 5.9)[1] .== 0)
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
            @test !isempty(ring) && all(v_off[ring] .== 1)
            @test v[ring] == v_off[ring] && u_obs[:, ring] == u_off[:, ring]
        end

        @testset "an empty field: every node v = 0, no error" begin
            mesh = cylinder()
            f = field_r(25.5; hidden=(x, y, z) -> true)
            v, u_obs = visibility(mesh, side_of(mesh.NodeList), f)
            @test all(v .== 0) && all(iszero, u_obs)
        end
    end

    @testset "fill: diffusion and push-out" begin
        free_of(X) = findall((hypot.(X[1, :], X[2, :]) .> 25.0 - 1e-6) .| (X[3, :] .> 40.0 - 1e-6))
        function fill(mesh, nodes, field; probe=nothing, contact=false)
            X = mesh.NodeList
            v, u_obs = visibility(mesh, nodes, field; probe, contact)
            nbrs = smearFEM._surface_neighbours(mesh.IEN, nodes)
            u, v = smearFEM._fill(nbrs, v, u_obs, X[:, nodes], probe)
            return u, v, nbrs
        end

        @testset "seam: an in-between node is the mean of its neighbours" begin
            mesh = cylinder()
            nodes = free_of(mesh.NodeList)
            u, v, nbrs = fill(mesh, nodes, field_r(25.5; hidden=(x, y, z) -> y > 10.0))
            mid = findall(k -> 0 < v[k] < 1, eachindex(v))
            @test !isempty(mid) && any(v .== 0) && any(v .== 1)
            @test maximum(norm(u[:, k] - sum(u[:, nbrs[k]]; dims=2) / length(nbrs[k])) for k in mid) < 1e-10
            @test maximum(norm.(eachcol(u[:, mid]))) <= maximum(norm.(eachcol(u[:, v .== 1]))) + 1e-12
            @test all(iszero, u[:, v .== 0])
        end

        @testset "an in-between group with nothing to diffuse from is held" begin
            mesh = cylinder()
            X = mesh.NodeList
            top = findall(X[3, :] .> 40.0 - 1e-6)
            # crossings just above the top, normals pointing down: every top node in between
            flipped = test_field((x, y, z) -> 40.5 - z, (-30.0, -30.0, 35.0), (30.0, 30.0, 45.0), 0.5)
            v0, _ = visibility(mesh, top, flipped)
            @test all(v0 .== 0.5)
            u, v = @test_logs (:warn, r"held") smearFEM._fill(smearFEM._surface_neighbours(mesh.IEN, top), v0,
                                                              zeros(3, length(top)), X[:, top], nothing)
            @test all(iszero, u) && all(v .== 0)
        end

        @testset "push-out: no node ends inside the probe" begin
            mesh = cylinder()
            X = mesh.NodeList
            nodes = free_of(X)
            centre = [0.0, 0.0, 52.0]
            probe = sphere_samples(centre, 15.0)                       # 3 mm into the top
            u, v, _ = fill(mesh, nodes, field_closed(; hidden=(x, y, z) -> hypot(x, y) < 12.0); probe)
            x_new = X[:, nodes] + u
            @test !any(smearFEM._inside_probe(probe, x_new).inside)
            k = findfirst(i -> norm(X[:, i] - [0.0, 0.0, 40.0]) < 1e-9, nodes)
            @test v[k] == 1 && abs(norm(x_new[:, k] - centre) - 15.0) < 0.05
            # no rounds allowed: the nodes stay inside, and the warning says how many
            f = field_closed(; hidden=(x, y, z) -> hypot(x, y) < 12.0)
            v1, u_obs1 = visibility(mesh, nodes, f)
            nbrs = smearFEM._surface_neighbours(mesh.IEN, nodes)
            @test_logs (:warn, r"9 nodes still inside") smearFEM._fill(nbrs, v1, u_obs1, X[:, nodes], probe;
                                                                       rounds=0)
            # the same without the probe leaves the top where it was
            u0, _, _ = fill(mesh, nodes, field_closed(; hidden=(x, y, z) -> hypot(x, y) < 12.0))
            @test norm(u0[:, k]) == 0
        end
    end

    @testset "interior and the public method" begin
        free_of(X) = findall((hypot.(X[1, :], X[2, :]) .> 25.0 - 1e-6) .| (X[3, :] .> 40.0 - 1e-6))
        min_quality(mesh) =
            minimum(mesh_quality(mesh.NodeList, mesh.IEN, BasisFunctionCache(mesh).ΔN).mean_ratio)
        volume(mesh) = (bf = BasisFunctionCache(mesh); mesh_volume(mesh.NodeList, mesh.IEN, bf.ΔN, bf.w))

        @testset "the Laplace solve reproduces a linear field" begin
            mesh = cylinder()
            X = mesh.NodeList
            u_lin = vcat((0.1 .* X[1, :] .+ 0.05 .* X[2, :] .+ 1.0)', (-0.02 .* X[1, :] .+ 0.03 .* X[2, :])',
                         (0.04 .* X[3, :])')
            fixed = falses(3, mesh.nNodes)
            fixed[:, free_of(X)] .= true
            fixed[3, unique(vec(mesh.IEN_bottom))] .= true      # u_x, u_y free on the table: zero flux there
            u0 = ifelse.(fixed, u_lin, 0.0)
            u = smearFEM._laplace_extend(mesh, X, u0, fixed)
            @test maximum(abs.(u - u_lin)) < 1e-8
            @test u[fixed] == u_lin[fixed]
        end

        @testset "end to end: Poisson and elastic interiors" begin
            f = field_r(31.0; μ=10.0)
            results = Dict{Symbol,Any}()
            for interior in (:poisson, :elastic)
                mdl = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
                nodes = free_of(mdl.mesh.NodeList)
                V0 = volume(mdl.mesh)
                r = volume_update!(mdl, f; gate, nodes, interior)
                again = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
                t = @elapsed volume_update!(again, f; gate, nodes, interior)
                results[interior] = (; r..., q=min_quality(mdl.mesh), dV=volume(mdl.mesh) / V0 - 1, t)
                @test mdl.mesh.NodeList ≈ cylinder().NodeList + r.u
            end
            p, e = results[:poisson], results[:elastic]
            @test p.nodes == e.nodes && p.v == e.v
            @test maximum(abs.(p.u[:, p.nodes] - e.u[:, e.nodes])) < 1e-8
            @test p.q > 0 && e.q > 0
            mesh = cylinder()
            rim = intersect(p.nodes, unique(vec(mesh.IEN_bottom)))
            @test !isempty(rim) && all(p.u[3, rim] .== 0) && maximum(abs.(e.u[3, rim])) < 1e-10
            @info "volume fill, r 25 → 31 cylinder" poisson=(p.q, p.dV, p.t) elastic=(e.q, e.dV, e.t)
        end

        @testset "probe pose: NaN means untracked, a pose moves the samples" begin
            f = field_closed(; hidden=(x, y, z) -> hypot(x, y) < 12.0)
            local_probe = sphere_samples([0.0, 0.0, 0.0], 15.0)
            run(probe) = (mdl = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ);
                          volume_update!(mdl, f; gate, nodes=free_of(mdl.mesh.NodeList), probe, contact=true))
            none = run(nothing)
            untracked = run((; local_probe..., pose=fill(NaN, 4, 4)))
            @test untracked.u == none.u && untracked.v == none.v
            pose = [1.0 0 0 0; 0 1 0 0; 0 0 1 52; 0 0 0 1]           # 3 mm into the top
            pressed = run((; local_probe..., pose))
            X = cylinder().NodeList
            k = findfirst(i -> norm(X[:, i] - [0.0, 0.0, 40.0]) < 1e-9, axes(X, 2))
            @test abs(norm(X[:, k] + pressed.u[:, k] - [0.0, 0.0, 52.0]) - 15.0) < 0.05
        end

        @testset "candidate nodes" begin
            mdl = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
            f = field_r(25.5)
            @test_throws ArgumentError volume_update!(mdl, f; gate)          # no IEN_free on this mesh
            nodes = free_of(mdl.mesh.NodeList)
            model() = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
            a = volume_update!(model(), f; gate, nodes)
            b = volume_update!(model(), f; gate, nodes=vcat(nodes, nodes[1:5]))
            @test a.u == b.u && a.nodes == b.nodes
            @test_throws ArgumentError volume_update!(mdl, f; gate, nodes, interior=:other)
            @test_throws ArgumentError volume_update!(mdl, f; gate, nodes=Int[])
        end

        @testset "observed Tet2 mesh: free-surface nodes by default" begin
            closed = test_field((x, y, z) -> max(hypot(x, y) - 25.0, z - 40.0), (-32.0, -32.0, -3.0),
                                (32.0, 32.0, 46.0), 1.0)
            mesh = mesh_from_field(closed.phi, closed.grid; table_z=0.0, elem_size=6.0)
            mdl = LinearElasticity(mesh=mesh, λ=λ, μ=μ)
            r = volume_update!(mdl, field_r(26.0); gate)
            @test sort(r.nodes) == sort(unique(vec(mesh.IEN_free)))
            @test min_quality(mdl.mesh) > 0
            X0 = mesh.initial_state
            side = r.nodes[(r.v .== 1) .& (2.0 .< X0[3, r.nodes] .< 38.0)]
            radial = X0[1:2, side] ./ hypot.(X0[1, side], X0[2, side])'
            # marching cubes puts the nodes up to ~0.3 mm off r 25
            @test !isempty(side) && maximum(abs.(vec(sum(r.u[1:2, side] .* radial; dims=1)) .- 1.0)) < 0.4
        end
    end
end
