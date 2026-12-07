# The volume update with hole filling (spec claud_docs/specs/2026-12-01-occlusion-fill-design.md): visibility
# v from the search along the node normal and, in contact, the probe; diffusion of the displacement, probe
# push-out, interior solve.

using smearFEM, LinearAlgebra, Random, Statistics, Test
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
    gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)          # the probe's patch test
    match = NormalSearchCost(; reach=10.0, max_angle_deg=5.0)             # the search along the normal
    λ, μ = lame_parameters(1.0, 0.3)
    cylinder() = meshgrid_cylinder(25.0, 40.0; element_shape=:Hex, basis_order=2, ne=3)
    side_of(X) = findall(hypot.(X[1, :], X[2, :]) .> 25.0 - 1e-6)
    off_rims(X, nodes) = 1e-6 .< X[3, nodes] .< 40.0 - 1e-6
    field_r(R; μ=1.5, hidden=(x, y, z) -> false) =
        test_field((x, y, z) -> hypot(x, y) - R, (-40.0, -40.0, -3.0), (40.0, 40.0, 43.0), 0.5; μ, hidden)
    # the closed cylinder r 25, h 40 (exact near its faces, which is all the search sees)
    field_closed(; hidden=(x, y, z) -> false) =
        test_field((x, y, z) -> max(hypot(x, y) - 25.0, z - 40.0), (-30.0, -30.0, -3.0), (30.0, 30.0, 43.0),
                   0.5; hidden)
    # step 1; a probe means contact
    function visibility(mesh, nodes, field; probe=nothing, cap=10.0, partial_patch=10.0)
        X = mesh.NodeList
        n̂ = smearFEM._boundary_normals(mesh, X, nodes)
        return smearFEM._visibility(gate, NormalSearchCost(; reach=cap, max_angle_deg=5.0), X[:, nodes], n̂,
                                    field, probe, partial_patch)
    end
    radial_move(X, nodes, u) =
        vec(sum(u[1:2, :] .* (X[1:2, nodes] ./ hypot.(X[1, nodes], X[2, nodes])'); dims=1))

    @testset "the corridor along the normal" begin
        # one node at the origin, outward normal +x; observed points P with normals N (columns)
        ex = [1.0, 0.0, 0.0]
        corridor(P, N; width=0.5, cap=10.0, partial=0.0) =
            smearFEM._corridor_visibility(zeros(3, 1), reshape(ex, 3, 1), reduce(hcat, P), reduce(hcat, N),
                                          width, cap, partial, cosd(5.0))
        tilted(deg) = [cosd(deg), sind(deg), 0.0]

        # the nearest gated point (a ledge 2.2 mm away) is off the normal line: the surface along it wins
        v, u = corridor([[1.0, 0.0, 2.0], [3.0, 0.0, 0.0]], [ex, ex])
        @test v == [1.0] && u ≈ reshape([3.0, 0.0, 0.0], 3, 1)
        # width: 0.6 mm off the line
        @test corridor([[2.0, 0.6, 0.0]], [ex]; width=0.5)[1] == [0.0]
        @test corridor([[2.0, 0.6, 0.0]], [ex]; width=0.7)[1] == [1.0]
        # both directions, the smallest |t| wins
        v, u = corridor([[3.0, 0.0, 0.0], [-2.0, 0.0, 0.0]], [ex, ex])
        @test v == [1.0] && u ≈ reshape([-2.0, 0.0, 0.0], 3, 1)
        # reach
        @test corridor([[4.0, 0.0, 0.0]], [ex]; cap=3.9)[1] == [0.0]
        @test corridor([[4.0, 0.0, 0.0]], [ex]; cap=4.1)[1] == [1.0]
        # a point facing away (the far side) and a NaN normal are skipped
        @test corridor([[1.0, 0.0, 0.0], [3.0, 0.0, 0.0]], [-ex, ex])[2] ≈ reshape([3.0, 0.0, 0.0], 3, 1)
        @test corridor([[1.0, 0.0, 0.0], [3.0, 0.0, 0.0]], [fill(NaN, 3), ex])[2] ≈
              reshape([3.0, 0.0, 0.0], 3, 1)
        # the nearest same-facing point fails the gate: in between, no target, even with a gated one
        # farther on
        v, u = corridor([[1.0, 0.0, 0.0], [3.0, 0.0, 0.0]], [tilted(10.0), ex])
        @test v == [0.5] && all(iszero, u)
        # partial patch: a cube, so a corner point at L∞ 4.9 (6.9 mm away) counts, one at 5.1 does not
        @test corridor([[0.0, 4.9, 4.9]], [ex]; partial=10.0)[1] == [0.5]
        @test corridor([[0.0, 4.9, 4.9]], [ex]; partial=0.0)[1] == [0.0]
        @test corridor([[0.0, 5.1, 0.0]], [ex]; partial=10.0)[1] == [0.0]
        # the cube's corner lies beyond a short corridor's reach: the search ball must still hold it
        @test corridor([[4.9, 4.9, 4.9]], [ex]; cap=2.0, partial=10.0)[1] == [0.5]
        # no points at all
        @test smearFEM._corridor_visibility(zeros(3, 1), reshape(ex, 3, 1), zeros(3, 0), zeros(3, 0), 0.5,
                                            10.0, 10.0, cosd(5.0))[1] == [0.0]
    end

    @testset "v and targets on a mesh" begin
        @testset "seen side: the same nodes as volume_correspondences" begin
            mesh = cylinder()
            X, side = mesh.NodeList, side_of(mesh.NodeList)
            f = field_r(25.5)
            v, u_obs = visibility(mesh, side, f)
            nodes, normals, d = volume_correspondences(LinearElasticity(mesh=mesh, λ=λ, μ=μ), side, f; gate)
            @test sort(side[v .== 1]) == sort(nodes)
            # a neighbouring crossing of the patch's: its tangent plane differs by ~0.01 mm
            k = indexin(nodes, side)
            @test maximum(abs.(u_obs[:, k] .- normals .* d')) < 0.02
            on = v .== 1
            @test maximum(abs.(radial_move(X, side[on], u_obs[:, on]) .- 0.5)) < 0.01
            @test all(iszero, u_obs[:, v .< 1])
            # rims: the side crossing along the 45° normal fails the gate
            @test all(v[.!off_rims(X, side)] .== 0.5)
        end

        @testset "hidden surface: in between next to seen surface, else v = 0" begin
            mesh = cylinder()
            X, side = mesh.NodeList, side_of(mesh.NodeList)
            v, u_obs = visibility(mesh, side, field_r(25.5; hidden=(x, y, z) -> y > 10.0))
            far = X[2, side] .> 15.5                     # seen crossings more than 5 mm away in y
            @test any(far) && all(v[far] .== 0) && all(iszero, u_obs[:, far])
            mid = 10.5 .< X[2, side] .< 14.0             # hidden along the normal, seen surface in the patch
            @test any(mid) && all(v[mid] .== 0.5) && all(iszero, u_obs[:, mid])
            seen = (X[2, side] .< 5.0) .& off_rims(X, side)
            @test any(seen) && all(v[seen] .== 1)
            # no partial patch: the hidden nodes are all v = 0
            v0, _ = visibility(mesh, side, field_r(25.5; hidden=(x, y, z) -> y > 10.0); partial_patch=0.0)
            @test all(v0[mid] .== 0)
        end

        @testset "behind a hand: seen, in between, unseen" begin
            # the hand hides 14 < z < 30 of a surface 2.8 mm outside the prediction; nodes every 6.67 mm in z
            mesh = cylinder()
            X, side = mesh.NodeList, side_of(mesh.NodeList)
            v, _ = visibility(mesh, side, field_r(27.8; hidden=(x, y, z) -> 14.0 < z < 30.0))
            at(z) = abs.(X[3, side] .- z) .< 1e-6
            @test any(at(40 / 3)) && all(v[at(40 / 3)] .== 1)      # below the hand
            @test any(at(20.0)) && all(v[at(20.0)] .== 0)          # 6 mm from seen surface
            @test any(at(80 / 3)) && all(v[at(80 / 3)] .== 0.5)    # 3.3 mm from seen surface
            @test all(v[at(100 / 3)] .== 1)                         # above the hand
        end

        @testset "prediction off by more than the patch: the reach along the normal" begin
            mesh = cylinder()
            X, side = mesh.NodeList, side_of(mesh.NodeList)
            f = field_r(31.0; μ=10.0)
            v, u_obs = visibility(mesh, side, f)
            on = off_rims(X, side)
            @test all(v[on] .== 1)
            @test maximum(abs.(radial_move(X, side[on], u_obs[:, on]) .- 6.0)) < 0.05
            @test all(visibility(mesh, side, f; cap=5.9)[1] .< 1)
            @test all(visibility(mesh, side, field_r(37.0))[1] .== 0)     # 12 mm off: beyond reach and patch
        end

        @testset "an empty field: every node v = 0, no error" begin
            mesh = cylinder()
            f = field_r(25.5; hidden=(x, y, z) -> true)
            v, u_obs = visibility(mesh, side_of(mesh.NodeList), f)
            @test all(v .== 0) && all(iszero, u_obs)
        end
    end

    @testset "the probe, only while in contact" begin
        mesh = cylinder()
        X = mesh.NodeList
        top = findall(X[3, :] .> 40.0 - 1e-6)
        r_top = hypot.(X[1, top], X[2, top])            # top nodes sit at radii 0, 8.3, 16.7 and 25 mm
        centre = findfirst(<(1e-9), r_top)
        on_sphere(c, k, u) = maximum(abs.(norm.(eachcol(X[:, top[k]] + u[:, k] .- c)) .- 15.0))

        @testset "the patch test against the probe surface" begin
            f = field_closed(; hidden=(x, y, z) -> hypot(x, y) < 12.0)
            probe = sphere_samples([0.0, 0.0, 56.0], 15.0)          # 1 mm above the top
            v, u_obs = visibility(mesh, top, f; probe)
            @test v[centre] == 1 && norm(u_obs[:, centre] - [0.0, 0.0, 1.0]) < 0.05
            v_off, u_off = visibility(mesh, top, f)                 # not in contact: no probe
            @test v_off[centre] == 0
            # cameras lead: a node matched to the field keeps its camera target
            ring = findall(r -> 15.0 < r < 20.0, r_top)
            @test !isempty(ring) && all(v_off[ring] .== 1)
            @test v[ring] == v_off[ring] && u_obs[:, ring] == u_off[:, ring]
        end

        @testset "inside the probe: v = 1 onto its surface" begin
            c = [0.0, 0.0, 52.0]
            probe = sphere_samples(c, 15.0)                         # 3 mm into the top
            inside = smearFEM._inside_probe(probe, X[:, top]).inside
            @test count(inside) > 1                                 # the centre and the ring at 8.3 mm
            v, u_obs = visibility(mesh, top, field_closed(; hidden=(x, y, z) -> hypot(x, y) < 12.0); probe)
            @test all(v[inside] .== 1) && on_sphere(c, inside, u_obs) < 0.05
            # cameras lead inside too: the seen ring keeps the measured top
            v, u_obs = visibility(mesh, top, field_closed(; hidden=(x, y, z) -> hypot(x, y) < 6.0); probe)
            ring = findall(r -> 5.0 < r < 10.0, r_top)
            @test all(inside[ring]) && all(v[ring] .== 1) && maximum(norm.(eachcol(u_obs[:, ring]))) < 1e-6
            @test v[centre] == 1 && on_sphere(c, [centre], u_obs) < 0.05
        end
    end

    @testset "fill: diffusion and push-out" begin
        free_of(X) = findall((hypot.(X[1, :], X[2, :]) .> 25.0 - 1e-6) .| (X[3, :] .> 40.0 - 1e-6))
        function fill(mesh, nodes, field; probe=nothing)
            X = mesh.NodeList
            v, u_obs = visibility(mesh, nodes, field; probe)
            nbrs = smearFEM._surface_neighbours(mesh, nodes)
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
            # a plane above the top tilted by 10°: every top node finds it along its normal and fails the gate
            plane = test_field((x, y, z) -> (z - 40.5) * cosd(10) - x * sind(10), (-35.0, -35.0, 34.0),
                               (35.0, 35.0, 47.0), 0.5)
            v0, _ = visibility(mesh, top, plane)
            @test all(v0 .== 0.5)
            u, v = @test_logs (:warn, r"held") smearFEM._fill(smearFEM._surface_neighbours(mesh, top), v0,
                                                              zeros(3, length(top)), X[:, top], nothing)
            @test all(iszero, u) && all(v .== 0)
        end

        @testset "push-out: no node ends inside the probe" begin
            mesh = cylinder()
            X = mesh.NodeList
            nodes = free_of(X)
            centre = [0.0, 0.0, 52.0]
            probe = sphere_samples(centre, 15.0)                       # 3 mm into the top
            f = field_closed(; hidden=(x, y, z) -> hypot(x, y) < 12.0)
            u, v, _ = fill(mesh, nodes, f; probe)
            x_new = X[:, nodes] + u
            @test !any(smearFEM._inside_probe(probe, x_new).inside)
            k = findfirst(i -> norm(X[:, i] - [0.0, 0.0, 40.0]) < 1e-9, nodes)
            @test v[k] == 1 && abs(norm(x_new[:, k] - centre) - 15.0) < 0.05
            # the push-out on its own: step 1 without the probe leaves nodes inside, the rounds move them out
            v1, u_obs1 = visibility(mesh, nodes, f)
            nbrs = smearFEM._surface_neighbours(mesh, nodes)
            @test any(smearFEM._inside_probe(probe, X[:, nodes]).inside .& (v1 .< 1))
            u2, _ = smearFEM._fill(nbrs, v1, u_obs1, X[:, nodes], probe)
            @test !any(smearFEM._inside_probe(probe, X[:, nodes] + u2).inside)
            # no rounds allowed: they stay inside, and the warning says how many
            @test_logs (:warn, r"\d+ nodes still inside") smearFEM._fill(nbrs, v1, u_obs1, X[:, nodes], probe;
                                                                         rounds=0)
            # not in contact (no probe): the top stays where it was
            u0, _, _ = fill(mesh, nodes, f)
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
                r = volume_update!(mdl, f; gate, match, nodes, interior, guard=false)
                again = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
                t = @elapsed volume_update!(again, f; gate, match, nodes, interior, guard=false)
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

        @testset "probe pose and contact flag" begin
            f = field_closed(; hidden=(x, y, z) -> hypot(x, y) < 12.0)
            local_probe = sphere_samples([0.0, 0.0, 0.0], 15.0)
            run(probe; contact=true) = (mdl = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ);
                                        volume_update!(mdl, f; gate, match, nodes=free_of(mdl.mesh.NodeList),
                                                       probe, contact, guard=false))
            none = run(nothing)
            untracked = run((; local_probe..., pose=fill(NaN, 4, 4)))
            @test untracked.u == none.u && untracked.v == none.v
            pose = [1.0 0 0 0; 0 1 0 0; 0 0 1 52; 0 0 0 1]           # 3 mm into the top
            pressed = run((; local_probe..., pose))
            X = cylinder().NodeList
            k = findfirst(i -> norm(X[:, i] - [0.0, 0.0, 40.0]) < 1e-9, axes(X, 2))
            @test abs(norm(X[:, k] + pressed.u[:, k] - [0.0, 0.0, 52.0]) - 15.0) < 0.05
            # contact off: the probe plays no part, the prediction stays inside it
            apart = run((; local_probe..., pose); contact=false)
            @test apart.u == none.u && apart.v == none.v && norm(apart.u[:, k]) == 0
        end

        @testset "candidate nodes and arguments" begin
            mdl = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
            f = field_r(25.5)
            # no IEN_free on this mesh
            @test_throws ArgumentError volume_update!(mdl, f; gate, match, guard=false)
            nodes = free_of(mdl.mesh.NodeList)
            model() = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
            a = volume_update!(model(), f; gate, match, nodes, guard=false)
            b = volume_update!(model(), f; gate, match, nodes=vcat(nodes, nodes[1:5]), guard=false)
            @test a.u == b.u && a.nodes == b.nodes
            # the interior is the quasi-elastic solve by default (owner: Poisson later)
            @test a.u == volume_update!(model(), f; gate, match, nodes, interior=:elastic, guard=false).u
            @test a.u != volume_update!(model(), f; gate, match, nodes, interior=:poisson, guard=false).u
            @test_throws ArgumentError volume_update!(mdl, f; gate, match, nodes, interior=:other,
                                                       guard=false)
            @test_throws ArgumentError volume_update!(mdl, f; gate, match, nodes=Int[], guard=false)
            @test_throws ArgumentError NormalSearchCost(; reach=0.0, max_angle_deg=5.0)     # was cap=0.0
            @test_throws ArgumentError volume_update!(mdl, f; gate, match, nodes, partial_patch=-1.0,
                                                       guard=false)
        end

        @testset "observed Tet2 mesh: free-surface nodes by default" begin
            closed = test_field((x, y, z) -> max(hypot(x, y) - 25.0, z - 40.0), (-32.0, -32.0, -3.0),
                                (32.0, 32.0, 46.0), 1.0)
            mesh = mesh_from_field(closed.phi, closed.grid; table_z=0.0, elem_size=6.0)
            mdl = LinearElasticity(mesh=mesh, λ=λ, μ=μ)
            r = volume_update!(mdl, field_r(26.0); gate, match)
            @test sort(r.nodes) == sort(unique(vec(mesh.IEN_free)))
            @test min_quality(mdl.mesh) > 0
            X0 = mesh.initial_state
            side = r.nodes[(r.v .== 1) .& (2.0 .< X0[3, r.nodes] .< 38.0)]
            # marching cubes puts the nodes up to ~0.3 mm off r 25
            @test !isempty(side) && maximum(abs.(radial_move(X0, side, r.u[:, side]) .- 1.0)) < 0.4
        end
    end

    @testset "surface neighbours follow the free faces (Tet10)" begin
        closed = test_field((x, y, z) -> max(hypot(x, y) - 25.0, z - 40.0),
                            (-32.0, -32.0, -3.0), (32.0, 32.0, 46.0), 1.0)
        mesh = mesh_from_field(closed.phi, closed.grid; table_z=0.0, elem_size=6.0)
        X = mesh.NodeList
        nodes = unique(vec(mesh.IEN_free))
        n = length(nodes)
        idx = zeros(Int, maximum(mesh.IEN))
        idx[nodes] = eachindex(nodes)

        # the neighbours are the candidates sharing a free face
        expected = [Set{Int}() for _ in nodes]
        for f in axes(mesh.IEN_free, 2)
            ks = [idx[a] for a in view(mesh.IEN_free, :, f) if idx[a] > 0]
            for k in ks, l in ks
                k == l || push!(expected[k], l)
            end
        end
        nbrs = smearFEM._surface_neighbours(mesh, nodes)
        @test nbrs == [sort!(collect(s)) for s in expected]
        # a candidate on no free face (an interior node) keeps the volume-element graph
        inner = setdiff(1:mesh.nNodes, unique(vec(mesh.IEN_free)))
        if !isempty(inner)
            both = vcat(nodes, inner[1])
            @test smearFEM._surface_neighbours(mesh, both)[end] ==
                  smearFEM._element_neighbours(mesh.IEN, both)[end]
        end

        # the volume-element graph links across the rim; the face graph does not
        elem = smearFEM._element_neighbours(mesh.IEN, nodes)
        @test any(!(l in nbrs[k]) for k in eachindex(nodes) for l in elem[k])

        # a flat top away from the rim: the two graphs give the same fill
        A = [0.05 -0.02 0.01; 0.0 0.03 -0.04; 0.02 0.0 0.06]
        U = A * X
        r = hypot.(X[1, nodes], X[2, nodes])
        zmax = maximum(X[3, nodes])
        top = findall(>=(zmax - 1e-6), X[3, nodes])
        hole = top[r[top] .< 10.0]
        v = ones(n)
        v[hole] .= 0.5
        u_elem = smearFEM._diffuse(elem, v, U[:, nodes])[1]
        u_face = smearFEM._diffuse(nbrs, v, U[:, nodes])[1]
        @test u_face[:, hole] ≈ u_elem[:, hole]
        @test maximum(norm.(eachcol(u_face[:, hole] - U[:, nodes[hole]]))) < 0.06

        # the top at +1 mm, the side at 0: the rim must not smear the step
        free = findall((X[3, nodes] .> zmax - 8.0) .& (r .> 20.0))
        v = ones(n)
        v[free] .= 0.5
        u_fixed = zeros(3, n)
        u_fixed[3, (X[3, nodes] .> zmax - 1e-6) .& (r .<= 20.0)] .= 1.0
        e = smearFEM._diffuse(elem, v, u_fixed)[1]
        f = smearFEM._diffuse(nbrs, v, u_fixed)[1]
        ft = free[X[3, nodes[free]] .> zmax - 1e-6]
        fs = free[X[3, nodes[free]] .<= zmax - 1e-6]
        @test mean(f[3, ft]) > mean(e[3, ft]) + 0.02
        @test mean(f[3, fs]) < mean(e[3, fs]) - 0.05
        @test mean(f[3, ft]) > mean(f[3, fs])
        @test maximum(abs, f[3, free]) <= 1.0
    end

    @testset "the guard (Tet10)" begin
        closed = test_field((x, y, z) -> max(hypot(x, y) - 25.0, z - 40.0), (-32.0, -32.0, -3.0),
                            (32.0, 32.0, 46.0), 1.0)
        mesh0 = mesh_from_field(closed.phi, closed.grid; table_z=0.0, elem_size=8.0)
        X, IEN = mesh0.NodeList, mesh0.IEN
        nodes = unique(vec(mesh0.IEN_free))
        loc = Dict(a => k for (k, a) in enumerate(nodes))
        Gq = smearFEM.get_volume_basis_functions(mesh0)[2]           # quadrature points
        Gs = smearFEM._tet2_jacobian_gradients()                       # 4 corners, 6 mid-edges, 4 quadrature
        quality(Y) = (q=mesh_quality(Y, IEN, Gq).mean_ratio, qs=mesh_quality(Y, IEN, Gs).mean_ratio)
        model(Y=X) = (m = deepcopy(mesh0); m.NodeList = copy(Y); LinearElasticity(mesh=m, λ=λ, μ=μ))
        solver(Y=X) = smearFEM._interior_solver(model(Y), nodes; interior=:elastic, β_table=0.0)
        guarded(U, Y=X) = smearFEM._guarded_interior(Y, IEN, nodes, U, solver(Y), Gq; quality_floor=0.1,
                                                     rounds=8)
        with_node(a) = findall(e -> a in view(IEN, :, e), axes(IEN, 2))
        # an edge (corner, mid-node, corner) whose three nodes all pass `keep`
        function edge_where(keep)
            for e in axes(IEN, 2), (ia, im, ib) in smearFEM._TET_EDGES
                a, m, b = IEN[ia, e], IEN[im, e], IEN[ib, e]
                keep(a) && keep(m) && keep(b) && return (a, m, b)
            end
        end
        on_top(a) = haskey(loc, a) && X[3, a] > 39.0 && hypot(X[1, a], X[2, a]) < 15.0
        inside(a) = !haskey(loc, a) && 10.0 < X[3, a] < 30.0 && hypot(X[1, a], X[2, a]) < 15.0
        @test minimum(quality(X).qs) > 0.1

        @testset "a mid-node moved past its edge: straightened" begin
            a, m, b = edge_where(on_top)
            U = zeros(3, length(nodes))
            U[:, loc[m]] = 0.35 * (X[:, a] - X[:, b])     # to 0.15 of the edge from a: det J < 0 at a
            q = quality(X + solver()(U))
            @test all(q.qs[with_node(m)] .< 0) && all(q.q .> 0)    # the quadrature points miss it
            r = guarded(U)
            @test with_node(m) ⊆ r.guard.acted
            @test all(quality(X + r.u).qs .> 0) && isempty(r.guard.unresolved)
            @test X[:, m] + r.u[:, m] ≈ (X[:, a] + X[:, b]) / 2 atol=1e-12
        end

        @testset "a corner pushed through the cylinder: undone, the other moves stay" begin
            corners = [a for a in nodes if on_top(a) && any(==(a), view(IEN, 1:4, :))]
            c = corners[argmin([hypot(X[1, a], X[2, a]) for a in corners])]
            U = zeros(3, length(nodes))
            U[1, :] .= 0.5
            U[:, loc[c]] = [0.0, 0.0, -150.0]
            @test any(quality(X + solver()(U)).qs .<= 0)
            r = guarded(U)
            @test X[:, c] + r.u[:, c] == X[:, c]
            @test all(quality(X + r.u).qs .> 0) && isempty(r.guard.unresolved) && r.guard.undone > 0
            far = [k for (k, a) in enumerate(nodes) if norm(X[:, a] - X[:, c]) > 20.0]
            @test r.u[:, nodes[far]] == U[:, far]
        end

        @testset "the floor: an element lowered below it is halved, one raised is left alone" begin
            # the mesh squashed in x until its worst element is just above the floor ...
            squashed(t) = (Y = copy(X); Y[1, :] .*= 1 - t; Y)
            Y = squashed(maximum(t for t in 0.8:0.005:0.95 if minimum(quality(squashed(t)).q) > 0.1))
            e = argmin(quality(Y).q)
            own = [k for (k, a) in enumerate(nodes) if a in view(IEN, :, e)]
            @test !isempty(own)
            # ... then a step of its own surface nodes (≤ 0.15 mm) takes it below the floor
            step = zeros(3, length(nodes))
            step[1, own] = -0.02 * X[1, nodes[own]]
            plain = solver(Y)(step)
            q = quality(Y + plain)
            @test findall(<(0.1), q.q) == [e] && all(q.qs .> 0)
            r = guarded(step, Y)
            @test e in r.guard.acted && r.guard.rounds >= 1 && isempty(r.guard.unresolved)
            @test norm(r.u[:, nodes[own]]) < norm(step[:, own]) / 2
            # from there back: every element is raised, the guard does nothing
            Z = Y + plain
            r = guarded(-step, Z)
            @test isempty(r.guard.acted) && r.guard.rounds == 0 && r.u == solver(Z)(-step)
        end

        @testset "a field the guard never needs: guard=true gives guard=false's result" begin
            out = test_field((x, y, z) -> max(hypot(x, y) - 26.0, z - 41.0), (-33.0, -33.0, -3.0),
                             (33.0, 33.0, 47.0), 0.5)
            fill_with(guard) = volume_update!(model(), out; gate, match, guard)
            a, b = fill_with(true), fill_with(false)
            @test isempty(a.guard.acted) && a.guard.rounds == 0 && isnothing(b.guard)
            @test a.u == b.u && a.v == b.v && count(==(1.0), a.v) > length(a.v) / 2
        end

        @testset "an element the guard cannot fix: unresolved and warned" begin
            a, m, b = edge_where(inside)
            Y = copy(X)
            Y[:, m] += 0.35 * (X[:, a] - X[:, b])          # an interior node: no candidate can fix it
            bad = findall(<=(0), quality(Y).qs)
            @test !isempty(bad)
            r = @test_logs (:warn, r"guard") match_mode=:any guarded(zeros(3, length(nodes)), Y)
            @test r.guard.rounds == 8 && r.guard.unresolved == bad && all(iszero, r.u)
        end

        @testset "the guard's arguments" begin
            hex = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
            on_hex() = volume_update!(hex, field_r(25.5); gate, match, nodes=side_of(hex.mesh.NodeList))
            @test_throws ArgumentError on_hex()
            @test_throws r"Tet2" on_hex()
            @test_throws ArgumentError volume_update!(model(), field_r(25.5); gate, match, quality_floor=1.0)
            @test_throws ArgumentError volume_update!(model(), field_r(25.5); gate, match, quality_floor=-0.1)
            @test_throws ArgumentError volume_update!(model(), field_r(25.5); gate, match, guard_rounds=-1)
        end

        @testset "_element_quality!: both checks in one pass, as mesh_quality" begin
            a, m, b = edge_where(on_top)
            Y = copy(X)
            Y[:, m] += 0.35 * (X[:, a] - X[:, b])          # inside out at a corner
            ne = size(IEN, 2)
            q, qs = zeros(ne), zeros(ne)
            for Z in (Y, [-1.0, 1.0, 1.0] .* Y)            # and mirrored: the other orientation
                o = smearFEM._orientation(Z, IEN, Gq)
                smearFEM._element_quality!(q, qs, Z, IEN, Gq, Gs, o)
                ref = quality(Z)
                @test maximum(abs.(q - ref.q)) < 1e-12 && maximum(abs.(qs - ref.qs)) < 1e-12
                @test minimum(qs) < 0
            end
            @test smearFEM._orientation([-1.0, 1.0, 1.0] .* X, IEN, Gq) == -smearFEM._orientation(X, IEN, Gq)
            q_only = zeros(ne)
            smearFEM._element_quality!(q_only, nothing, Y, IEN, Gq, Gs, smearFEM._orientation(Y, IEN, Gq))
            @test maximum(abs.(q_only - quality(Y).q)) < 1e-12
            bytes(q, qs, Z, IEN, Gq, Gs, o) = @allocated smearFEM._element_quality!(q, qs, Z, IEN, Gq, Gs, o)
            bytes(q, qs, Y, IEN, Gq, Gs, 1.0)
            @test bytes(q, qs, Y, IEN, Gq, Gs, 1.0) == 0
        end

        @testset "the interior: two fills on one factorization, the old path's result" begin
            mdl = model()
            solve = smearFEM._interior_solver(mdl, nodes; interior=:elastic, β_table=0.0)
            on_table = falses(size(X, 2))
            on_table[unique(vec(mesh0.IEN_bottom))] .= true
            smooth = reduce(hcat, [sin(x[2] / 7), cos(x[1] / 9), 0.3 * sin(x[3] / 5)]
                                  for x in eachcol(X[:, nodes]))
            for U in (0.5 * X[:, nodes] / 25, smooth)
                u = solve(U)
                c_nodes, c_normals, c_d = Int[], Vector{Float64}[], Float64[]
                for (k, a) in enumerate(nodes), i in (on_table[a] ? (1, 2) : (1, 2, 3))
                    push!(c_nodes, a); push!(c_normals, Float64.(1:3 .== i)); push!(c_d, U[i, k])
                end
                old = volume_update!(model(), c_nodes, reduce(hcat, c_normals), c_d)
                @test maximum(abs.(u - old)) < 1e-10
            end
            @test mdl.mesh.NodeList == X                    # the solver does not move the mesh
        end

        @testset "straight surface edges" begin
            # every free-surface edge, mid-node => its corners (built here, not by the code under test)
            surface_edges = Dict{Int,Tuple{Int,Int}}()
            for e in axes(IEN, 2), (ia, im, ib) in smearFEM._TET_EDGES
                haskey(loc, IEN[im, e]) && (surface_edges[IEN[im, e]] = (IEN[ia, e], IEN[ib, e]))
            end
            off_chord(Y, edges=surface_edges) = maximum(norm(Y[:, m] - (Y[:, a] + Y[:, b]) / 2)
                                                        for (m, (a, b)) in edges)
            @test off_chord(X) < 1e-12                      # Gmsh's edges are straight
            all_edges = Dict{Int,Tuple{Int,Int}}()
            for e in axes(IEN, 2), (ia, im, ib) in smearFEM._TET_EDGES
                all_edges[IEN[im, e]] = (IEN[ia, e], IEN[ib, e])
            end
            inner_edges = filter(p -> !haskey(surface_edges, first(p)), all_edges)
            @test off_chord(X, all_edges) < 1e-12
            # option A's fill output: corners moved, each mid-node at the midpoint of its corners
            function on_chords(U)
                U = copy(U)
                for (m, (a, b)) in surface_edges
                    U[:, loc[m]] = (U[:, loc[a]] + U[:, loc[b]]) / 2
                end
                return U
            end
            guarded_straight(U, Y=X) = smearFEM._guarded_interior(Y, IEN, nodes, U, solver(Y), Gq;
                                                                   quality_floor=0.1, rounds=8,
                                                                   edges=surface_edges)
            top_corners = [a for a in nodes if on_top(a) && any(==(a), view(IEN, 1:4, :))]

            @testset "the fill on the corners, each mid-node on its chord" begin
                # the cylinder with a sphere (r 15) pressed 5 mm into its top; a 30° gate, so the top corners
                # within ~7 mm of the axis match the sphere. The side leans 5.7°, so the rim's corners move in
                # z too and the table rule (u_z = 0) must come before their mid-nodes follow them.
                dent = test_field((x, y, z) -> max(hypot(x, y) - 25.0 - 0.1 * (20.0 - z), z - 40.0,
                                                   15.0 - norm([x, y, z] - [0.0, 0.0, 50.0])),
                                  (-32.0, -32.0, -3.0), (32.0, 32.0, 46.0), 0.5)
                wide = GatedClosestPointCost(; patch=5.0, max_angle_deg=30.0)
                wide_match = NormalSearchCost(; reach=10.0, max_angle_deg=30.0)
                a = volume_update!(model(), dent; gate=wide, match=wide_match, edges=:straight)
                b = volume_update!(model(), dent; gate=wide, match=wide_match)
                @test smearFEM._surface_edges(IEN, nodes) == surface_edges
                @test off_chord(X + a.u) < 1e-12
                @test off_chord(X + a.u, all_edges) < 1e-12    # the inside edges too
                @test off_chord(X + b.u) > 1e-3             # today's fill bends them: the two differ
                mid = [haskey(surface_edges, n) for n in a.nodes]
                @test a.nodes == b.nodes && all(isnan, a.v[mid]) && !any(isnan, a.v[.!mid])
                @test minimum(a.u[3, top_corners]) < -1.0     # the dent is followed
            end

            @testset "the guard keeps the edges straight while it halves and undoes" begin
                c = top_corners[argmin([hypot(X[1, a], X[2, a]) for a in top_corners])]
                U = zeros(3, length(nodes))
                U[1, :] .= 0.5
                U[:, loc[c]] = [0.0, 0.0, -150.0]
                U = on_chords(U)
                r = guarded_straight(U)
                @test r.guard.undone > 0 && isempty(r.guard.unresolved) && all(quality(X + r.u).qs .> 0)
                @test X[:, c] + r.u[:, c] == X[:, c]
                @test off_chord(X + r.u) < 1e-12
                # today's guard, same straight start: it halves node by node and bends them again
                @test off_chord(X + guarded(U).u) > 1e-3
            end

            @testset "inside mid-nodes on their chords inside the guard" begin
                c = top_corners[argmin([hypot(X[1, a], X[2, a]) for a in top_corners])]
                U = zeros(3, length(nodes))
                U[1, :] .= 0.5
                U[:, loc[c]] = [0.0, 0.0, -150.0]
                U = on_chords(U)
                straight_inside = smearFEM._straight_inside(solver(), X, inner_edges)
                r = smearFEM._guarded_interior(X, IEN, nodes, U, straight_inside, Gq; quality_floor=0.1,
                                               rounds=8, edges=surface_edges)
                @test r.guard.undone > 0 && isempty(r.guard.unresolved) && X[:, c] + r.u[:, c] == X[:, c]
                @test off_chord(X + r.u, all_edges) < 1e-12
                @test all(quality(X + r.u).qs .> 0)          # straight elements: their corner tets
                # without it the interior solve bends the inside edges
                @test off_chord(X + guarded_straight(U).u, inner_edges) > 1e-3
            end

            @testset "an edge curved before the step: back exactly when its corners are undone" begin
                a, m, b = edge_where(on_top)
                Y = copy(X)
                Y[3, m] += 0.3                              # 0.3 mm above its chord
                U = zeros(3, length(nodes))
                U[:, loc[a]] = U[:, loc[b]] = [0.0, 0.0, -150.0]    # both corners through the cylinder
                r = guarded_straight(U, Y)
                @test isempty(r.guard.unresolved)
                @test Y[:, a] + r.u[:, a] == Y[:, a] && Y[:, b] + r.u[:, b] == Y[:, b]
                @test Y[:, m] + r.u[:, m] == Y[:, m]
            end

            @testset "a candidate mid-node without both corners: ArgumentError" begin
                some = setdiff(nodes, top_corners[1:1])
                @test_throws ArgumentError volume_update!(model(), field_r(25.5); gate, match, nodes=some,
                                                          edges=:straight)
                @test size(volume_update!(model(), field_r(25.5); gate, match, nodes=some).u) == size(X)
            end
        end

        @testset "curved edges: move straight, curve, limit" begin
            o = smearFEM._orientation(X, IEN, Gq)
            corners = unique(vec(IEN[1:4, :]))
            surface_mids = [a for a in nodes if !(a in corners)]
            # the cylinder with a sphere (r 15) pressed 5 mm into its top, as in "straight surface edges"
            dent = test_field((x, y, z) -> max(hypot(x, y) - 25.0 - 0.1 * (20.0 - z), z - 40.0,
                                               15.0 - norm([x, y, z] - [0.0, 0.0, 50.0])),
                              (-32.0, -32.0, -3.0), (32.0, 32.0, 46.0), 0.5)
            wide = GatedClosestPointCost(; patch=5.0, max_angle_deg=30.0)
            wide_match = NormalSearchCost(; reach=10.0, max_angle_deg=30.0)
            # an element's smallest Bézier coefficient of det J at Y over its det J at Ys (all edges straight)
            straight_det(Ys, e) = o * smearFEM._jacobian_det_norm(Ys, IEN, e, Gs[1])[1]
            ratio(Y, Ys, e) = minimum(o .* smearFEM._det_bezier(Y[:, IEN[:, e]])) / straight_det(Ys, e)

            @testset "the Bézier coefficients of det J" begin
                # Gmsh's elements are straight: det J is one number, every coefficient is it
                for e in (1, size(IEN, 2) ÷ 2, size(IEN, 2))
                    c = smearFEM._det_bezier(X[:, IEN[:, e]])
                    d = smearFEM._jacobian_det_norm(X, IEN, e, Gs[1])[1]
                    @test length(c) == 20 && maximum(abs.(c .- d)) <= 1e-12 * abs(d)
                end
                # curved: det J lies between the smallest and the largest coefficient (a dense sample)
                n = 12
                lattice = [(i, j, k, n - i - j - k) ./ n
                           for i in 0:n for j in 0:(n - i) for k in 0:(n - i - j)]
                dense = [smearFEM.basis_function(λ..., :Tet, 2)[2] for λ in lattice]
                rng = MersenneTwister(2026)
                Xe = X[:, IEN[:, 1]]
                L = norm(Xe[:, 2] - Xe[:, 1])
                for _ in 1:50
                    Ye = copy(Xe)
                    Ye[:, 5:10] .+= 0.25 * L .* (2 .* rand(rng, 3, 6) .- 1)
                    c = smearFEM._det_bezier(Ye)
                    dets = [det(Ye * G) for G in dense]
                    tol = 1e-12 * maximum(abs, dets)
                    @test minimum(c) <= minimum(dets) + tol && maximum(c) >= maximum(dets) - tol
                end
                # a mid-node moved past its edge folds the element at a corner: a coefficient changes sign
                a, m, b = edge_where(on_top)
                Y = copy(X)
                Y[:, m] += 0.35 * (X[:, a] - X[:, b])
                for e in with_node(m)
                    @test quality(Y).qs[e] < 0 && minimum(o .* smearFEM._det_bezier(Y[:, IEN[:, e]])) < 0
                end
            end

            @testset "curved onto the observed surface, no step the frame after" begin
                f = field_closed()                          # the cylinder the mesh was made from, Δ 0.5
                mdl = model()
                r1 = volume_update!(mdl, f; gate, match, edges=:curved)
                Y1 = mdl.mesh.NodeList
                to_surface(a) = abs(max(hypot(Y1[1, a], Y1[2, a]) - 25.0, Y1[3, a] - 40.0))
                seen = [a for (k, a) in enumerate(r1.nodes) if a in surface_mids && r1.v[k] == 1]
                @test length(seen) > length(surface_mids) / 2
                @test maximum(to_surface, seen) < 0.05
                # they were curved: the chords cut the side by up to ~0.3 mm
                @test maximum(norm(r1.curve.offsets[:, a]) for a in seen) > 0.1
                @test isempty(r1.curve.acted)
                r2 = volume_update!(mdl, f; gate, match, edges=:curved)
                @test maximum(norm, eachcol(r2.u)) < 0.05
            end

            @testset "no step where nothing is matched: unmatched mid-nodes keep their offset" begin
                # the side mid-nodes on the arc at their corners' radius, as a curved mesh carries them (the
                # rims' corners lie inside r 25: marching cubes bevels them); the side y > 10 hidden
                edge_of = Dict(IEN[im, e] => (IEN[ia, e], IEN[ib, e])
                               for e in axes(IEN, 2) for (ia, im, ib) in smearFEM._TET_EDGES)
                radius(a) = hypot(X[1, a], X[2, a])
                Y0 = copy(X)
                for m in surface_mids
                    a, b = edge_of[m]
                    X[3, m] < 40.0 - 1e-6 && min(radius(a), radius(b)) > 20.0 &&
                        (Y0[1:2, m] .*= (radius(a) + radius(b)) / 2 / radius(m))
                end
                offset(Y, m) = Y[:, m] - (Y[:, edge_of[m][1]] + Y[:, edge_of[m][2]]) / 2
                hidden = field_closed(; hidden=(x, y, z) -> y > 10.0)
                r = volume_update!(model(Y0), hidden; gate, match, edges=:curved)
                k = Dict(a => i for (i, a) in enumerate(r.nodes))
                unmatched = [m for m in surface_mids if isnan(r.v[k[m]])]
                # far on the hidden side: their corners unmatched too (v = 0), so nothing there may move
                far = [m for m in unmatched if Y0[2, m] > 20.0 && all(c -> r.v[k[c]] == 0, edge_of[m])]
                @test count(m -> norm(offset(Y0, m)) > 0.1, far) > 10     # they came curved
                @test isempty(r.curve.acted)
                @test all(m -> norm(offset(Y0 + r.u, m) - offset(Y0, m)) < 1e-9, unmatched)
                @test maximum(m -> norm(r.u[:, m]), far) < 1e-6
            end

            @testset "the limiter on a crease: every element above the floor" begin
                s = volume_update!(model(), dent; gate=wide, match=wide_match, edges=:straight)
                c = volume_update!(model(), dent; gate=wide, match=wide_match, edges=:curved)
                Ys = X + s.u
                @test all(e -> straight_det(Ys, e) > 0, axes(IEN, 2))
                # full curving takes elements at the dent's rim below the floor ...
                @test any(e -> ratio(Ys + c.curve.offsets, Ys, e) < 0.1, axes(IEN, 2))
                # ... the limiter keeps every element at or above it
                @test all(e -> ratio(X + c.u, Ys, e) >= 0.1, axes(IEN, 2))
                @test c.u ≈ s.u + c.curve.offsets .* c.curve.scale' atol = 1e-12
                limited = unique(vec(IEN[5:10, c.curve.acted]))
                asked(a) = norm(c.curve.offsets[:, a]) > 0
                @test !isempty(c.curve.acted) && any(a -> asked(a) && c.curve.scale[a] < 1, limited)
                @test all(a -> !asked(a) || c.curve.scale[a] < 1, limited)
                @test all(==(1.0), c.curve.scale[setdiff(1:size(X, 2), limited)])     # the rest fully
            end

            @testset "the limiter on its own: halves, flattens, stops, skips" begin
                # two Tet10 on the face (1, 2, 3), every edge straight; the second (corners 1, 2, 3, 5) is
                # inside out
                T = [1 1; 2 2; 3 3; 4 5; 6 6; 7 7; 8 8; 9 12; 10 13; 11 14]
                Y = zeros(3, 14)
                Y[:, 1:5] = [0.0 1 0 0 0; 0 0 1 0 0; 0 0 0 1 -1]
                for e in 1:2, (ia, im, ib) in smearFEM._TET_EDGES
                    Y[:, T[im, e]] = (Y[:, T[ia, e]] + Y[:, T[ib, e]]) / 2
                end
                oT = sign(det(Y[:, T[:, 1]] * Gs[1]))
                @test sign(det(Y[:, T[:, 2]] * Gs[1])) == -oT
                ratio_T(Z, e) = minimum(oT .* smearFEM._det_bezier(Z[:, T[:, e]])) /
                                abs(det(Y[:, T[:, e]] * Gs[1]))
                limit(δ; rounds) = smearFEM._limit_curving(Y, δ, T, oT; floor=0.1, rounds)
                # mid-node 9 (edge 1–4) at 0.15 of the edge from corner 1: element 1 inside out there
                δ = zeros(3, 14)
                δ[:, 9] = 0.35 * (Y[:, 1] - Y[:, 4])
                @test ratio_T(Y + δ, 1) < 0
                # no halving rounds: its mid-nodes straightened at once
                r = limit(δ; rounds=0)
                @test r.rounds == 0 && r.acted == [1] && r.flattened == 6 && isempty(r.unresolved)
                @test all(==(0.0), r.scale[T[5:10, 1]]) && ratio_T(Y + δ .* r.scale', 1) >= 0.1
                # with rounds: halved until above the floor, and not further
                r = limit(δ; rounds=8)
                @test r.flattened == 0 && 0 < r.scale[9] < 1 && isempty(r.unresolved)
                @test ratio_T(Y + δ .* r.scale', 1) >= 0.1 && ratio_T(Y + δ .* (2 .* r.scale'), 1) < 0.1
                # an offset that moves a corner (4 through the face): no mid-node scale helps; it stops
                δc = zeros(3, 14)
                δc[3, 4] = -2.0
                r = limit(δc; rounds=8)
                @test r.unresolved == [1] && r.rounds == 8
                @test all(==(0.0), r.scale[T[5:10, 1]]) && r.scale[4] == 1
                # element 2's corner tet is inside out: left out, its own mid-nodes untouched; 1 limited
                δ[:, 12] = 0.35 * (Y[:, 1] - Y[:, 5])
                r = limit(δ; rounds=8)
                @test r.skipped == [2] && r.acted == [1] && isempty(r.unresolved)
                @test all(==(1.0), r.scale[[12, 13, 14]]) && r.scale[9] < 1
            end

            @testset "step 2 moves no corner; the inside mid-nodes follow the curving" begin
                s = volume_update!(model(), dent; gate=wide, match=wide_match, edges=:straight)
                c = volume_update!(model(), dent; gate=wide, match=wide_match, edges=:curved)
                @test c.u[:, corners] == s.u[:, corners] && c.guard == s.guard
                @test maximum(abs.(c.u - s.u)) > 0.01         # the mid-nodes curved
                inside_mids = setdiff(unique(vec(IEN[5:10, :])), nodes)
                @test maximum(a -> norm(c.curve.offsets[:, a]), inside_mids) > 1e-3    # not left straight
            end

            @testset "in contact: surface mid-nodes curved onto the probe, none inside it" begin
                # a sphere r 15 pressed 3 mm into the top; it hides the top's middle from the cameras
                f = field_closed(; hidden=(x, y, z) -> hypot(x, y) < 12.0)
                pose = [1.0 0 0 0; 0 1 0 0; 0 0 1 52; 0 0 0 1]
                probe = (; sphere_samples([0.0, 0.0, 0.0], 15.0)..., pose)
                press(edges) = volume_update!(model(), f; gate, match, probe, contact=true, edges)
                s, c = press(:straight), press(:curved)
                world = smearFEM._probe_in_world(probe)
                in_probe(u) = smearFEM._inside_probe(world, X[:, surface_mids] + u[:, surface_mids]).inside
                @test any(in_probe(s.u))                    # on their chords they cut into the sphere
                @test !any(in_probe(c.u))
                @test all(e -> ratio(X + c.u, X + s.u, e) >= 0.1, axes(IEN, 2))
            end

            @testset "the arguments" begin
                f = field_r(25.5)
                run(; kwargs...) = volume_update!(model(), f; gate, match, kwargs...)
                @test_throws ArgumentError("edges must be :matched, :straight or :curved, got other") run(
                    edges=:other)
                for floor in (0.0, 1.0)
                    @test_throws ArgumentError("curve_floor must be in (0, 1), got $floor") run(
                        edges=:curved, curve_floor=floor)
                end
            end

            @testset "the default :matched is today's fill" begin
                n̂ = smearFEM._boundary_normals(mesh0, X, nodes)
                v, u_obs = smearFEM._visibility(wide, wide_match, X[:, nodes], n̂, dent, nothing, 10.0)
                u_surface, v = smearFEM._fill(smearFEM._surface_neighbours(mesh0, nodes), v, u_obs, X[:, nodes],
                                              nothing)
                today = smearFEM._guarded_interior(X, IEN, nodes, u_surface, solver(), Gq; quality_floor=0.1,
                                                   rounds=8)
                r = volume_update!(model(), dent; gate=wide, match=wide_match)
                @test r.u == today.u && r.v == v && r.guard == today.guard && isnothing(r.curve)
                @test volume_update!(model(), dent; gate=wide, match=wide_match, edges=:matched).u == r.u
            end
        end
    end

    @testset "sticking to the indentor" begin
        # Owner (2026-12-03): the dough the sphere touched sticks to it on the way out until it is back where
        # it was before contact. The r 25 cylinder, its top hidden within r 12; a sphere of r 15 from above.
        hidden_top = field_closed(; hidden=(x, y, z) -> hypot(x, y) < 12.0)
        ball = sphere_samples([0.0, 0.0, 0.0], 15.0; n=20_000)
        at(z) = (; ball..., pose=[1.0 0 0 0; 0 1 0 0; 0 0 1 z; 0 0 0 1])     # the sphere's centre at height z
        free_of(X) = findall((hypot.(X[1, :], X[2, :]) .> 25.0 - 1e-6) .| (X[3, :] .> 40.0 - 1e-6))
        X0 = cylinder().NodeList
        nodes = free_of(X0)
        k = findfirst(i -> norm(X0[:, i] - [0.0, 0.0, 40.0]) < 1e-9, axes(X0, 2))      # the top centre
        step!(mdl, z, contact; field=hidden_top, stick=nothing) =
            volume_update!(mdl, field; gate, match, nodes, probe=at(z), contact, guard=false, stick)
        # 3 mm in, then out in three steps; contact while the sphere (bottom at z - 15) is in the top
        path = [(52.0, true), (53.0, true), (54.0, true), (55.5, false)]
        function press(; stick=StickState(), fields=fill(hidden_top, length(path)), heights=first.(path))
            mdl = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
            Ys, held, reports = Matrix{Float64}[], BitVector[], Any[]
            for ((_, contact), z, f) in zip(path, heights, fields)
                r = step!(mdl, z, contact; field=f, stick)
                push!(Ys, copy(mdl.mesh.NodeList))
                push!(held, isnothing(stick) || isempty(stick.held) ? falses(0) : copy(stick.held))
                push!(reports, r.stick)
            end
            return (; Ys, held, reports, stick)
        end
        ever_held(held) = reduce(.|, filter(h -> length(h) == size(X0, 2), held))

        @testset "off: today's fill" begin
            run(stick, contact) = step!(LinearElasticity(mesh=cylinder(), λ=λ, μ=μ), 52.0, contact; stick)
            s = StickState()
            today, with = run(nothing, false), run(s, false)
            @test with.u == today.u && with.v == today.v && isnothing(today.stick)
            @test isempty(s.x0) && !any(s.held)
            # the first contact step holds nobody yet, so it is today's step too
            today, with = run(nothing, true), run(StickState(), true)
            @test with.u == today.u && with.v == today.v
        end

        @testset "back where it was before contact" begin
            r = press()
            ever = ever_held(r.held)
            @test ever[k] && count(ever) > 1
            Y = r.Ys[end]
            @test maximum(norm(Y[:, a] - X0[:, a]) for a in findall(ever)) < 1e-9
            @test isempty(r.stick.x0) && !any(r.stick.held)          # every node let go, the contact over
            @test r.reports[1].held == count(r.held[1]) && r.reports[end].held == 0
            @test r.reports[end].released > 0
            # control: without the rule the probe match follows the sphere only while in contact, then the
            # hidden top keeps the prediction, 1 mm down
            @test press(; stick=nothing).Ys[end][3, k] < 39.5
        end

        @testset "on the way out the held nodes stay on the sphere" begin
            r = press()
            for (i, z) in ((2, 53.0), (3, 54.0))
                before, Y = r.Ys[i - 1], r.Ys[i]
                for a in findall(r.held[i - 1])
                    x = Y[:, a]
                    # on the segment from where it was to x0: never past x0
                    path_length = norm(before[:, a] - x) + norm(x - X0[:, a])
                    @test path_length ≈ norm(before[:, a] - X0[:, a]) atol=1e-9
                    # on the sphere, or at x0 where the sphere is clear of it
                    d = norm(x - [0.0, 0.0, z]) - 15.0
                    @test norm(x - X0[:, a]) < 1e-9 || 0 <= d < 0.01
                end
                @test abs(Y[3, k] - (z - 15.0)) < 0.01
            end
        end

        @testset "a camera match wins over the rule" begin
            # at the last step the cameras see the top 0.5 mm low within r 12: a dent the dough kept
            kept = test_field((x, y, z) -> max(hypot(x, y) - 25.0, z - (hypot(x, y) < 12.0 ? 39.5 : 40.0)),
                              (-30.0, -30.0, -3.0), (30.0, 30.0, 43.0), 0.5)
            r = press(; fields=[hidden_top, hidden_top, hidden_top, kept])
            @test abs(r.Ys[end][3, k] - 39.5) < 1e-6
            @test !any(r.stick.held)
        end

        @testset "an untracked pose: the held nodes wait" begin
            r = press(; heights=[52.0, NaN, 54.0, 55.5])
            @test r.Ys[2][:, k] == r.Ys[1][:, k] && r.held[2][k]
            @test abs(r.Ys[3][3, k] - 39.0) < 0.01
            @test norm(r.Ys[4][:, k] - X0[:, k]) < 1e-9
        end

        @testset "a new contact keeps new x0" begin
            s = StickState()
            mdl = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
            foreach(((z, contact),) -> step!(mdl, z, contact; stick=s), path)
            @test isempty(s.x0)
            # the cameras now see the whole top 1 mm higher, and the fill follows them
            top_at(h; hidden=(x, y, z) -> false) =
                test_field((x, y, z) -> max(hypot(x, y) - 25.0, z - h), (-30.0, -30.0, -3.0),
                           (30.0, 30.0, 44.0), 0.5; hidden)
            step!(mdl, 70.0, false; field=top_at(41.0), stick=s)
            Xh = copy(mdl.mesh.NodeList)
            @test abs(Xh[3, k] - 41.0) < 1e-6
            # the second press, 3 mm into that top, and out again
            hidden_higher = top_at(41.0; hidden=(x, y, z) -> hypot(x, y) < 12.0)
            for (i, (z, contact)) in enumerate(path)
                step!(mdl, z + 1.0, contact; field=hidden_higher, stick=s)
                i == 1 && @test s.x0 == Xh
            end
            @test norm(mdl.mesh.NodeList[:, k] - Xh[:, k]) < 1e-9
        end

        @testset ":straight: the held corners back at x0, the mid-nodes on their chords" begin
            closed = test_field((x, y, z) -> max(hypot(x, y) - 25.0, z - 40.0), (-32.0, -32.0, -3.0),
                                (32.0, 32.0, 46.0), 1.0)
            mesh0 = mesh_from_field(closed.phi, closed.grid; table_z=0.0, elem_size=8.0)
            hidden = test_field((x, y, z) -> max(hypot(x, y) - 25.0, z - 40.0), (-32.0, -32.0, -3.0),
                                (32.0, 32.0, 46.0), 1.0; hidden=(x, y, z) -> hypot(x, y) < 12.0)
            s = StickState()
            mdl = LinearElasticity(mesh=deepcopy(mesh0), λ=λ, μ=μ)
            ever = falses(mesh0.nNodes)
            for (z, contact) in [path; (70.0, false)]
                volume_update!(mdl, hidden; gate, match, probe=at(z), contact, edges=:straight, stick=s)
                isempty(s.held) || (ever .|= s.held)
            end
            Y, corners = mdl.mesh.NodeList, unique(vec(mesh0.IEN[1:4, :]))
            @test any(ever) && all(in(corners), findall(ever))           # only corners are held
            # to the rule's own tolerance for "back at x0": the guarded elastic solve rounds at ~1e-8 mm
            @test maximum(norm(Y[:, a] - mesh0.NodeList[:, a]) for a in findall(ever)) < 1e-6
            edges = smearFEM._surface_edges(mesh0.IEN, unique(vec(mesh0.IEN_free)))
            @test maximum(norm(Y[:, m] - (Y[:, a] + Y[:, b]) / 2) for (m, (a, b)) in edges) < 1e-9
        end

        @testset "the touch distance" begin
            for (gap, held) in ((0.2, true), (0.3, false))          # touch 0.25 mm
                s = StickState()
                mdl = LinearElasticity(mesh=cylinder(), λ=λ, μ=μ)
                step!(mdl, 55.0 + gap, true; field=field_closed(), stick=s)
                @test s.held[k] == held
            end
        end

        @testset "the arguments" begin
            @test_throws ArgumentError StickState(; touch=0.0)
            @test_throws ArgumentError StickState(; touch=-1.0)
        end
    end
end
