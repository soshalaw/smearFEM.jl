using Test, LinearAlgebra, Random
using smearFEM
using smearFEM: _close_field, _grid_centres, _field_surface, _sharp_edge_patches, _conform_to_observations!,
                _TET_EDGES, _tet2_jacobian_gradients

cylinder_sd(x, y, z; r=30.0, h=40.0, tz=4.685) =
    let d = (hypot(x, y) - r, max(tz - z, z - (tz + h)))
        norm(max.(d, 0)) + min(max(d...), 0)
    end

# signed distance of the box lo ≤ (x, y, z) ≤ hi
cuboid_sd(x, y, z; lo, hi) =
    let d = max.(lo .- (x, y, z), (x, y, z) .- hi)
        norm(max.(d, 0)) + min(maximum(d), 0)
    end

# A cylinder standing on the table at z = tz as perception leaves it: NaN more than μ outside or
# `depth` inside (the distance cap) and below the table. `extra(x, y, z)` may return a value to
# overwrite the voxel with (NaN for a hole, a negative value for a blob), or `nothing`. `sd(x, y, z)`
# replaces the cylinder by another shape (signed, negative inside).
function tsdf_cylinder(; r=30.0, h=40.0, tz=4.685, Δ=1.0, μ=3.0, depth=7.0, nz=53, extra=nothing,
                       sd=(x, y, z) -> cylinder_sd(x, y, z; r, h, tz))
    n = round(Int, 36 / Δ)
    grid = PerceptionGrid([0.0, 0.0, 0.0], Δ, [n, n, 0], [2n + 1, 2n + 1, nz])
    xs, ys, zs = _grid_centres(grid)
    phi = Array{Float32}(undef, length(xs), length(ys), length(zs))
    for (i, x) in enumerate(xs), (j, y) in enumerate(ys), (k, z) in enumerate(zs)
        d = sd(x, y, z)
        v = (z < tz || d > μ || d < -depth) ? NaN : d
        e = isnothing(extra) ? nothing : extra(x, y, z)
        phi[i, j, k] = isnothing(e) ? v : e
    end
    return phi, grid
end

nearest(c, v) = argmin(abs.(c .- v))

# The entities of the closed surface the mesher wrote for Gmsh: 1 the cap, 2, 3, … the free surface's patches
surface_entities(dir) = Set(parse(Int, split(l)[5]) for l in eachline(joinpath(dir, "surface.msh"))
                            if length(split(l)) == 8)

# The P2 boundary as flat triangles: each Tri6 face (Gmsh order: corners, then the mid-nodes of edges
# 1-2, 2-3, 3-1) sampled on an n × n lattice
function p2_triangles(X, faces; n=4)
    shape(l1, l2, l3) = [l1 * (2l1 - 1), l2 * (2l2 - 1), l3 * (2l3 - 1), 4l1 * l2, 4l2 * l3, 4l3 * l1]
    tris = NTuple{3,Vector{Float64}}[]
    for F in faces, f in eachcol(F)
        p(i, j) = X[:, f[1:6]] * shape(1 - (i + j) / n, i / n, j / n)
        for i in 0:n-1, j in 0:n-1-i
            push!(tris, (p(i, j), p(i + 1, j), p(i, j + 1)))
            i + j < n - 1 && push!(tris, (p(i + 1, j), p(i + 1, j + 1), p(i, j + 1)))
        end
    end
    return tris
end

# Distance from each point in `pts` to the P2 boundary faces `faces`
function surface_distances(X, faces, pts)
    tris = p2_triangles(X, faces)
    tree = smearFEM.KDTree(reduce(hcat, [(a + b + c) / 3 for (a, b, c) in tris]))
    return map(pts) do p
        minimum(norm(p - smearFEM._closest_on_triangle(p, tris[t]...)) for t in smearFEM.knn(tree, p, 16)[1])
    end
end

p95(v) = sort(v)[ceil(Int, 0.95 * length(v))]

# The nodes as Gmsh wrote them, before any moved: the same mesh and numbering as the mesher's result.
# (Read back, not re-meshed: Gmsh's mesh once changed with the folder, so a second run need not agree.)
gmsh_nodes(msh) = smearFEM._get_mesh_data(msh; face_groups=String[], node_set_groups=String[])[1]

# det J of every Tet2 at its nodes, edge midpoints and Gauss points has one sign: nothing inverted
function no_inverted_tets(X, IEN)
    grads = _tet2_jacobian_gradients()
    dets = [det(X[:, IEN[:, e]] * g) for e in axes(IEN, 2) for g in grads]
    return all(>(0), dets) || all(<(0), dets)
end

# Worst corner-tet quality: 1 for a regular tet, 0 for a flat one
min_quality(X, IEN) = minimum(axes(IEN, 2)) do e
    c = X[:, IEN[1:4, e]]
    l2 = sum(sum(abs2, c[:, j] - c[:, i]) for i in 1:4 for j in i+1:4) / 6
    6√2 * abs(det(c[:, 2:4] .- c[:, 1])) / 6 / l2^1.5
end

# As perception sees the cylinder (r 30): the side and the top, not the bottom, with noise σ [voxels]
function noisy_cylinder(σ; top=44.3, seed=1)
    phi, grid = tsdf_cylinder()
    xs, ys, zs = _grid_centres(grid)
    rng = MersenneTwister(seed)
    for (i, x) in enumerate(xs), (j, y) in enumerate(ys), (k, z) in enumerate(zs)
        d = (hypot(x, y) - 30.0, z - top)
        sd = norm(max.(d, 0)) + min(max(d...), 0)
        phi[i, j, k] = (z < 4.685 || sd > 3.0 || sd < -7.0) ? NaN : sd + σ * randn(rng)
    end
    return phi, grid
end

@testset "observed mesh" begin

    @testset "closing a TSDF-like cylinder" begin
        F, (px, py, pz) = _close_field(tsdf_cylinder()..., 4.685)
        @test size(F) == (75, 75, 55)
        @test !any(isnan, F)
        @test !any(iszero, F)
        @test px[1] == -37.0 && pz[1] == -1.0
        @test all(sign(F[i, j, k]) == sign(cylinder_sd(x, y, z))
                  for (i, x) in enumerate(px), (j, y) in enumerate(py), (k, z) in enumerate(pz)
                  if abs(cylinder_sd(x, y, z)) > 1.0)
    end

    @testset "a hole through the side wall is not closed" begin
        hole(x, y, z) = (21 ≤ x ≤ 35 && abs(y) ≤ 3 && 20 ≤ z ≤ 30) ? NaN : nothing
        phi, grid = tsdf_cylinder(extra=hole)
        err = try _close_field(phi, grid, 4.685); nothing catch e; e end
        @test err isa ErrorException && occursin("not closed", err.msg)
        # nor when the cameras saw the air around the cylinder as empty (perception's free-space counts)
        xs, ys, zs = _grid_centres(grid)
        free = UInt8[isnan(phi[i, j, k]) && cylinder_sd(x, y, z) > 3 && z > 4.685
                     for (i, x) in enumerate(xs), (j, y) in enumerate(ys), (k, z) in enumerate(zs)]
        err = try _close_field(phi, grid, 4.685; free); nothing catch e; e end
        @test err isa ErrorException && occursin("not closed", err.msg)
    end

    # perception's fusion leaves empty space more than μ from a surface unobserved (NaN); its free-space
    # counts (cameras that saw the voxel as empty) tell a cavity they looked into from a gap in the surface
    @testset "a cavity the cameras saw into is outside" begin
        cup(x, y, z) = max(cylinder_sd(x, y, z), -cylinder_sd(x, y, z; r=22.0, h=40.0, tz=12.685))
        phi, grid = tsdf_cylinder(sd=cup)
        xs, ys, zs = _grid_centres(grid)
        seen = UInt8[isnan(phi[i, j, k]) && cup(x, y, z) > 0 && z > 4.685
                     for (i, x) in enumerate(xs), (j, y) in enumerate(ys), (k, z) in enumerate(zs)]
        m = mesh_from_field(phi, grid; table_z=4.685, elem_size=6.0, free=seen)
        X = m.NodeList
        @test sum(det(X[:, e[2:4]] .- X[:, e[1]]) for e in eachcol(m.IEN)) / 6 ≈ π * (30^2 * 40 - 22^2 * 32) rtol=0.05
        @test no_inverted_tets(X, m.IEN)
        # the cavity unseen, the air above it seen: not the interior, an unobserved cavity
        cavity = [hypot(x, y) < 22 && z > 12.685 for x in xs, y in ys, z in zs]
        @test_throws ErrorException _close_field(phi, grid, 4.685; free=seen .* .!cavity)
        @test_throws ErrorException _close_field(phi, grid, 4.685)   # no counts: as before
    end

    @testset "a detached lip ring is dropped" begin
        lip(x, y, z) = (32 ≤ hypot(x, y) ≤ 33 && 41 ≤ z ≤ 43) ? -0.5 :
                       (30 < hypot(x, y) < 32 && 41 ≤ z ≤ 43) ? 0.5 : nothing
        F, (px, py, pz) = @test_logs (:warn, r"spurious") match_mode=:any _close_field(
            tsdf_cylinder(extra=lip)..., 4.685)
        @test F[nearest(px, 32.5), nearest(py, 0.0), nearest(pz, 42.0)] > 0
        @test F[nearest(px, 0.0), nearest(py, 0.0), nearest(pz, 24.0)] < 0
    end

    @testset "a spurious blob is dropped" begin
        blob(x, y, z) = norm((x, y, z - 49)) ≤ 1.5 ? -0.5 : nothing
        F, (px, py, pz) = @test_logs (:warn, r"spurious") match_mode=:any _close_field(
            tsdf_cylinder(extra=blob)..., 4.685)
        @test F[nearest(px, 0.0), nearest(py, 0.0), nearest(pz, 49.0)] > 0
        @test F[nearest(px, 0.0), nearest(py, 0.0), nearest(pz, 24.0)] < 0
    end

    @testset "material at the grid side" begin
        @test_logs (:warn, r"grid boundary") match_mode=:any _close_field(tsdf_cylinder(r=36.5)..., 4.685)
    end

    @testset "bad input" begin
        phi, grid = tsdf_cylinder()
        @test_throws ArgumentError _close_field(phi, grid, -5.0)
        @test_throws ArgumentError _close_field(fill(NaN32, size(phi)), grid, 4.685)
    end

    @testset "surface of the closed field" begin
        V, T, cap = _field_surface(_close_field(tsdf_cylinder()..., 4.685)..., 4.685, 1.0)
        edges = Dict{Tuple{Int,Int},Int}()
        for t in axes(T, 2), (a, b) in ((1, 2), (2, 3), (3, 1))
            e = minmax(T[a, t], T[b, t])
            edges[e] = get(edges, e, 0) + 1
        end
        @test all(==(2), values(edges))
        @test abs(sum(det(V[:, T[:, t]]) for t in axes(T, 2))) / 6 ≈ π * 30^2 * 40 rtol=0.005
        @test count(cap) > 0
        @test all(abs.(V[3, unique(vec(T[:, cap]))] .- 4.685) .< 1e-3)
        @test all(norm(cross(V[:, T[2, t]] - V[:, T[1, t]], V[:, T[3, t]] - V[:, T[1, t]])) > 0
                  for t in axes(T, 2))
    end

    @testset "a -0.0 voxel outside the material stays outside" begin
        negzero(x, y, z) = (x, y, z) == (32.0, 0.0, 25.0) ? -0.0 : nothing
        F, (px, py, pz) = _close_field(tsdf_cylinder(extra=negzero)..., 4.685)
        @test F[nearest(px, 32.0), nearest(py, 0.0), nearest(pz, 25.0)] > 0
    end

    @testset "near-zero values make no degenerate triangles" begin
        # perception's float arithmetic leaves ±1e-12 where the surface passes through a voxel
        # centre; marching cubes then makes needles too thin for Gmsh's parametrization
        tiny(x, y, z) = abs(cylinder_sd(x, y, z)) < 1e-9 ?
            (isodd(round(Int, x + y + z)) ? 1e-12 : -1e-12) : nothing
        V, T, _ = _field_surface(_close_field(tsdf_cylinder(extra=tiny)..., 4.685)..., 4.685, 1.0)
        # 1 for an equilateral triangle, 0 for a degenerate one
        quality(a, b, c) = 2√3 * norm(cross(b - a, c - a)) /
            (sum(abs2, b - a) + sum(abs2, c - b) + sum(abs2, a - c))
        @test minimum(quality(V[:, T[1, t]], V[:, T[2, t]], V[:, T[3, t]]) for t in axes(T, 2)) > 1e-5
    end

    @testset "floating material" begin
        _, grid = tsdf_cylinder()
        xs, ys, zs = _grid_centres(grid)
        sphere = Float32[norm((x, y, z - 26)) - 10 for x in xs, y in ys, z in zs]
        @test_throws ArgumentError _field_surface(_close_field(sphere, grid, 4.685)..., 4.685, 1.0)
    end

    observed = Dict{Int,MeshgridObserved}()
    @testset "observed mesh of a cylinder (Tet$order)" for order in (1, 2)
        m = observed[order] = mesh_from_field(tsdf_cylinder()...; table_z=4.685, elem_size=6.0,
                                              basis_order=order)
        X = m.NodeList
        @test m isa MeshgridObserved && m.volume_element_shape == :Tet && size(m.IEN, 1) == (4, 10)[order]
        vols = [det([X[:, e[2]] - X[:, e[1]] X[:, e[3]] - X[:, e[1]] X[:, e[4]] - X[:, e[1]]]) / 6
                for e in eachcol(m.IEN)]
        @test all(>(0), vols)
        @test sum(vols) ≈ π * 30^2 * 40 rtol=0.02
        @test all(abs.(X[3, m.bottom_nodes] .- 4.685) .< 1e-9)
        @test all(abs(cylinder_sd(X[:, a]...)) < 1.0 for a in unique(vec(m.IEN_free[1:3, :])))
        cap = sum(norm(cross(X[:, f[2]] - X[:, f[1]], X[:, f[3]] - X[:, f[1]])) / 2
                  for f in eachcol(m.IEN_bottom))
        @test π * 29^2 < cap < π * 30^2
    end

    # noise dimples just under the flat top looked like leaks to a slice-by-slice check (0.3 voxel
    # above a voxel plane), and noise bubbles inside the material gave Gmsh extra closed surfaces
    @testset "noisy field: σ = $σ voxel, top at z = $top" for (σ, top) in ((0.1, 44.3), (0.3, 44.685))
        m = mesh_from_field(noisy_cylinder(σ; top)...; table_z=4.685, elem_size=6.0, basis_order=1)
        X = m.NodeList
        vols = [det([X[:, e[2]] - X[:, e[1]] X[:, e[3]] - X[:, e[1]] X[:, e[4]] - X[:, e[1]]]) / 6
                for e in eachcol(m.IEN)]
        @test all(>(0), vols)
        @test sum(vols) ≈ π * 30^2 * (top - 4.685) rtol=0.03
    end

    @testset "table on a voxel plane" begin
        m = mesh_from_field(tsdf_cylinder(tz=0.0)...; table_z=0.0, elem_size=6.0, basis_order=1)
        @test all(abs.(m.NodeList[3, m.bottom_nodes]) .< 1e-9)
    end

    @testset "Gmsh API path" begin
        m = withenv("PATH" => "/nonexistent") do
            mesh_from_field(tsdf_cylinder()...; table_z=4.685, elem_size=6.0, basis_order=1)
        end
        @test m isa MeshgridObserved && !isempty(m.IEN_bottom) && !isempty(m.IEN_free)
    end

    @testset "volume update on the observed mesh" begin
        m = observed[2]
        X = m.NodeList
        nodes = [a for a in unique(vec(m.IEN_free[1:3, :]))
                 if abs(hypot(X[1, a], X[2, a]) - 30) < 1 && 4.685 + 5 < X[3, a] < 4.685 + 35]
        normals = reduce(hcat, [X[1, a], X[2, a], 0.0] / hypot(X[1, a], X[2, a]) for a in nodes)
        λ, μ = lame_parameters(1.0, 0.3)
        mdl = LinearElasticity(mesh=m, λ=λ, μ=μ)
        u = volume_update!(mdl, nodes, normals, fill(0.5, length(nodes)); β_table=1e-3)
        @test all(abs(dot(u[:, a], normals[:, i]) - 0.5) < 1e-8 for (i, a) in enumerate(nodes))
        @test maximum(abs.(u[3, m.bottom_nodes])) < 1e-10
    end

    # [not decided] observed meshes for squeeze runs under a flat plate (Carreau/5)
    @testset "observed cylinder under a plate" begin
        phi, grid = tsdf_cylinder()
        mesh_u, mesh_p, mesh_x = observed_cylinder_meshes(phi, grid; table_z=4.685, elem_size=6.0)
        X, h = mesh_u.NodeList, mesh_u.h
        @test h ≈ 40 atol=0.05
        @test extrema(X[3, :]) == (0.0, h)
        # the groups are exactly the nodes `set_boundary_cond` finds by z == 0 and z == max z
        @test mesh_u.bottom_nodes == findall(==(0.0), X[3, :])
        @test mesh_u.top_nodes == findall(==(h), X[3, :])
        @test all(==(h), X[3, vec(mesh_u.IEN_top)]) && all(==(0.0), X[3, vec(mesh_u.IEN_bottom)])
        @test !isempty(mesh_u.IEN_sides)
        vols = [det([X[:, e[2]] - X[:, e[1]] X[:, e[3]] - X[:, e[1]] X[:, e[4]] - X[:, e[1]]]) / 6
                for e in eachcol(mesh_u.IEN)]
        @test all(>(0), vols)
        @test sum(vols) ≈ π * 30^2 * 40 rtol=0.02
        # velocity and geometry share nodes and tets; pressure is on their corners
        @test mesh_x.NodeList == X && mesh_x.IEN == mesh_u.IEN
        @test size(mesh_u.ID, 1) == 3 && size(mesh_x.ID, 1) == 1 && size(mesh_p.ID, 1) == 1
        @test mesh_p.NodeList[:, mesh_p.IEN] == X[:, mesh_u.IEN[1:4, :]]
        @test mesh_p.top_nodes == findall(==(h), mesh_p.NodeList[3, :])

        mdl = set_model(ObservedCylinder(phi, grid, 4.685), 6.0, [1.0], :Tet, 2, 3, :Tet, 1, 1, :Tet, 2)
        @test mdl isa Stokes && mdl.mesh_u.nNodes == mesh_u.nNodes
        @test_throws ArgumentError set_model(ObservedCylinder(phi, grid, 4.685), 6.0, [1.0],
                                             :Hex, 2, 3, :Hex, 1, 1, :Hex, 2)
    end

    # the plate goes at the median top height: a top that is not flat would lose what stands above it
    @testset "material above the plate is an error, not cut off" begin
        dome(x, y, z) = norm((x, y, z - 4.685)) - 20
        @test_throws ArgumentError observed_cylinder_meshes(tsdf_cylinder(Δ=0.5, nz=106, sd=dome)...;
                                                            table_z=4.685, elem_size=6.0)
    end

    # [not decided] free surface split at sharp edges, so Gmsh puts nodes on them instead of cutting across
    @testset "sharp-edge patches" begin
        # a dome (half sphere on the table) has no sharp edge on its free surface
        _, grid = tsdf_cylinder(Δ=0.5, nz=106)
        xs, ys, zs = _grid_centres(grid)
        dome = Float32[(z < 4.685) ? NaN : norm((x, y, z - 4.685)) - 20 for x in xs, y in ys, z in zs]
        V, T, cap = _field_surface(_close_field(dome, grid, 4.685)..., 4.685, 0.5)
        patch = _sharp_edge_patches(V, T, .!cap; feature_angle=60, radius=1.5, min_area=36.0)
        @test all(==(1), patch[.!cap]) && all(==(0), patch[cap])

        # the cylinder's free surface splits at the top rim into the top face and the side
        V, T, cap = _field_surface(_close_field(tsdf_cylinder(Δ=0.5, nz=106)..., 4.685)..., 4.685, 0.5)
        patch = _sharp_edge_patches(V, T, .!cap; feature_angle=60, radius=1.5, min_area=36.0)
        @test sort(unique(patch[.!cap])) == [1, 2]
        # away from the rims (the bevel's 45° triangles may join either side)
        c = [sum(V[:, T[:, t]]; dims=2) / 3 for t in axes(T, 2)]
        top = unique(patch[t] for t in axes(T, 2) if c[t][3] > 44.585 && hypot(c[t][1], c[t][2]) < 29)
        side = unique(patch[t] for t in axes(T, 2) if 10 < c[t][3] < 40)
        @test length(top) == 1 && length(side) == 1 && top != side
    end

    @testset "sharp-edge patches in the mesh" begin
        phi, grid = tsdf_cylinder(Δ=0.5, nz=106)
        rim = [[30cos(φ), 30sin(φ), 44.685] for φ in range(0, 2π, 721)[1:end-1]]
        # distance of the true rim to the mesh's free surface (corner nodes of its faces)
        function rim_gap(m)
            Y = m.NodeList   # not X: that would rebind the testset's X
            return maximum(minimum(norm(p - smearFEM._closest_on_triangle(p, Y[:, f[1]], Y[:, f[2]], Y[:, f[3]]))
                                   for f in eachcol(m.IEN_free)) for p in rim)
        end
        dir_off, dir_on = mktempdir(), mktempdir()
        off = mesh_from_field(phi, grid; table_z=4.685, elem_size=3.0, basis_order=1, out_dir=dir_off)
        on = mesh_from_field(phi, grid; table_z=4.685, elem_size=3.0, basis_order=1, out_dir=dir_on,
                             feature_angle=60)
        X = on.NodeList
        on_rim = [a for a in on.free_nodes if abs(hypot(X[1, a], X[2, a]) - 30) < 0.25 && abs(X[3, a] - 44.685) < 0.25]
        @test length(on_rim) >= 40          # ~ one node per 3 mm along a 188 mm rim
        @test rim_gap(on) < rim_gap(off) / 2
        # default sizing also refines along the new edges: +10–38 % nodes on Carreau/5, +19 % here in
        # some folders (Gmsh's mesh changes with the folder)
        @test abs(on.nNodes / off.nNodes - 1) < 0.4
        vols = [det([X[:, e[2]] - X[:, e[1]] X[:, e[3]] - X[:, e[1]] X[:, e[4]] - X[:, e[1]]]) / 6
                for e in eachcol(on.IEN)]
        @test all(>(0), vols)
        # off by default: the free surface stays one entity
        @test surface_entities(dir_off) == Set([1, 2])
        @test surface_entities(dir_on) == Set([1, 2, 3])
    end

    # [not decided] every boundary node on the camera observations (the zero crossings): faces, sharp
    # edges and corners, at any element size
    @testset "conforming to observations: one tet" begin
        tet10(C) = hcat(C, [(C[:, a] + C[:, b]) / 2 for (a, _, b) in sort(collect(_TET_EDGES), by=t -> t[2])]...)
        IEN = reshape(collect(1:10), 10, 1)
        # Tri6 faces as Gmsh gives them: corners, then the mid-nodes of edges 1-2, 2-3, 3-1
        mid(a, b) = only(m for (p, m, q) in _TET_EDGES if Set((p, q)) == Set((a, b)))
        tri6(a, b, c) = reshape([a, b, c, mid(a, b), mid(b, c), mid(c, a)], 6, 1)
        on_x0, on_y0, slanted = tri6(1, 3, 4), tri6(1, 2, 4), tri6(2, 3, 4)   # outward -x, -y, (1, 1, 1)
        C = [0.0 10 0 0; 0 0 10 0; 0 0 0 10]
        lattice(f, us, vs) = reduce(hcat, [f(u, v) for u in us for v in vs])

        # a face node moves along its face's normal only: a crease within reach does not pull it in
        n1, n2 = [-cosd(20), -sind(20), 0], [-cosd(20), sind(20), 0]   # 20° either side of -x
        q = [-0.5, 0.3, 10]                                             # on the crease
        crease = hcat(lattice((s, u) -> q + s * [-sind(20), cosd(20), 0] + [0, 0, u], -0.3:0.1:0, -0.2:0.1:0.2),
                      lattice((s, u) -> q + s * [sind(20), cosd(20), 0] + [0, 0, u], 0:0.1:0.3, -0.2:0.1:0.2))
        crease_N = hcat(repeat(n1, 1, 20), repeat(n2, 1, 20))
        X = tet10(C)
        _conform_to_observations!(X, IEN, [on_x0], Int[], crease, crease_N; delta=0.5)
        @test X[:, 4] ≈ [-0.5, 0, 10] atol=1e-9   # onto the crease would be y = 0.3
        @test X[:, 1:3] == C[:, 1:3]
        @test all(X[:, m] ≈ (X[:, a] + X[:, b]) / 2 for (a, m, b) in _TET_EDGES)   # straight edges follow

        # an edge node onto the edge: the planes x = -0.5 and y = -0.5; along the edge it stays
        P_x = lattice((y, z) -> [-0.5, y, z], -0.5:0.25:1, 9:0.25:11)
        P_y = lattice((x, z) -> [x, -0.5, z], -0.5:0.25:1, 9:0.25:11)
        edge, edge_N = hcat(P_x, P_y), hcat(repeat([-1.0, 0, 0], 1, 63), repeat([0.0, -1, 0], 1, 63))
        X = tet10(C)
        _conform_to_observations!(X, IEN, [on_x0, on_y0], Int[], edge, edge_N; delta=0.5)
        @test X[:, 4] ≈ [-0.5, -0.5, 10] atol=1e-9

        # a corner node onto the corner: and the plane x + y + z = 9.5 (normal (1, 1, 1))
        u, v = [1.0, -1, 0] / √2, [1.0, 1, -2] / √6
        P_s = lattice((a, b) -> [-0.5, -0.5, 10.5] + a * u + b * v, -1:0.25:1, -1:0.25:1)
        corner, corner_N = hcat(edge, P_s), hcat(edge_N, repeat([1.0, 1, 1] / √3, 1, 81))
        X = tet10(C)
        _conform_to_observations!(X, IEN, [on_x0, on_y0, slanted], Int[], corner, corner_N; delta=0.5)
        @test X[:, 4] ≈ [-0.5, -0.5, 10.5] atol=1e-9

        # a node on the plate (or the table) moves in its plane only
        X = tet10(C)
        _conform_to_observations!(X, IEN, [on_x0, on_y0, slanted], [4], corner, corner_N; delta=0.5)
        @test X[3, 4] == 10.0 && all(-0.5 .<= X[1:2, 4] .< -0.3)

        # a move that inverts the tet is halved until it does not ...
        below, below_N = lattice((x, y) -> [x, y, -0.5], -1:0.5:1, -1:0.5:1), repeat([0.0, 0, 1], 1, 25)
        X = tet10([0.0 10 0 0; 0 0 10 0; 0 0 0 1])
        r = _conform_to_observations!(X, IEN, [slanted], Int[], below, below_N; delta=1.0)
        @test X[:, 4] ≈ [0, 0, 0.25] atol=1e-12
        @test r.halved == 1
        # ... and undone when four halvings do not save it
        thin = [0.0 10 0 0; 0 0 10 0; 0 0 0 0.01]
        X = tet10(thin)
        r = _conform_to_observations!(X, IEN, [slanted], Int[], below, below_N; delta=1.0)
        @test X == tet10(thin) && r.undone == 1
    end

    @testset "conforming to observations: sharp box" begin
        _, grid = tsdf_cylinder(Δ=0.5, nz=80)
        xs, ys, zs = _grid_centres(grid)
        lo, hi = [-20.0, -15.0, 4.685], [20.0, 15.0, 34.685]
        box_sd(p) = let d = max.(lo .- p, p .- hi)
            norm(max.(d, 0)) + min(maximum(d), 0)
        end
        phi = Float32[let d = box_sd([x, y, z]); (z < 4.685 || d > 3 || d < -7) ? NaN : d end
                      for x in xs, y in ys, z in zs]
        # the box's 12 edges: along each axis k, one per pair of the other two coordinates
        edges = Tuple{Vector{Float64},Vector{Float64}}[]
        for k in 1:3, s in (lo, hi), t in (lo, hi)
            a = [i == k ? lo[i] : i == mod1(k + 1, 3) ? s[i] : t[i] for i in 1:3]
            push!(edges, (a, [i == k ? hi[i] : a[i] for i in 1:3]))
        end
        to_segment(p, a, b) = norm(p - a - clamp(dot(p - a, b - a) / sum(abs2, b - a), 0, 1) * (b - a))
        P, N = zero_crossings(phi, grid)
        P = P[:, vec(all(isfinite, N; dims=1))]
        to_edges = [minimum(to_segment(p, a, b) for (a, b) in edges) for p in eachcol(P)]
        near, far = to_edges .<= 1, to_edges .> 2

        off = mesh_from_field(phi, grid; table_z=4.685, elem_size=6.0)
        on = mesh_from_field(phi, grid; table_z=4.685, elem_size=6.0, conform=true)
        d_off, d_on = (surface_distances(m.NodeList, (m.IEN_free, m.IEN_bottom), eachcol(P)) for m in (off, on))
        @info "box: crossings ≤ 1 mm from an edge, p95 $(round(p95(d_off[near]), digits=3)) -> " *
              "$(round(p95(d_on[near]), digits=3)) mm; > 2 mm, p95 $(round(p95(d_off[far]), digits=3)) -> " *
              "$(round(p95(d_on[far]), digits=3)) mm"
        @test p95(d_on[near]) <= 0.25
        @test p95(d_on[near]) < p95(d_off[near]) / 3
        @test p95(d_on[far]) < 0.05
        @test no_inverted_tets(on.NodeList, on.IEN)
        @test_throws ArgumentError mesh_from_field(phi, grid; table_z=4.685, elem_size=6.0, conform=true,
                                                   curved_boundary=true)
    end

    @testset "conforming to observations: under a plate" begin
        phi, grid = tsdf_cylinder()
        dir = mktempdir()
        on = observed_cylinder_meshes(phi, grid; table_z=4.685, elem_size=6.0, out_dir=dir, conform=true)[1]
        X, h = on.NodeList, on.h
        before = gmsh_nodes(joinpath(dir, "observed_cylinder.msh"))
        before[3, :] .= clamp.(before[3, :] .- 4.685, 0.0, h)   # as the mesher: the table at z = 0
        # sizes from elem_size only: finer elements across the bevel fold when their nodes move to the rim
        @test occursin("uniform_size = 1;", read(joinpath(dir, "observed_cylinder.geo"), String))
        @test all(==(0.0), X[3, on.bottom_nodes]) && all(==(h), X[3, on.top_nodes])
        # table corner nodes off the side stay (unobserved); the mid-nodes next to the rim follow it
        cap = setdiff(unique(vec(on.IEN_bottom[1:3, :])), vec(on.IEN_sides))
        @test X[:, cap] == before[:, cap]
        @test no_inverted_tets(X, on.IEN)
        q_before, q_on = min_quality(before, on.IEN), min_quality(X, on.IEN)
        rim = [[30cos(φ), 30sin(φ), h] for φ in range(0, 2π, 361)[1:end-1]]
        gaps = [maximum(surface_distances(Y, (on.IEN_top, on.IEN_sides), rim)) for Y in (before, X)]
        @info "plate rim: largest gap $(round(gaps[1], digits=3)) -> $(round(gaps[2], digits=3)) mm; " *
              "worst tet quality $(round(q_before, digits=3)) -> $(round(q_on, digits=3))"
        @test q_on >= 0.8 * q_before
        @test gaps[2] < gaps[1] / 2
        @test_throws ArgumentError observed_cylinder_meshes(phi, grid; table_z=4.685, elem_size=6.0,
                                                            conform=true, curved_boundary=true)
        mdl = set_model(ObservedCylinder(phi, grid, 4.685, mktempdir(), false, false, true), 6.0, [1.0],
                        :Tet, 2, 3, :Tet, 1, 1, :Tet, 2)
        @test mdl.mesh_u.nNodes == on.nNodes
    end

    @testset "conforming to observations: smooth dome" begin
        _, grid = tsdf_cylinder(Δ=0.5, nz=106)
        xs, ys, zs = _grid_centres(grid)
        dome = Float32[(z < 4.685) ? NaN : norm((x, y, z - 4.685)) - 20 for x in xs, y in ys, z in zs]
        dir = mktempdir()
        on = mesh_from_field(dome, grid; table_z=4.685, elem_size=6.0, out_dir=dir, conform=true)
        before = gmsh_nodes(joinpath(dir, "observed.msh"))
        @test surface_entities(dir) == Set([1, 2])   # one patch: no sharp edge on the free surface
        # corner nodes away from the table (it meets the dome at a sharp edge) barely move
        away = filter(a -> on.NodeList[3, a] > 4.685 + 5, unique(vec(on.IEN_free[1:3, :])))
        shift = maximum(norm(on.NodeList[:, a] - before[:, a]) for a in away)
        P, _ = zero_crossings(dome, grid)
        P = P[:, P[3, :] .> 4.685 + 5]
        d_off, d_on = (surface_distances(Y, (on.IEN_free,), eachcol(P)) for Y in (before, on.NodeList))
        @info "dome: corner nodes shift ≤ $(round(shift, digits=4)) mm; crossings p95 " *
              "$(round(p95(d_off), digits=4)) -> $(round(p95(d_on), digits=4)) mm"
        @test shift < 0.1 * 0.5
        @test p95(d_on) < p95(d_off)
        # the table face's nodes stay on the table, the rim curve's Gmsh point nodes (in no surface
        # group) included: the crossings next to the rim have tilted normals
        table = unique(vec(on.IEN_bottom))
        @test on.NodeList[3, table] == before[3, table]
    end

    @testset "the mesh does not depend on the environment" begin
        # Gmsh's mesh changed with the environment it inherited: once initialised, Gmsh.jl appends to
        # PATH and sets PYTHONPATH, so the first mesh of a session differed from the later ones
        phi, grid = tsdf_cylinder()
        dir = mktempdir()
        mesh() = observed_cylinder_meshes(phi, grid; table_z=4.685, elem_size=6.0, out_dir=dir)[1]
        a = mesh()
        b = withenv(mesh, "PATH" => ENV["PATH"] * ":" * Sys.BINDIR, "PYTHONPATH" => "/x"^150)
        @test a.IEN == b.IEN
        @test a.NodeList == b.NodeList
    end

    @testset "conforming to observations: rim nodes stay on the planes" begin
        # a waisted side: the crossings at both rims have normals tilted away from the planes, so a rim
        # node free to leave a plane moves off it (not into it, where the clamp to [0, h] hides it)
        waisted(x, y, z) = max(hypot(x, y) - 30 + 2sin(π * (z - 4.685) / 40), 4.685 - z, z - 44.685)
        m = observed_cylinder_meshes(tsdf_cylinder(sd=waisted)...; table_z=4.685, elem_size=6.0, conform=true)[1]
        on_table, on_plate = unique(vec(m.IEN_bottom)), unique(vec(m.IEN_top))
        @test all(==(0.0), m.NodeList[3, on_table])
        @test all(==(m.h), m.NodeList[3, on_plate])
        @test on_table ⊆ m.bottom_nodes
        @test on_plate ⊆ m.top_nodes
    end

    # Gmsh's named groups took the tags 1, 2, … that surface.msh's entities also carried as physical
    # tags, and merged with them: Patch i held patches i and i + 1. Conform counts a node's patches
    @testset "patch groups: one face each" begin
        lblock(x, y, z) = min(cuboid_sd(x, y, z; lo=(-20, -15, 4.685), hi=(20, 15, 19.685)),
                              cuboid_sd(x, y, z; lo=(-20, -15, 4.685), hi=(0, 15, 34.685)))
        dir = mktempdir()
        mesh_from_field(tsdf_cylinder(Δ=0.5, nz=80, sd=lblock)...; table_z=4.685, elem_size=6.0, out_dir=dir,
                        feature_angle=60)
        n = length(surface_entities(dir)) - 1
        @test n == 7   # the block's faces off the table
        X, _, faces = smearFEM._get_mesh_data(joinpath(dir, "observed.msh");
                                              face_groups=["Free", ["Patch$i" for i in 1:n]...], node_set_groups=String[])
        corners(F) = sort([Tuple(sort(f[1:3])) for f in eachcol(F)])
        @test sort(vcat(corners.(faces[2:end])...)) == corners(faces[1])   # the patches split Free
        for F in faces[2:end]   # each one face of the block: its normal along an axis
            m = normalize(sum(cross(X[:, f[2]] - X[:, f[1]], X[:, f[3]] - X[:, f[1]]) for f in eachcol(F)))
            @test maximum(abs, m) > cosd(5)
        end
    end

    @testset "patch groups under a plate: Top holds only the plate" begin
        box(x, y, z) = cuboid_sd(x, y, z; lo=(-20, -15, 4.685), hi=(20, 15, 34.685))
        dir = mktempdir()
        m = observed_cylinder_meshes(tsdf_cylinder(Δ=0.5, nz=80, sd=box)...; table_z=4.685, elem_size=6.0,
                                     out_dir=dir, feature_angle=60)[1]
        # with two or more lateral patches, Top also held a lateral patch, which the mesher put on the plate
        before = gmsh_nodes(joinpath(dir, "observed_cylinder.msh"))
        @test all(abs.(before[3, unique(vec(m.IEN_top))] .- (4.685 + m.h)) .< 1e-3)
        @test no_inverted_tets(m.NodeList, m.IEN)
    end

    # [not decided] P2 mid-nodes on the observed surface: straight chords lose volume
    @testset "curved boundary" begin
        phi, grid = tsdf_cylinder()
        V_nom = π * 30^2 * 40
        err = Dict{Bool,Float64}()
        for curved in (false, true)
            mdl = set_model(ObservedCylinder(phi, grid, 4.685, mktempdir(), curved), 6.0, [1.0],
                            :Tet, 2, 3, :Tet, 1, 1, :Tet, 2)
            cache = smearFEM.StokesBasisCache(mdl)
            X, IEN = mdl.mesh_x.NodeList, mdl.mesh_x.IEN
            dets = [det(X[:, IEN[:, e]] * ΔN) for e in axes(IEN, 2) for ΔN in cache.bf_volume[6]]
            @test all(>(0), dets) || all(<(0), dets)
            # the plates stay flat: their nodes are exactly on z = 0 and z = h
            h = mdl.mesh_x.h
            @test all(==(h), X[3, vec(mdl.mesh_x.IEN_top)]) && all(==(0.0), X[3, vec(mdl.mesh_x.IEN_bottom)])
            err[curved] = abs(mesh_volume(mdl, cache) / V_nom - 1)
        end
        @test err[true] < err[false] / 2
        @test_throws ArgumentError mesh_from_field(phi, grid; table_z=4.685, elem_size=6.0, basis_order=1,
                                                   curved_boundary=true)
    end

    # [not decided] lattice: a BCC lattice of points inside, so the interior tets are all alike
    a_bcc = 3 * 6.0 / (1 + √3)   # cube edge whose BCC tets have mean edge 6.0 (2 edges a, 4 edges √3/2 a)

    @testset "lattice points" begin
        phi, grid = tsdf_cylinder()
        field, coords = _close_field(phi, grid, 4.685)
        V, T, _ = _field_surface(field, coords, 4.685, grid.delta)
        P = smearFEM._lattice_points(field, coords, V, T, 6.0)
        # inside, at least half an element from the surface (to within the marching-cubes surface's voxel)
        @test all(cylinder_sd(p...) <= -3.0 + 1.0 for p in eachcol(P))
        # a BCC lattice: every point's nearest neighbours at √3/2 a
        nn = [minimum(norm(P[:, j] - P[:, i]) for j in axes(P, 2) if j != i) for i in axes(P, 2)]
        @test all(isapprox.(nn, √3 / 2 * a_bcc; rtol=1e-9))
        # it fills the inner cylinder (3 mm in from every face) at 2 points per cube a³
        @test size(P, 2) ≈ π * 27^2 * 34 / (a_bcc^3 / 2) rtol=0.15
    end

    @testset "uniform interior from a lattice (conform = $conform)" for conform in (false, true)
        phi, grid = tsdf_cylinder()
        dir = mktempdir()
        m = mesh_from_field(phi, grid; table_z=4.685, elem_size=6.0, out_dir=dir, lattice=true, conform)
        X = m.NodeList
        field, coords = _close_field(phi, grid, 4.685)
        P = smearFEM._lattice_points(field, coords, _field_surface(field, coords, 4.685, grid.delta)[1:2]..., 6.0)
        lattice = smearFEM.KDTree(P)
        # lattice points with all 14 BCC neighbours (8 at √3/2 a, 6 at a) in the lattice: off its border
        deep = Set(i for i in axes(P, 2) if length(smearFEM.inrange(lattice, P[:, i], 1.01a_bcc)) == 15)
        point_of(v) = let (i, d) = smearFEM.knn(lattice, X[:, v], 1); d[1] < 1e-9 ? i[1] : 0 end
        on_surface = falses(size(X, 2))
        on_surface[vcat(vec(m.IEN_bottom), vec(m.IEN_free))] .= true
        interior = [e for e in axes(m.IEN, 2) if !any(on_surface[m.IEN[1:4, e]])]
        bcc(e) = isapprox(sort([norm(X[:, m.IEN[j, e]] - X[:, m.IEN[i, e]]) for i in 1:4 for j in i+1:4]),
                          vcat(fill(√3 / 2 * a_bcc, 4), a_bcc, a_bcc); rtol=1e-9)
        # the tets among such points are BCC tets: 4 edges √3/2 a, 2 edges a (mean edge = elem_size) ...
        among_deep = [e for e in interior if all(point_of(v) in deep for v in m.IEN[1:4, e])]
        @test length(among_deep) > 500   # 720 among 215 such points: the next check is not vacuous
        @test all(bcc, among_deep)
        # ... and most of the interior; at the lattice's border Gmsh joins its points across a cube face, and
        # adds a few points in the layer
        @test count(bcc, interior) > 0.9 * length(interior)
        @test no_inverted_tets(X, m.IEN)
        # sizes from elem_size only, as for conform: the surface's fine triangles would refine around the lattice
        conform || @test occursin("uniform_size = 1;", read(joinpath(dir, "observed.geo"), String))
    end

    @testset "no lattice by default" begin
        dir = mktempdir()
        mesh_from_field(tsdf_cylinder()...; table_z=4.685, elem_size=6.0, out_dir=dir, basis_order=1)
        @test !occursin("Point", read(joinpath(dir, "lattice.geo"), String))
    end
end
