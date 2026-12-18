# improve_slivers! (plan claud_docs/plans/2026-12-10-sliver-flips.md, rev 5): local flips that replace the
# elements whose corner mean ratio is low, with the boundary faces, the Tet10 mid-nodes, the caches and the
# mesh fields kept right.

using smearFEM, LinearAlgebra, ReadVTK, Test
include(joinpath(@__DIR__, "..", "experiments", "occlusion_fill", "sliver_fixture.jl"))
include(joinpath(@__DIR__, "field_helpers.jl"))

const SF = smearFEM

# a copy of what the mesh holds, to compare with after a call
snapshot(mesh) = (; NodeList=copy(mesh.NodeList), IEN=copy(mesh.IEN), IEN_free=copy(mesh.IEN_free),
                  IEN_bottom=copy(mesh.IEN_bottom), initial_state=copy(mesh.initial_state),
                  nNodes=mesh.nNodes)

corner_qualities(mesh) = [SF._corner_quality(mesh.NodeList, mesh.IEN, e, orientation(mesh))
                          for e in axes(mesh.IEN, 2)]

function slivers(mesh; threshold=0.2)
    return SF._slivers(mesh.NodeList, mesh.IEN, orientation(mesh), threshold)
end

# the boundary faces as sorted 6-node tuples, in the numbering `map` gives (identity by default)
face_set(mesh, map=identity) = Set(Tuple(sort(map(f.nodes))) for f in SF._boundary_faces(mesh))

# every tet as its sorted corners: the mesh up to orientation and numbering of the elements
tet_set(mesh) = Set(Tuple(sort(mesh.IEN[1:4, e])) for e in axes(mesh.IEN, 2))


# the boundary of the new tets equals the cavity's (as node triples), their volumes add up, all are right
# side out
function fills_cavity(st, move, checked)
    old = [SF._corners(st.IEN, e) for e in move.cavity]
    return SF._chain(old) == SF._chain(move.tets) &&
           isapprox(sum(SF._signed_volume(st.X, t) for t in move.tets),
                    sum(SF._signed_volume(st.X, t) for t in old); rtol=1e-12) &&
           all(t -> SF._tet_quality(st.X, t, st.o) > 0, move.tets) &&
           size(checked.cols, 2) == length(move.tets)
end

# corners (3 × n) of the 3 × 3 × 2 slab with node `a` moved by `d`
function slab_moved(a, d; reverse=false)
    corners, tets = slab_tets(3, 3, 2)
    moved = copy(corners)
    moved[:, a] .+= d
    return tet10_mesh(corners, tets; moved, reverse)
end

# corners (3 × n) of a 5 × 5 × 4 slab, with node `apex` moved towards the centroid of the three nodes `face`
# so that it keeps `frac` of its distance to it
function deep_slab_moved(apex, face, frac)
    corners, tets = slab_tets(5, 5, 4)
    moved = copy(corners)
    centre = sum(corners[:, face]; dims=2)[:] / 3
    moved[:, apex] = centre + frac * (corners[:, apex] - centre)
    return tet10_mesh(corners, tets; moved)
end

# the elements that hold all the nodes `ids` (as corners)
elements_with(mesh, ids) = [e for e in axes(mesh.IEN, 2) if all(a -> a in mesh.IEN[1:4, e], ids)]

# the nodes on the boundary faces, and how many corners of each element are among them
function surface_corner_counts(mesh)
    surf = falses(mesh.nNodes)
    foreach(f -> surf[f.nodes] .= true, SF._boundary_faces(mesh))
    return [count(a -> surf[a], mesh.IEN[1:4, e]) for e in axes(mesh.IEN, 2)], surf
end

@testset "sliver flips" begin
    @testset "T1: a 2-3 flip: volume kept, three valid tets, boundary faces unchanged" begin
        mdl = tet10_mesh(bipyramid(), [(4, 1, 2, 3), (5, 1, 2, 3)])
        st = flip_state(mdl)
        move = SF._flip23(st, 1, (1, 2, 3))
        @test move.kind == :flip23 && length(move.tets) == 3 && sort(move.cavity) == [1, 2]
        checked = SF._evaluate(st, move)
        @test !isnothing(checked) && fills_cavity(st, move, checked)
        # the six outer faces are the cavity's faces as node triples; the shared face is gone
        @test !((1, 2, 3) in keys(SF._chain(move.tets))) && length(SF._chain(move.tets)) == 6
        @test checked.cols[1:4, :] == reduce(hcat, collect.(move.tets))
        # the cavity's volume from its faces alone (divergence theorem) is the old tets' volume. The check
        # cannot fail on its own: with equal chains the tets' volumes equal this by identity (up to
        # round-off), so no fixture can be refused by it alone
        old = [SF._corners(st.IEN, e) for e in move.cavity]
        @test SF._chain_volume(st.X, SF._chain(old), zeros(3)) ≈ sum(SF._signed_volume(st.X, t) for t in old)
    end

    @testset "T1b: no move exists across a boundary face or round a boundary edge" begin
        st = flip_state(sliver_slab())
        @test all(isnothing(SF._flip23(st, only(st.face_tets[f]), f)) for f in st.boundary_faces)
        @test all(isnothing(SF._remove_edge(st, i, j)) for (i, j) in st.boundary_edges)
    end

    @testset "T2: a 3-2 flip: the reverse" begin
        mdl = tet10_mesh(bipyramid(), [(4, 5, 1, 2), (4, 5, 2, 3), (4, 5, 3, 1)])
        st = flip_state(mdl)
        move = SF._remove_edge(st, 4, 5)
        @test move.kind == :flip32 && length(move.tets) == 2 && sort(move.cavity) == [1, 2, 3]
        checked = SF._evaluate(st, move)
        @test !isnothing(checked) && fills_cavity(st, move, checked)
        @test length(SF._chain(move.tets)) == 6
        # a 2-3 on the result puts the edge back: the moves are each other's inverse
        back = SF._apply!(st, move, checked)
        two = SF._flip23(back, 1, (1, 2, 3))
        @test two.kind == :flip23 && length(two.tets) == 3
    end

    @testset "T3: edge removal on a ring of 5, convex and not" begin
        for reflex in (0, 4)
            mdl = ring_mesh(5; reflex)
            st = flip_state(mdl)
            move = SF._remove_edge(st, 6, 7)
            @test move.kind == :remove_edge && length(move.tets) == 6 && length(move.cavity) == 5
            checked = SF._evaluate(st, move)
            @test !isnothing(checked) && fills_cavity(st, move, checked)
            # a hole (one triangle's two tets left out) is refused: faces and volume do not match the cavity
            hole = SF._Move(:remove_edge, move.cavity, move.tets[3:end])
            @test isnothing(SF._evaluate(st, hole))
            if reflex != 0
                # the ear at the reflex corner, (3, 4, 5), lies outside the polygon: its tets are inside out
                polygon = [(1, 2, 3), (1, 3, 5), (3, 4, 5)]
                for σ in (1, -1)
                    tets = reduce(vcat, [[SF._oriented((6, i, m, j), σ), SF._oriented((7, i, m, j), -σ)]
                                         for (i, m, j) in polygon])
                    bad = SF._Move(:remove_edge, move.cavity, tets)
                    SF._chain(tets) == SF._chain([SF._corners(st.IEN, e) for e in move.cavity]) || continue
                    @test isnothing(SF._evaluate(st, bad))
                    @test any(t -> SF._tet_quality(st.X, t, st.o) <= 0, tets)
                end
            end
        end
    end

    @testset "T4: a surface sliver is flipped away, boundary faces and nodes unchanged" begin
        mdl = sliver_slab()
        mesh = mdl.mesh
        before = snapshot(mesh)
        ne_old = mesh.ne
        faces_before = SF._boundary_faces(mesh)
        @test length(slivers(mesh)) >= 1 && 0.05 < first(slivers(mesh)).second < 0.1
        @test all(>(0), corner_qualities(mesh))                    # valid before: the flips are for the layer
        r = improve_slivers!(mdl; threshold=0.2)
        @test r.flips >= 2 && r.slivers_left == 0 && isempty(slivers(mesh))
        @test face_set(mesh) == Set(Tuple(sort(r.node_map[f.nodes])) for f in faces_before)
        boundary = unique(vcat((f.nodes for f in faces_before)...))
        @test mesh.NodeList[:, r.node_map[boundary]] == before.NodeList[:, boundary]
        @test all(>(0), corner_qualities(mesh))
        q, qs = zeros(mesh.ne), zeros(mesh.ne)
        SF._element_quality!(q, qs, mesh.NodeList, mesh.IEN, get_volume_basis_functions(mesh)[2],
                             SF._tet2_jacobian_gradients(), 1.0)
        @test r.quality.q == q && r.quality.qs == qs
        @test length(r.elem_map) == mesh.ne && all(!isempty, r.elem_map)
        @test sort(unique(reduce(vcat, r.elem_map))) == 1:ne_old      # every old element is carried over
    end

    @testset "T4b: an edge-cap sliver (two boundary faces): only its interior faces are tried" begin
        mdl = slab_moved(15, (-0.3875, -0.2894, 0.5749))
        mesh = mdl.mesh
        faces_before = SF._boundary_faces(mesh)
        per_element = Dict(e => count(f -> f.element == e, faces_before) for e in axes(mesh.IEN, 2))
        cap = first(e for (e, _) in slivers(mesh) if per_element[e] == 2)
        st = flip_state(mdl)
        for f in faces_before
            f.element == cap && @test isnothing(SF._flip23(st, cap, SF._key3(f.corners...)))   # no neighbour
        end
        r = improve_slivers!(mdl)
        @test r.flips >= 1 && r.slivers_left == 0
        @test face_set(mesh) == Set(Tuple(sort(r.node_map[f.nodes])) for f in faces_before)
    end

    @testset "T4c: the same sliver on the mirror-image mesh gives the same result" begin
        corners, tets = slab_tets(3, 3, 2)
        moved = copy(corners); moved[:, 22] .+= (-0.0138, -0.0823, 0.8816)
        a, b = tet10_mesh(corners, tets; moved), tet10_mesh(corners, tets; moved, reverse=true)
        @test orientation(a.mesh) == 1.0 && orientation(b.mesh) == -1.0
        ra, rb = improve_slivers!(a), improve_slivers!(b)
        @test ra.flips == rb.flips >= 1 && ra.slivers_left == rb.slivers_left == 0
        @test tet_set(a.mesh) == tet_set(b.mesh)
        @test minimum(corner_qualities(a.mesh)) ≈ minimum(corner_qualities(b.mesh))
    end

    @testset "T4d: an already inverted surface sliver is repaired" begin
        mdl = slab_moved(37, (0.25, 0.83, -0.74))
        mesh = mdl.mesh
        @test minimum(corner_qualities(mesh)) < 0 && !isempty(slivers(mesh))
        r = improve_slivers!(mdl)
        @test r.flips >= 1 && r.slivers_left == 0
        @test all(>(0), corner_qualities(mesh))
    end

    @testset "T4e: a 2-3 flip whose new edge exists outside the cavity is refused" begin
        corners = hcat(bipyramid(), [3.0 3.0 4.0; 3.0 4.0 3.0; 3.0 3.0 3.0])
        plain = flip_state(tet10_mesh(bipyramid(), [(4, 1, 2, 3), (5, 1, 2, 3)]))
        @test !isnothing(SF._evaluate(plain, SF._flip23(plain, 1, (1, 2, 3))))
        mdl = tet10_mesh(corners, [(4, 1, 2, 3), (5, 1, 2, 3), (4, 5, 6, 7)])   # an edge 4-5 elsewhere
        st = flip_state(mdl)
        @test haskey(st.edge_tets, (4, 5))
        @test isnothing(SF._evaluate(st, SF._flip23(st, 1, (1, 2, 3))))
    end

    @testset "T5: Tet10: new mid-nodes at chord midpoints, removed ones gone, Bézier check holds" begin
        mdl = slab_moved(37, (0.25, 0.83, -0.74))
        mesh = mdl.mesh
        before = snapshot(mesh)
        r = improve_slivers!(mdl)
        @test !isempty(r.added) && count(iszero, r.node_map) >= 1
        edges = SF._tet_edges(mesh.IEN)
        for m in r.added
            a, b = edges[m]
            @test mesh.NodeList[:, m] ≈ (mesh.NodeList[:, a] + mesh.NodeList[:, b]) / 2 atol = 1e-14
        end
        # the removed edges' mid-nodes are not in the mesh any more
        @test mesh.nNodes == before.nNodes - count(iszero, r.node_map) + length(r.added)
        kept = findall(!iszero, r.node_map)
        @test mesh.NodeList[:, r.node_map[kept]] == before.NodeList[:, kept]
        @test all(>(0), SF._bezier_ratios(mesh.NodeList, mesh.IEN, orientation(mesh)))
        # every element still has its 6 mid-nodes on its own 6 edges, one node per edge in the whole mesh
        @test length(edges) == length(unique(vec(mesh.IEN[5:10, :])))
    end

    @testset "T6: caches" begin
        mdl = sliver_slab()
        mesh = mdl.mesh
        nodes = unique(vec(mesh.IEN_free))
        U = [0.01 * sin(3a + i) for i in 1:3, a in nodes]
        n_before = mesh.nNodes
        u_before = SF._interior_solver(mdl, nodes; interior=:elastic, β_table=0.0)(U)   # fills the cache
        @test haskey(SF._VOLUME_SYSTEMS, mesh)
        SF._SQUEEZE_PLATES[mesh] = SF.SqueezePlates(SF._VOLUME_SYSTEMS[mesh].sys, Int[], Int[])  # an observed
        # mesh never fills this one itself (it needs IEN_top)
        top_before = findall(>(-1e-9), mesh.NodeList[3, :])
        r = improve_slivers!(mdl)
        @test r.flips >= 1
        @test !haskey(SF._VOLUME_SYSTEMS, mesh) && !haskey(SF._SQUEEZE_PLATES, mesh)
        solved = SF._interior_solver(mdl, r.node_map[nodes], interior=:elastic, β_table=0.0)(U)
        fresh = MeshgridObserved(; NodeList=copy(mesh.NodeList), IEN=copy(mesh.IEN),
                                 IEN_free=copy(mesh.IEN_free), IEN_bottom=copy(mesh.IEN_bottom),
                                 ID=SF._dof_ids(3, mesh.nNodes), basis_order=2, nNodes=mesh.nNodes,
                                 ne=mesh.ne,
                                 bottom_nodes=copy(mesh.bottom_nodes), free_nodes=copy(mesh.free_nodes))
        fresh.initial_state = copy(mesh.initial_state)
        expected = SF._interior_solver(LinearElasticity(; mesh=fresh, λ=1.0, μ=1.0), r.node_map[nodes];
                                       interior=:elastic, β_table=0.0)(U)
        @test norm(solved - expected) <= 1e-10 * max(1.0, norm(expected))
        @test size(solved, 2) == mesh.nNodes && size(u_before, 2) == n_before
        # a full volume_update! step (the top pressed 0.1 down) after the flip equals the fresh mesh's
        field = test_field((x, y, z) -> z + 0.1, (-1.0, -1.0, -1.5), (4.0, 4.0, 1.0), 0.25)
        gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
        match = NormalSearchCost(; reach=1.0, max_angle_deg=5.0)
        top = r.node_map[top_before]
        step(model) = volume_update!(model, field; gate, match, nodes=top, quality_threshold=nothing)
        a = step(mdl)
        b = step(LinearElasticity(; mesh=fresh, λ=1.0, μ=1.0))
        @test any(a.v .== 1) && maximum(abs.(a.u)) > 0.05
        @test norm(a.u - b.u) <= 1e-10 * max(1.0, norm(b.u)) && a.v == b.v
        # a Stokes model cached before the flip is refused afterwards, whatever the cache holds
        model, scene = def_problem(Cylinder(25.0, 40.0), 6, 100.0, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, 100.0,
                                   -9518.61 * ones(10), "force", "constant", 1.0, 0.1; GMESH_MESH=false)
        @test SF._cached_squeeze_system(model, scene) === SF._cached_squeeze_system(model, scene)
        SF._TOPOLOGY_CHANGED[model.mesh_u] = true
        @test_throws ArgumentError SF._cached_squeeze_system(model, scene)
        # simulate_probe does not use the cache, so it needs the same refusal (guard at its entry)
        @test_throws ArgumentError SF.simulate_probe(model, scene, SF.FlatProbe())
        delete!(SF._TOPOLOGY_CHANGED, model.mesh_u)
        @test SF._cached_squeeze_system(model, scene) isa SF.SqueezeSystem
        # and one built on the flipped mesh
        @test_throws ArgumentError SF._cached_squeeze_system(Stokes(; mesh_x=mesh, mesh_u=mesh, mesh_p=mesh),
                                                             scene)
    end

    @testset "T7: the mesh's fields agree with the new IEN" begin
        mdl = slab_moved(37, (0.25, 0.83, -0.74))
        mesh = mdl.mesh
        old_nodes = mesh.nNodes
        r = improve_slivers!(mdl)
        @test mesh.nNodes == size(mesh.NodeList, 2) && mesh.ne == size(mesh.IEN, 2)
        @test mesh.ID == SF._dof_ids(3, mesh.nNodes)
        @test size(mesh.initial_state) == size(mesh.NodeList) && mesh.nNodes != old_nodes
        boundary = Set(Tuple(sort(f.nodes)) for f in SF._boundary_faces(mesh))
        faces = [Tuple(sort(c)) for M in (mesh.IEN_free, mesh.IEN_bottom) for c in eachcol(M)]
        @test all(in(boundary), faces) && length(faces) == length(boundary)
        @test all(in(vec(mesh.IEN_free)), mesh.free_nodes) && all(in(vec(mesh.IEN_bottom)), mesh.bottom_nodes)
        @test extrema(mesh.IEN) == (1, mesh.nNodes) && length(unique(vec(mesh.IEN))) == mesh.nNodes
        # initial_state: kept nodes keep theirs, added ones are at the middle of the initial corners
        edges = SF._tet_edges(mesh.IEN)
        for m in r.added
            a, b = edges[m]
            @test mesh.initial_state[:, m] ≈ (mesh.initial_state[:, a] + mesh.initial_state[:, b]) / 2
        end
    end

    @testset "T8: StickState follows its nodes through the compaction" begin
        mdl = slab_moved(37, (0.25, 0.83, -0.74))
        mesh = mdl.mesh
        stick = StickState()
        stick.x0 = mesh.NodeList .+ reshape([0.1, 0.2, 0.3], 3, 1) .* sin.(1:mesh.nNodes)'
        stick.held = BitVector(isodd(a) for a in 1:mesh.nNodes)
        x0, held = copy(stick.x0), copy(stick.held)
        r = improve_slivers!(mdl; stick)
        @test count(iszero, r.node_map) >= 1
        kept = findall(!iszero, r.node_map)
        @test stick.x0[:, r.node_map[kept]] == x0[:, kept] && stick.held[r.node_map[kept]] == held[kept]
        @test size(stick.x0, 2) == mesh.nNodes && length(stick.held) == mesh.nNodes
        edges = SF._tet_edges(mesh.IEN)
        for m in r.added
            a, b = edges[m]
            @test stick.x0[:, m] ≈ (stick.x0[:, a] + stick.x0[:, b]) / 2 && !stick.held[m]
        end
        # outside a contact (x0 empty) nothing is touched
        idle = StickState()
        improve_slivers!(slab_moved(37, (0.25, 0.83, -0.74)); stick=idle)
        @test isempty(idle.x0) && isempty(idle.held)
    end

    @testset "T9: write_scene takes one IEN per step; render_fill's write_series follows" begin
        mdl = slab_moved(15, (-0.3875, -0.2894, 0.5749))        # one 2-3 flip: one element more
        mesh = mdl.mesh
        X1, IEN1 = copy(mesh.NodeList), copy(mesh.IEN)
        improve_slivers!(mdl)
        X2, IEN2 = copy(mesh.NodeList), copy(mesh.IEN)
        @test size(IEN1, 2) != size(IEN2, 2)
        dir = mktempdir()
        write_scene(dir, [X1, X2], [IEN1, IEN2], 3, nothing; element_shape=:Tet, basis_order=2, name="s",
                    point_fields=(; v=[X1[1, :], X2[1, :]]),
                    cell_fields=(; element=[collect(axes(IEN1, 2)), collect(axes(IEN2, 2))]))
        for (i, (X, IEN)) in enumerate(((X1, IEN1), (X2, IEN2)))
            vtk = VTKFile(joinpath(dir, "vtkFiles", "s_$i.vtu"))
            @test get_points(vtk) == X && reshape(get_cells(vtk).connectivity, 10, :) == IEN
            @test get_data(get_cell_data(vtk)["element"]) == collect(axes(IEN, 2))
        end
        # one IEN for every step, as before
        write_scene(dir, [X1, X1], IEN1, 3, nothing; element_shape=:Tet, basis_order=2, name="one")
        @test reshape(get_cells(VTKFile(joinpath(dir, "vtkFiles", "one_2.vtu"))).connectivity, 10, :) == IEN1

        # render_fill.jl's write_series on a scene with a flip
        RF = Module(:RenderFill)
        Core.eval(RF, :(include(path) = Base.include($RF, path)))
        Base.include(RF, joinpath(@__DIR__, "..", "experiments", "occlusion_fill", "render_fill.jl"))
        scene = map(((X1, IEN1), (X2, IEN2))) do (X, IEN)
            n = size(IEN, 2)
            quality = (; q=fill(0.5, n), q14=fill(0.4, n), bezier=fill(1.0, n))
            RF._scene_step(X, X, X, Int[], Float64[], quality,
                           RF._guard(n, (; bad=Int[1]), nothing, [[e] for e in 1:n]), IEN)
        end
        no_points = (; points=zeros(3, 0), normals=zeros(3, 0))
        steps = [(; n=0, no_points...), (; n=1, no_points...)]
        out = mktempdir()
        RF.write_series(out, scene, steps)
        for (i, IEN) in enumerate((IEN1, IEN2))
            vtk = VTKFile(joinpath(out, "vtkFiles", "fill_$i.vtu"))
            cells, cell = get_cells(vtk), get_cell_data(vtk)
            @test length(cells.types) == size(IEN, 2) && reshape(cells.connectivity, 10, :) == IEN
            @test length(get_data(cell["guard"])) == length(get_data(cell["element"])) == size(IEN, 2)
        end
    end

    @testset "T10: no sliver: the mesh is untouched and its caches stay" begin
        corners, tets = slab_tets(3, 3, 2)
        mdl = tet10_mesh(corners, tets)
        mesh = mdl.mesh
        before = snapshot(mesh)
        SF._cached_volume_system(mesh)
        r = improve_slivers!(mdl)
        @test r.flips == 0 && r.slivers_left == 0 && isnothing(r.node_map) && isempty(r.added)
        @test isnothing(r.quality) && isnothing(r.elem_map)
        @test mesh.NodeList == before.NodeList && mesh.IEN == before.IEN && mesh.nNodes == before.nNodes
        @test haskey(SF._VOLUME_SYSTEMS, mesh) && !haskey(SF._TOPOLOGY_CHANGED, mesh)
        @test SF._remap_nodes(before.NodeList, r, mesh) === before.NodeList
    end

    @testset "T11: no move helps: reported, mesh untouched" begin
        mdl = slab_moved(22, (0.0, 0.0, 1.0))            # flat in the surface plane: no flip is valid
        mesh = mdl.mesh
        before = snapshot(mesh)
        SF._cached_volume_system(mesh)
        r = improve_slivers!(mdl)
        @test r.flips == 0 && r.slivers_left >= 1 && isnothing(r.node_map)
        @test mesh.NodeList == before.NodeList && mesh.IEN == before.IEN
        @test haskey(SF._VOLUME_SYSTEMS, mesh)
    end

    @testset "T12: entry checks" begin
        mesh = meshgrid_cylinder(25.0, 40.0; element_shape=:Hex, basis_order=2, ne=3)
        cylinder = LinearElasticity(; mesh, λ=1.0, μ=1.0)
        @test_throws ArgumentError improve_slivers!(cylinder)
        tet4 = sliver_slab()
        tet4.mesh.IEN = tet4.mesh.IEN[1:4, :]
        tet4.mesh.basis_order = 1
        @test_throws ArgumentError improve_slivers!(tet4)
        @test_throws ArgumentError improve_slivers!(sliver_slab(); threshold=0.0)
        @test_throws ArgumentError improve_slivers!(sliver_slab(); flip_rounds=0)
    end

    @testset "T14: the guard's verdict for a new element is the worst of the ones it replaces" begin
        RF = Module(:RenderFillGuard)
        Core.eval(RF, :(include(path) = Base.include($RF, path)))
        Base.include(RF, joinpath(@__DIR__, "..", "experiments", "occlusion_fill", "render_fill.jl"))
        @test RF._guard(3, (; bad=[2]), nothing, [[1, 2], [3]]) == [1, 0]
        @test RF._guard(3, (; bad=[2]), (; unresolved=[3]), [[1, 2], [3]]) == [1, 2]
        @test RF._guard(3, (; bad=[2]), nothing) == [0, 1, 0]
    end

    @testset "T13: per-node arrays that grow get their corners' midpoints" begin
        mdl = slab_moved(37, (0.25, 0.83, -0.74))
        mesh = mdl.mesh
        X_before = mesh.NodeList .+ 0.01 .* sin.(1:mesh.nNodes)'
        X0 = copy(mesh.NodeList)
        r = improve_slivers!(mdl)
        edges = SF._tet_edges(mesh.IEN)
        for A in (X_before, X0)
            B = SF._remap_nodes(A, r, mesh)
            @test size(B) == size(mesh.NodeList) && !isempty(r.added)
            kept = findall(!iszero, r.node_map)
            @test B[:, r.node_map[kept]] == A[:, kept]
            for m in r.added
                a, b = edges[m]
                @test B[:, m] ≈ (B[:, a] + B[:, b]) / 2
            end
        end
    end

    @testset "T15: an interior sliver (no node on the surface) is found and flipped, boundary untouched" begin
        mdl = deep_slab_moved(88, [45, 51, 87], 0.02)
        mesh = mdl.mesh
        before = snapshot(mesh)
        faces_before = SF._boundary_faces(mesh)
        counts, _ = surface_corner_counts(mesh)
        e = only(elements_with(mesh, [45, 51, 87, 88]))
        @test counts[e] == 0 && !any(f -> f.element == e, faces_before)
        q0 = corner_qualities(mesh)
        @test 0 < q0[e] < 0.2 && e in first.(slivers(mesh))
        r = improve_slivers!(mdl)
        @test r.flips >= 1 && r.slivers_left == 0 && isempty(slivers(mesh))
        @test !(Tuple(sort([45, 51, 87, 88])) in tet_set(mesh))
        @test all(>(0.2), corner_qualities(mesh))
        @test face_set(mesh) == Set(Tuple(sort(r.node_map[f.nodes])) for f in faces_before)
        boundary = unique(vcat((f.nodes for f in faces_before)...))
        @test mesh.NodeList[:, r.node_map[boundary]] == before.NodeList[:, boundary]
    end

    @testset "T16: one surface corner pushed towards its inner face: fixed by a flip before it inverts" begin
        mdl = deep_slab_moved(161, [118, 119, 125], 0.02)
        mesh = mdl.mesh
        faces_before = SF._boundary_faces(mesh)
        counts, surf = surface_corner_counts(mesh)
        e = only(elements_with(mesh, [118, 119, 125, 161]))
        @test counts[e] == 1 && surf[161] && !any(f -> f.element == e, faces_before)
        q0 = corner_qualities(mesh)
        @test 0 < q0[e] < 0.2 && e in first.(slivers(mesh))
        before = snapshot(mesh)
        r = improve_slivers!(mdl)
        @test r.flips >= 1 && r.slivers_left == 0
        @test !(Tuple(sort([118, 119, 125, 161])) in tet_set(mesh))
        @test all(>(0.2), corner_qualities(mesh))
        @test face_set(mesh) == Set(Tuple(sort(r.node_map[f.nodes])) for f in faces_before)
        boundary = unique(vcat((f.nodes for f in faces_before)...))
        @test mesh.NodeList[:, r.node_map[boundary]] == before.NodeList[:, boundary]
    end

    @testset "T17: the trigger's value is the acceptance measure, for every element" begin
        for mdl in (deep_slab_moved(161, [118, 119, 125], 0.02), slab_moved(37, (0.25, 0.83, -0.74)),
                    sliver_slab())
            mesh = mdl.mesh
            o = orientation(mesh)
            found = Dict(slivers(mesh; threshold=Inf))
            @test sort(collect(keys(found))) == collect(axes(mesh.IEN, 2))
            @test all(e -> found[e] == SF._corner_quality(mesh.NodeList, mesh.IEN, e, o), axes(mesh.IEN, 2))
            @test all(e -> found[e] == SF._tet_quality(mesh.NodeList, SF._corners(mesh.IEN, e), o),
                      axes(mesh.IEN, 2))
            below = slivers(mesh)
            @test issorted(last.(below)) && all(<(0.2), last.(below))
            @test Set(first.(below)) == Set(e for (e, q) in found if q < 0.2)
        end
    end
end
