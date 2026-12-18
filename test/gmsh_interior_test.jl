# retetrahedralize_interior! (plan claud_docs/plans/2026-12-11-gmsh-interior-remesh.md): the surface stays as it
# is, Gmsh fills the inside with valid tets, the per-node state follows, and volume_update!(; remesh=:gmsh)
# triggers on the worst mean ratio.

using smearFEM, LinearAlgebra, Random, Test
include(joinpath(@__DIR__, "..", "experiments", "occlusion_fill", "sliver_fixture.jl"))

const SF = smearFEM

# A cylinder standing on the table at z = tz as perception leaves it (see mesh_observed_test.jl)
function cylinder_field(; r=30.0, h=40.0, tz=4.685, Δ=1.0, μ=3.0, depth=7.0)
    n = round(Int, 36 / Δ)
    grid = PerceptionGrid([0.0, 0.0, 0.0], Δ, [n, n, 0], [2n + 1, 2n + 1, 53])
    xs, ys, zs = SF._grid_centres(grid)
    phi = Array{Float32}(undef, length(xs), length(ys), length(zs))
    for (i, x) in enumerate(xs), (j, y) in enumerate(ys), (k, z) in enumerate(zs)
        d = (hypot(x, y) - r, max(tz - z, z - (tz + h)))
        sd = norm(max.(d, 0)) + min(max(d...), 0)
        phi[i, j, k] = (z < tz || sd > μ || sd < -depth) ? NaN : sd
    end
    return phi, grid
end

# the boundary faces as sets of the positions of their six nodes
face_positions(mesh) = Set(Set(Tuple(mesh.NodeList[:, a]) for a in f.nodes) for f in SF._boundary_faces(mesh))

orientation_of(mesh) = SF._orientation(mesh.NodeList, mesh.IEN, get_volume_basis_functions(mesh)[2])

# worst mean ratio at the 14 points, and the number of elements the Bézier bound cannot certify
function validity(mesh)
    o = orientation_of(mesh)
    qs = zeros(mesh.ne)
    SF._element_quality!(zeros(mesh.ne), qs, mesh.NodeList, mesh.IEN, get_volume_basis_functions(mesh)[2],
                         SF._tet2_jacobian_gradients(), o)
    return (; worst=minimum(qs), n_bad=count(!(>(0)), qs), n_bezier=count(!(>(0)), SF._bezier_ratios(
        mesh.NodeList, mesh.IEN, o)))
end

function volume(mesh)
    _, G, w = get_volume_basis_functions(mesh)
    return mesh_volume(mesh.NodeList, mesh.IEN, G, w)
end

slab() = tet10_mesh(slab_tets(5, 5, 4)...)

# the 5 x 5 x 4 slab with its interior corners moved at random so that some tets invert
function tangled_slab()
    corners, tets = slab_tets(5, 5, 4)
    moved = copy(corners)
    rng = MersenneTwister(3)
    for k in 1:3, j in 1:4, i in 1:4
        moved[:, 1 + i + 6 * (j + 6k)] .+= 1.6 .* (rand(rng, 3) .- 0.5)
    end
    return tet10_mesh(corners, tets; moved)
end

# the same random moves with the wrong index: boundary corners move too, the surface crosses itself
function crossed_slab()
    corners, tets = slab_tets(5, 5, 4)
    moved = copy(corners)
    rng = MersenneTwister(3)
    for k in 1:3, j in 1:3, i in 1:3
        moved[:, 1 + i + 5 * (j + 5k)] .+= 1.6 .* (rand(rng, 3) .- 0.5)
    end
    return tet10_mesh(corners, tets; moved)
end

@testset "gmsh interior remesh" begin
    mdl_real = LinearElasticity(; mesh=mesh_from_field(cylinder_field()...; table_z=4.685, elem_size=6.0),
                                λ=1.0, μ=1.0)

    @testset "T1: boundary faces and surface node positions identical" begin
        for mdl in (deepcopy(mdl_real), slab())
            mesh = mdl.mesh
            faces, X = face_positions(mesh), copy(mesh.NodeList)
            surface = unique(vcat((f.nodes for f in SF._boundary_faces(mesh))...))
            r = retetrahedralize_interior!(mdl)
            @test face_positions(mesh) == faces
            @test mesh.NodeList[:, r.node_map[surface]] == X[:, surface]
            @test all(!iszero, r.node_map[surface]) && count(!iszero, r.node_map) == length(surface)
            @test mesh.nNodes == size(mesh.NodeList, 2) == length(surface) + length(r.added) && mesh.ne == size(mesh.IEN, 2)
            @test size(mesh.IEN, 1) == 10 && mesh.ID == SF._dof_ids(3, mesh.nNodes)
        end
    end

    @testset "T2: every element valid, also from a tangled interior" begin
        mdl = deepcopy(mdl_real)
        retetrahedralize_interior!(mdl)
        v = validity(mdl.mesh)
        @test v.n_bad == 0 && v.n_bezier == 0 && v.worst > 0.1

        tangled = tangled_slab()
        before = validity(tangled.mesh)
        @test before.n_bad > 0
        r = retetrahedralize_interior!(tangled)
        after = validity(tangled.mesh)
        @test after.n_bad == 0 && after.n_bezier == 0 && r.n_invalid == 0
        @test minimum(r.quality.qs) > 0
    end

    @testset "T3: enclosed volume unchanged, with a curved face too" begin
        mdl = deepcopy(mdl_real)
        V = volume(mdl.mesh)
        retetrahedralize_interior!(mdl)
        @test volume(mdl.mesh) ≈ V rtol=1e-9

        curved = slab()
        mesh = curved.mesh
        face = first(SF._boundary_faces(mesh))
        mesh.NodeList[3, face.nodes[5]] += 0.05            # one mid-node off its chord
        V = volume(mesh)
        retetrahedralize_interior!(curved)
        @test volume(curved.mesh) ≈ V rtol=1e-9
    end

    @testset "T4: initial_state and the stick state follow" begin
        A, b = [1.0 0.2 0.0; -0.1 0.9 0.3; 0.0 0.1 1.1], [1.0, -2.0, 0.5]
        mdl = slab()
        mesh = mdl.mesh
        mesh.initial_state = A * mesh.NodeList .+ b
        stick = StickState()
        stick.x0 = 2 .* mesh.NodeList
        stick.held = rand(MersenneTwister(1), Bool, mesh.nNodes)
        surface = unique(vcat((f.nodes for f in SF._boundary_faces(mesh))...))
        initial, held = mesh.initial_state[:, surface], stick.held[surface]
        r = retetrahedralize_interior!(mdl; stick)
        @test mesh.initial_state[:, r.node_map[surface]] == initial
        @test mesh.initial_state ≈ A * mesh.NodeList .+ b atol=1e-10
        @test stick.x0 ≈ 2 .* mesh.NodeList atol=1e-10
        @test stick.held[r.node_map[surface]] == held && !any(stick.held[r.added])
    end

    @testset "T5: volume_update! remeshes below gmsh_threshold, not above" begin
        phi, grid = cylinder_field()
        gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
        match = NormalSearchCost(; reach=10.0, max_angle_deg=5.0)
        run(threshold; remesh=:gmsh) = volume_update!(deepcopy(mdl_real), (; phi, grid); gate, match,
                                                      remesh, gmsh_threshold=threshold)
        none = run(0.0)
        @test none.worst_ratio > 0 && isnothing(none.topology) && none.topology_seconds == 0.0
        # the worst ratio decides: one threshold just below it, one just above
        @test isnothing(run(none.worst_ratio - 1e-6).topology)
        hit = run(none.worst_ratio + 1e-6)
        @test !isnothing(hit.topology) && hit.topology_seconds > 0 && hit.topology.n_invalid == 0
        # :smooth (default) is untouched by the new keywords
        smooth = run(0.2; remesh=:smooth)
        @test isnothing(smooth.worst_ratio) && isnothing(smooth.topology)
        @test_throws ArgumentError run(0.2; remesh=:other)
    end

    @testset "T6: an error when Gmsh does not keep the boundary" begin
        # the outer-face check on a tet set that is not the given triangles' closure
        # two tets glued on (1, 2, 3): the shared face is not an outer one
        @test SF._outer_faces([1 1; 2 2; 3 3; 4 5]) == Set(SF._key3(f...) for f in
              ((1, 2, 4), (1, 3, 4), (2, 3, 4), (1, 2, 5), (1, 3, 5), (2, 3, 5)))
        # a surface that is not closed: Gmsh cannot make a volume of it
        mdl = slab()
        mesh = mdl.mesh
        mesh.IEN_free = mesh.IEN_free[:, 2:end]
        X, IEN = copy(mesh.NodeList), copy(mesh.IEN)
        @test_throws Exception retetrahedralize_interior!(mdl)
        @test mesh.NodeList == X && mesh.IEN == IEN
        # Gmsh's own error on a surface that crosses itself, and the next remesh still works
        @test_throws ErrorException retetrahedralize_interior!(crossed_slab())
        again = slab()
        @test retetrahedralize_interior!(again).n_invalid == 0 && validity(again.mesh).n_bad == 0
        # not a Tet10 observed mesh
        @test_throws ArgumentError retetrahedralize_interior!(
            LinearElasticity(; mesh=meshgrid_cylinder(25.0, 40.0; element_shape=:Hex, basis_order=2, ne=3),
                             λ=1.0, μ=1.0))
    end
end
