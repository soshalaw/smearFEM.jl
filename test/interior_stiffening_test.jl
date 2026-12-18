# Quality-aware interior solve of the volume fill (plan claud_docs/plans/2026-12-14-stiffened-interior-solve.md,
# stage A): each element's stiffness is multiplied by its shape factor r^(-χ), so the elements that are
# already poor deform less and the healthy ones absorb the motion.

using smearFEM, LinearAlgebra, Test
include(joinpath(@__DIR__, "..", "experiments", "occlusion_fill", "sliver_fixture.jl"))
include(joinpath(@__DIR__, "field_helpers.jl"))

const SF = smearFEM

# the unit tet at the origin (a corner of a cube) and the regular tet inscribed in the cube [-1, 1]^3
const UNIT_TET = [0.0 1 0 0; 0 0 1 0; 0 0 0 1]
const REGULAR_TET = [1.0 1 -1 -1; 1 -1 1 -1; 1 -1 -1 1]

# n separate copies of `tet` (3 × 4) side by side, so every element has its own nodes
function separate_tets(tet, n; moved=nothing)
    corners = reduce(hcat, [tet .+ [3.0 * k, 0.0, 0.0] for k in 0:(n - 1)])
    tets = [Tuple(4(k - 1) .+ (1:4)) for k in 1:n]
    return tet10_mesh(corners, tets; moved=isnothing(moved) ? corners : moved).mesh
end

# the mean ratio of a tet by its edge lengths: 12 (3V)^(2/3) / Σ l², 1 for a regular tet. Independent of the
# Jacobian code under test.
function edge_mean_ratio(tet)
    V = abs(det(tet[:, 2:4] .- tet[:, 1])) / 6
    l2 = sum(sum(abs2, tet[:, i] - tet[:, j]) for i in 1:4 for j in i+1:4)
    return 12 * (3V)^(2 / 3) / l2
end

# the 14-point mean ratios of element e, from det and Frobenius norm of J = Xe G directly
function point_ratios(X, IEN, e, G14)
    return map(G14) do G
        J = X[:, IEN[:, e]] * G
        3 * abs(det(J))^(2 / 3) / sum(abs2, J)
    end
end

mean_drop(u, nodes) = -sum(u[3, nodes]) / length(nodes)
gradients() = SF._tet2_jacobian_gradients()
mesh_scale(mesh; χ, kwargs...) = SF._stiffening_scale(mesh.NodeList, mesh.IEN, gradients(), χ; kwargs...)

@testset "stiffened interior solve" begin
    G14 = gradients()
    slab_model() = tet10_mesh(slab_tets(3, 3, 2)...)

    @testset "S1 elem_scale reaches K, and nothing is today's K" begin
        mdl = slab_model()
        mesh = mdl.mesh
        sys = SF._cached_volume_system(mesh).sys
        assemble(; kwargs...) = (SF._assemble!(sys, mesh.NodeList, mesh.IEN, mdl.λ, mdl.μ, 0.0; kwargs...);
                                 copy(sys.K))
        K0 = assemble()
        @test assemble(; elem_scale=nothing) == K0
        @test assemble(; elem_scale=ones(mesh.ne)) == K0
        @test assemble(; elem_scale=fill(2.0, mesh.ne)) ≈ 2K0 rtol = 1e-14
        # one element stiffened: K changes, and only by that element's share
        s = ones(mesh.ne)
        s[3] = 5.0
        dK = assemble(; elem_scale=s) - K0
        @test norm(dK) > 0
        dofs3 = vec(3 .* (mesh.IEN[:, 3] .- 1) .+ (1:3)')
        outside = setdiff(1:size(K0, 1), dofs3)
        @test norm(dK[outside, :]) == 0 && norm(dK[:, outside]) == 0
        # the sensitivity matrix L is scaled with it
        SF._assemble!(sys, mesh.NodeList, mesh.IEN, mdl.λ, mdl.μ, 0.0; sensitivities=true)
        L0 = copy(sys.nz_L)
        SF._assemble!(sys, mesh.NodeList, mesh.IEN, mdl.λ, mdl.μ, 0.0; sensitivities=true,
                      elem_scale=fill(2.0, mesh.ne))
        @test sys.nz_L ≈ 2L0 rtol = 1e-14
    end

    @testset "S2 _stiffening_scale :shape" begin
        # a corner tet: its factor is the independent edge-length mean ratio to the power -χ
        mesh = separate_tets(UNIT_TET, 1)
        q = edge_mean_ratio(UNIT_TET)
        @test q ≈ 0.8399 atol = 1e-4
        for χ in (1.0, 2.0)
            @test only(mesh_scale(mesh; χ)) ≈ q^(-χ) rtol = 1e-12
        end
        # a regular tet needs no stiffening
        @test only(mesh_scale(separate_tets(REGULAR_TET, 1); χ=2.0)) ≈ 1.0 atol = 1e-12
        # χ = 0: all ones
        @test mesh_scale(slab_model().mesh; χ=0.0) == ones(slab_model().mesh.ne)
        # neither the size nor a uniform volume change moves it
        mdl = slab_model()
        X, IEN = mdl.mesh.NodeList, mdl.mesh.IEN
        base = SF._stiffening_scale(X, IEN, G14, 2.0)
        @test SF._stiffening_scale(2 .* X, IEN, G14, 2.0) ≈ base rtol = 1e-12
        @test SF._stiffening_scale(0.8 .* X, IEN, G14, 2.0) ≈ base rtol = 1e-12
        @test all(base .>= 1) && any(base .> 1.05)       # the Freudenthal tets are not regular
        # the worst of the 14 points counts, not the best: a curved element whose points differ
        Y = copy(X)
        e = 1
        m = IEN[7, e]                                    # a mid-node, moved off its chord
        Y[:, m] += [0.12, -0.1, 0.09]
        qs = point_ratios(Y, IEN, e, G14)
        @test maximum(qs) - minimum(qs) > 0.05
        s = SF._stiffening_scale(Y, IEN, G14, 2.0)
        @test s[e] ≈ minimum(qs)^(-2) rtol = 1e-12
        @test abs(s[e] - maximum(qs)^(-2)) > 0.05
        # an element away from the moved node is as before
        far = findfirst(f -> m ∉ view(IEN, :, f), axes(IEN, 2))
        @test s[far] == base[far]
    end

    @testset "S2 _stiffening_scale :global" begin
        # five unit tets; the last has half the volume (det J halves), so its Jmin is half the median
        halved = copy(UNIT_TET) * 2.0^(-1 / 3)
        corners = reduce(hcat, [UNIT_TET .+ [3.0 * k, 0.0, 0.0] for k in 0:3])
        corners = hcat(corners, halved .+ [12.0, 0.0, 0.0])
        mesh = tet10_mesh(corners, [Tuple(4(k - 1) .+ (1:4)) for k in 1:5]).mesh
        for χ in (1.0, 2.0)
            s = mesh_scale(mesh; χ, measure=:global)
            @test s[1:4] ≈ ones(4) atol = 1e-12
            @test s[5] ≈ 2.0^χ rtol = 1e-12
        end
        # an element larger than the median is never softened
        @test all(>=(1), SF._stiffening_scale(mesh.NodeList .* 1.0, mesh.IEN, G14, 2.0; measure=:global))
    end

    @testset "S3 inverted elements, no positive Jacobian, bad arguments" begin
        # five separate tets, the second and third turned inside out by mirroring one corner
        moved = reduce(hcat, [UNIT_TET .+ [3.0 * k, 0.0, 0.0] for k in 0:4])
        for k in (1, 2)
            moved[3, 4k + 4] *= -1
        end
        corners = reduce(hcat, [UNIT_TET .+ [3.0 * k, 0.0, 0.0] for k in 0:4])
        mesh = tet10_mesh(corners, [Tuple(4(k - 1) .+ (1:4)) for k in 1:5]; moved).mesh
        shape = mesh_scale(mesh; χ=2.0, cap=50.0)
        @test shape[2] == 50.0 && shape[3] == 50.0
        @test shape[[1, 4, 5]] ≈ fill(edge_mean_ratio(UNIT_TET)^-2, 3) rtol = 1e-12
        # a corner flipped through its face is not "healthy but different": the global measure also caps it
        glob = mesh_scale(mesh; χ=2.0, cap=50.0, measure=:global)
        @test glob[2:3] == [50.0, 50.0]
        @test glob[[1, 4, 5]] ≈ ones(3) atol = 1e-12
        # most elements inverted: the median is taken over the positive ones, so it stays finite
        big = UNIT_TET * 2
        corners = hcat(big, reduce(hcat, [UNIT_TET .+ [3.0 * k, 0.0, 0.0] for k in 1:4]))
        corners[:, 1:4] .+= [-10.0, 0.0, 0.0]
        moved = copy(corners)
        for k in 1:4
            moved[3, 4k + 4] *= -1
        end
        mesh = tet10_mesh(corners, [Tuple(4(k - 1) .+ (1:4)) for k in 1:5]; moved).mesh
        for measure in (:shape, :global)
            s = mesh_scale(mesh; χ=2.0, cap=50.0, measure)
            @test all(isfinite, s) && all(s .>= 1) && s[2:5] == fill(50.0, 4)
        end
        # no element with a positive Jacobian (all flat): :global falls back to ones with one warning
        flat = [0.0 1 0 1; 0 0 1 1; 0 0 0 0]
        mesh = separate_tets(flat, 3)
        s = @test_logs (:warn, r"no element") mesh_scale(mesh; χ=2.0, measure=:global)
        @test s == ones(3)
        @test mesh_scale(mesh; χ=2.0, cap=50.0) == fill(50.0, 3)      # :shape: flat is r = 0, capped
        # the factor never softens and never exceeds the cap
        @test all(1 .<= mesh_scale(slab_model().mesh; χ=40.0, cap=1e4) .<= 1e4)
        # the solve stays finite on a mesh with inverted elements (interior node 22 lifted through the top)
        corners, tets = slab_tets(3, 3, 2)
        lifted = copy(corners)
        lifted[3, 22] += 1.6
        mdl = tet10_mesh(corners, tets; moved=lifted)
        @test any(mesh_scale(mdl.mesh; χ=2.0) .== 1e4)
        nodes = unique(vec(mdl.mesh.IEN_free))
        U = [0.01 * sin(3a + i) for i in 1:3, a in nodes]
        u = SF._interior_solver(mdl, nodes; interior=:elastic, β_table=0.0, χ=2.0)(U)
        @test all(isfinite, u)
        @test u[1:2, nodes] ≈ U[1:2, :]
    end

    @testset "S3 the entry checks of volume_update!" begin
        gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
        match = NormalSearchCost(; reach=1.0, max_angle_deg=5.0)
        mdl = slab_model()
        run(m=mdl; kwargs...) = volume_update!(m, nothing; gate, match, nodes=[1, 2, 3], kwargs...)
        # a Tet4 mesh (the corners of the Tet10 slab)
        m10 = mdl.mesh
        m4 = MeshgridObserved(; NodeList=m10.NodeList[:, 1:maximum(m10.IEN[1:4, :])], IEN=m10.IEN[1:4, :],
                              IEN_free=m10.IEN_free[1:3, :], IEN_bottom=m10.IEN_bottom[1:3, :],
                              ID=SF._dof_ids(3, maximum(m10.IEN[1:4, :])), basis_order=1,
                              nNodes=maximum(m10.IEN[1:4, :]), ne=m10.ne)
        # monitor off, so only the stiffening's own check can throw
        @test_throws ArgumentError run(LinearElasticity(; mesh=m4, λ=1.0, μ=1.0); stiffen=1.0,
                                       quality_threshold=nothing)
        msg = try
            run(LinearElasticity(; mesh=m4, λ=1.0, μ=1.0); stiffen=1.0, quality_threshold=nothing)
            ""
        catch e
            sprint(showerror, e)
        end
        @test occursin("stiffen > 0 needs a Tet2 (10-node)", msg)
        @test_throws ArgumentError run(; stiffen=1.0, interior=:poisson)
        @test_throws ArgumentError run(; stiffen=-0.5)
        @test_throws ArgumentError run(; stiffen=1.0, stiffen_measure=:volume)
    end

    @testset "S4 a thin layer under a press is stiffened and holds its shape" begin
        # two layers of the 3 × 3 slab, the top one 0.1 thick, pressed down by 0.09 over the whole top face
        corners, tets = slab_tets(3, 3, 2)
        thin = copy(corners)
        thin[3, thin[3, :] .≈ -1.0] .= -0.1
        mdl() = tet10_mesh(corners, tets; moved=thin)
        top_layer(mesh) = [e for e in axes(mesh.IEN, 2) if maximum(mesh.NodeList[3, mesh.IEN[:, e]]) > -1e-9]
        function press(χ)
            m = mdl()
            # only the top face is prescribed (the sides are free), so the layer can shear where it wants
            nodes = [a for a in unique(vec(m.mesh.IEN_free)) if m.mesh.NodeList[3, a] > -1e-9]
            U = zeros(3, length(nodes))
            U[3, :] .= -0.09
            u = SF._interior_solver(m, nodes; interior=:elastic, β_table=0.0, χ)(U)
            Y = m.mesh.NodeList + u
            o = SF._orientation(m.mesh.NodeList, m.mesh.IEN, G14)
            q = SF._element_quality!(zeros(m.mesh.ne), nothing, Y, m.mesh.IEN, G14, G14, o)
            return (; q, thin=top_layer(m.mesh), u)
        end
        plain, stiff = press(0.0), press(2.0)
        @test minimum(stiff.q) > 0 && minimum(plain.q) > 0
        @test minimum(stiff.q[stiff.thin]) > minimum(plain.q[plain.thin]) + 1e-4
        # the thin layer took less of the press: the free nodes under it (level z = -0.1) moved down more
        mid = findall(a -> abs(mdl().mesh.NodeList[3, a] + 0.1) < 1e-9, 1:mdl().mesh.nNodes)
        interior_mid = [a for a in mid if !(a in unique(vec(mdl().mesh.IEN_free)))]
        @test !isempty(interior_mid)
        @test mean_drop(stiff.u, interior_mid) > mean_drop(plain.u, interior_mid)
    end

    @testset "S5 only ratios matter: scaling λ and μ together changes nothing" begin
        mdl(f) = (m = slab_model(); LinearElasticity(; mesh=m.mesh, λ=f * 1.0, μ=f * 0.7))
        a, b = mdl(1.0), mdl(30.0)
        nodes = unique(vec(a.mesh.IEN_free))
        U = [0.02 * sin(2a + i) for i in 1:3, a in nodes]
        ua = SF._interior_solver(a, nodes; interior=:elastic, β_table=0.0, χ=2.0)(U)
        ub = SF._interior_solver(b, nodes; interior=:elastic, β_table=0.0, χ=2.0)(U)
        @test norm(ua - ub) <= 1e-9 * norm(ua)
    end

    @testset "the fill passes χ and the measure through, curved or matched" begin
        gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
        match = NormalSearchCost(; reach=1.0, max_angle_deg=5.0)
        field = test_field((x, y, z) -> z + 0.1, (-1.0, -1.0, -1.5), (4.0, 4.0, 1.0), 0.25)
        step(; kwargs...) = volume_update!(sliver_slab(), field; gate, match, quality_threshold=nothing,
                                           kwargs...)
        for edges in (:matched, :curved)
            plain = step(; edges)
            stiff = step(; edges, stiffen=2.0)
            glob = step(; edges, stiffen=2.0, stiffen_measure=:global)
            @test all(isfinite, stiff.u) && all(isfinite, glob.u)
            @test norm(stiff.u - plain.u) > 1e-8 && norm(glob.u - stiff.u) > 1e-8
            @test step(; edges, stiffen=0.0).u == plain.u
        end
    end
end
