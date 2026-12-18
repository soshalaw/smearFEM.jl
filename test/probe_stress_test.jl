# Short version of experiments/stokes/probe_stress.jl: the rigid probe with the level-set contact update under force
# control in all three directions, on every stress-test mesh (cylinder and box, Gmsh Tet and structured Hex, an
# observed-style cylinder and two play-dough blobs meshed from analytic fields with a free top) and every probe shape,
# paper 1's extreme slips on probe and table, and the sensitivities on a blob against finite differences.
using smearFEM
using Test
using LinearAlgebra
using ReadVTK

include(joinpath(@__DIR__, "..", "experiments", "stokes", "probe_meshes.jl"))

function _stress_run(mesh, probe, R, frac; n=3, sensitivities=false)
    model, scene, x_p, _ = setup(mesh, probe, R, n, frac)
    kw = x_p === nothing ? (;) : (; x_p)
    return model, scene, kw, simulate_probe(model, scene, probe; kw..., sensitivities)
end

@testset "probe stress" begin
    @testset "$mesh" for mesh in MESHES
        SLIP[] = (βc=PAPER1.β, βb=PAPER1.β, F=PAPER1.F)
        for (pname, probe, R) in PROBES, (fname, frac) in FORCES[[1, 3]]
            _, _, _, res = _stress_run(mesh, probe, R, frac)
            P = res.probe_position
            @test length(res.velocity) == 3
            # the prescribed force in x, y, z (res.force rows) from the scene rows (z, x, y)
            @test maximum(abs.(res.force .- PAPER1.F .* frac[[2, 3, 1]])) <= 1e-9 * PAPER1.F
            @test abs(res.volume[end] / res.volume[1] - 1) < 1e-3
            @test !isempty(res.contact_nodes) && length(res.contact_nodes) >= length(res.contact_history[1])
            @test P[3, end] < P[3, 1]
            # a sideways force moves the probe that way (z-only drifts are tiny, or follow a lopsided blob)
            frac[2] != 0 && @test (P[1, end] - P[1, 1]) * frac[2] > 0
            frac[3] != 0 && @test (P[2, end] - P[2, 1]) * frac[3] > 0
        end
    end

    @testset "paper-1 slip extremes on probe and table" begin
        _, probe, R = _probe("sphere_R25")
        frac = _force("z_xy10")
        drift = Dict{Tuple{Float64,Float64},Float64}()
        for βc in (0.01, 1000.0), βb in (0.01, 1000.0)
            SLIP[] = (; βc, βb, F=f_ext(βc))
            _, _, _, res = _stress_run(:cyl_tet, probe, R, frac)
            @test maximum(abs.(res.force .- SLIP[].F .* frac[[2, 3, 1]])) <= 1e-9 * SLIP[].F
            drift[(βc, βb)] = norm(res.probe_position[1:2, end] - res.probe_position[1:2, 1])
            # a near-frictionless table lets the whole body slide under the sideways force
            βb == 0.01 && @test norm(res.probe_position[1:2, end] - res.probe_position[1:2, 1]) > 10.0
        end
        # on a sticky table the sideways drift is small, and a slippery probe slides further than a sticky one
        @test drift[(0.01, 0.01)] > 10 * drift[(0.01, 1000.0)]
        @test drift[(1000.0, 0.01)] > 10 * drift[(1000.0, 1000.0)]
        @test drift[(0.01, 1000.0)] > drift[(1000.0, 1000.0)]
        SLIP[] = (βc=PAPER1.β, βb=PAPER1.β, F=PAPER1.F)
    end

    @testset "sensitivities on a blob vs finite differences" begin
        SLIP[] = (βc=PAPER1.β, βb=PAPER1.β, F=PAPER1.F)
        _, probe, R = _probe("sphere_R25")
        model, scene, kw, res = _stress_run(:blob_dome, probe, R, _force("z_xy10"); n=4, sensitivities=true)
        S = res.sensitivity
        θ0 = (PAPER1.η, PAPER1.β, PAPER1.β)
        set!(j, v) = j == 1 ? (model.η = [v]) : j == 2 ? (scene.β_top = [v]) : (scene.β = [v])
        for j in 1:3
            ε = 1e-5 * θ0[j]
            rp, rm = map((θ0[j] + ε, θ0[j] - ε)) do v
                set!(j, v); simulate_probe(model, scene, probe; kw...)
            end
            set!(j, θ0[j])
            @test rp.contact_history == res.contact_history == rm.contact_history
            fd = (rp.pos3D[end] - rm.pos3D[end]) / 2ε
            @test norm(S.pos3D[end][:, :, j] - fd) <= 1e-5 * norm(fd)
            fdp = (rp.probe_position - rm.probe_position) / 2ε
            @test norm(S.probe_position[:, j, :] - fdp) <= 1e-5 * norm(fdp)
        end
    end
end

# Contact output (src/io/contact_output.jl): when each node joined, the faces the solver slips on, and their series.
@testset "contact output" begin
    @testset "contact_join_steps" begin
        res = (; contact_history=[[1, 2], [1, 2, 5], [1, 2, 5, 7]], contact_nodes=[1, 2, 5, 7, 9])
        @test contact_join_steps(res, 10) == [0, 0, -1, -1, 1, -1, 2, -1, 3, -1]
    end

    # the pool's faces are already in VTK order on these meshes, so the reordering is tested on scrambled faces
    @testset "edge nodes are sorted by their edge" begin
        tri = [0.0 1 0 0.5 0.5 0; 0 0 1 0 0.5 0.5; zeros(1, 6)]               # corners, then edges 12, 23, 31
        quad = [0.0 1 1 0 0.5 1 0.5 0 0.5; 0 0 1 1 0 0.5 1 0.5 0.5; zeros(1, 9)]  # edges 12, 23, 34, 41, centre
        for (X, scrambled) in ((tri, [1, 2, 3, 6, 4, 5]), (quad, [1, 2, 3, 4, 8, 5, 9, 6, 7]))
            face = collect(1:size(X, 2))[scrambled]
            order = smearFEM._vtk_face_order(face, X)
            @test face[order] == 1:size(X, 2)
        end
    end

    SLIP[] = (βc=PAPER1.β, βb=PAPER1.β, F=PAPER1.F)
    _, probe, R = _probe("sphere_R25")
    runs = Dict(m => _stress_run(m, probe, R, _force("z_xy10"); n=3) for m in (:cyl_tet, :cyl_hex, :blob_dome))

    @testset "the surface is the solver's slip faces: $mesh" for mesh in (:cyl_tet, :cyl_hex, :blob_dome)
        model, _, _, res = runs[mesh]
        in_end = falses(model.mesh_u.nNodes)
        in_end[res.contact_nodes] .= true
        faces = contact_surface(model, in_end)
        top = model.mesh_u.IEN_top
        n_top = count(f -> all(in_end[top[:, f]]), axes(top, 2))
        @test n_top == length(res.faces) && faces[:, 1:n_top] == top[:, res.faces]
        @test all(f -> all(in_end[faces[:, f]]), axes(faces, 2))
    end

    # VTK order at t = 0: every mid-node is nearest the midpoint of its own edge
    @testset "VTK node order: $mesh" for mesh in (:cyl_tet, :cyl_hex, :blob_dome)
        model = runs[mesh][1]
        X0 = model.mesh_x.initial_state
        faces = contact_surface(model, trues(model.mesh_u.nNodes))
        edges = Dict(6 => ((1, 2), (2, 3), (3, 1)), 9 => ((1, 2), (2, 3), (3, 4), (4, 1)))
        @test size(faces, 1) in (6, 9)
        for f in axes(faces, 2)
            c = [X0[:, k] for k in faces[:, f]]
            mids = [(c[a] + c[b]) / 2 for (a, b) in edges[size(faces, 1)]]
            for (j, m) in enumerate(mids)
                @test argmin([norm(c[size(faces, 1) == 6 ? 3 + j : 4 + j] - q) for q in mids]) == j
            end
        end
    end

    @testset "write_contact_series" begin
        model, _, _, res = runs[:cyl_tet]
        join_steps = contact_join_steps(res, model.mesh_u.nNodes)
        dir = mktempdir()
        pvd = write_contact_series(dir, model, res.pos3D[1:end-1], join_steps; dt=PAPER1.dt)
        vtk_dir = joinpath(dir, "vtkFiles")
        @test pvd == joinpath(vtk_dir, "contact.pvd") && isfile(joinpath(vtk_dir, "contact_nodes.pvd"))
        @test all(isfile(joinpath(vtk_dir, "contact_$i.vtu")) for i in 1:3)
        in_3 = 0 .<= join_steps .< 3
        faces3 = contact_surface(model, in_3)
        @test length(get_cells(VTKFile(joinpath(vtk_dir, "contact_3.vtu"))).types) == size(faces3, 2)
        pts = get_points(VTKFile(joinpath(vtk_dir, "contact_nodes_1.vtu")))
        @test size(pts, 2) == count(==(0), join_steps)
    end

    @testset "with_slip puts the default back (also after an error)" begin
        slip = (βc=0.01, βb=1000.0, F=8341.05)
        @test with_slip(() -> SLIP[], slip) == slip
        @test SLIP[] == DEFAULT_SLIP
        @test_throws ErrorException with_slip(() -> error("boom"), slip)
        @test SLIP[] == DEFAULT_SLIP
    end

    @testset "write_contact_series, hand-built join steps" begin
        model, _, _, res = runs[:cyl_tet]
        nn = model.mesh_u.nNodes
        all_faces = contact_surface(model, trues(nn))
        # three boundary faces that share no node: a joins at the start, b after step 1, c after step 2
        picked = Int[]
        for f in axes(all_faces, 2)
            all(isdisjoint(all_faces[:, f], all_faces[:, g]) for g in picked) && push!(picked, f)
            length(picked) == 3 && break
        end
        join_steps = fill(-1, nn)
        for (face, step) in zip(picked, (0, 1, 2))
            join_steps[all_faces[:, face]] .= step
        end
        k = size(all_faces, 1)                              # nodes per face
        dir = mktempdir()
        write_contact_series(dir, model, fill(res.pos3D[1], 4), join_steps; dt=1.0)
        vtk_dir = joinpath(dir, "vtkFiles")
        # entry i holds the nodes with 0 <= step < i: faces a | a, b | a, b, c | a, b, c
        for (i, nfaces) in enumerate((1, 2, 3, 3))
            cells = get_cells(VTKFile(joinpath(vtk_dir, "contact_$i.vtu"))).types
            pts = get_points(VTKFile(joinpath(vtk_dir, "contact_nodes_$i.vtu")))
            @test length(cells) == nfaces
            @test size(pts, 2) == nfaces * k
            joined = get_data(get_point_data(VTKFile(joinpath(vtk_dir, "contact_nodes_$i.vtu")))["joined"])
            @test count(==(1), joined) == (nfaces - 1) * k   # a was there from the start, the others joined
            cell_joined = get_data(get_cell_data(VTKFile(joinpath(vtk_dir, "contact_$i.vtu")))["joined"])
            @test count(==(1), cell_joined) == nfaces - 1
        end
        @test count("<DataSet", read(joinpath(vtk_dir, "contact.pvd"), String)) == 4

        @testset "a step with no contact: no points, no faces, no joined field" begin
            dir = mktempdir()
            write_contact_series(dir, model, fill(res.pos3D[1], 2), fill(-1, nn); dt=1.0)
            nodes = VTKFile(joinpath(dir, "vtkFiles", "contact_nodes_1.vtu"))
            @test size(get_points(nodes), 2) == 0
            @test !occursin("joined", read(joinpath(dir, "vtkFiles", "contact_nodes_1.vtu"), String))   # the view script tolerates this
            @test isempty(get_cells(VTKFile(joinpath(dir, "vtkFiles", "contact_1.vtu"))).types)
        end
    end
end
