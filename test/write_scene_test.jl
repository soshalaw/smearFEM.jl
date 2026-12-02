using smearFEM
using ReadVTK
using Test

include(joinpath(@__DIR__, "data", "write_scene", "two_tets.jl"))

vtk_file(dir, file) = joinpath(dir, "vtkFiles", file)
const VTK_VERTEX, VTK_LAGRANGE_TETRAHEDRON = 1, 71    # VTK's cell type numbers

@testset "ParaView series (write_scene, write_point_series)" begin
    nodes, IEN, p = two_steps()

    @testset "today's calls write the same files, byte for byte" begin
        dir = mktempdir()
        write_scene(dir, nodes, IEN, 3, p; element_shape=:Tet, basis_order=2)
        # written by make_fixture.jl with write_scene as it was before the keywords (9bbf4f8)
        reference = joinpath(@__DIR__, "data", "write_scene", "reference")
        for file in ("displacement.pvd", "timestep_1.vtu", "timestep_2.vtu")
            @test read(vtk_file(dir, file)) == read(joinpath(reference, file))
        end
    end

    @testset "point and cell fields over two steps come back" begin
        dir = mktempdir()
        move = [X - nodes[1] for X in nodes]                       # 3 × nNodes per step
        quality = [[0.9, 0.8], [0.7, -0.1]]
        guard = [[0, 0], [1, 2]]
        write_scene(dir, nodes, IEN, 3, nothing; element_shape=:Tet, basis_order=2, name="fill",
                    point_fields=(; v=p, move), cell_fields=(; quality, guard))
        @test PVDFile(vtk_file(dir, "fill.pvd")).timesteps == [0.0, 1.0]
        for i in 1:2
            vtk = VTKFile(vtk_file(dir, "fill_$i.vtu"))
            @test get_points(vtk) == nodes[i]
            cells = get_cells(vtk)
            @test all(==(VTK_LAGRANGE_TETRAHEDRON), cells.types)
            @test reshape(cells.connectivity, 10, :) == IEN
            point, cell = get_point_data(vtk), get_cell_data(vtk)
            @test sort(collect(keys(point))) == ["move", "v"]          # no "p" without fields
            @test get_data(point["v"]) == p[i] && get_data(point["move"]) == move[i]
            @test get_data(cell["quality"]) == quality[i] && get_data(cell["guard"]) == guard[i]
        end
    end

    @testset "an element inside out at a corner only is written <= 0 at the 14 points" begin
        X, IEN = two_tets()
        Y = copy(X)
        Y[:, 6] = X[:, 1] + 0.85 * (X[:, 2] - X[:, 1])   # edge (1, 2)'s mid-node past 3/4: corner 2 folds
        Gs = smearFEM._tet2_jacobian_gradients()          # corners, mid-edges, then the 4 quadrature points
        at_quadrature = mesh_quality(Y, IEN, Gs[11:14]).mean_ratio
        at_14 = mesh_quality(Y, IEN, Gs).mean_ratio
        dir = mktempdir()
        write_scene(dir, [Y], IEN, 3, nothing; element_shape=:Tet, basis_order=2, name="fold",
                    cell_fields=(; mean_ratio=[at_quadrature], mean_ratio_14=[at_14]))
        cell = get_cell_data(VTKFile(vtk_file(dir, "fold_1.vtu")))
        @test get_data(cell["mean_ratio"])[1] > 0          # the check the runs had sees nothing
        @test get_data(cell["mean_ratio_14"])[1] <= 0      # the guard's check sees the fold
        @test all(>(0), get_data(cell["mean_ratio_14"])[2:end])
    end

    @testset "write_point_series keeps every step, an empty one too" begin
        dir = mktempdir()
        points = [rand(3, 4), zeros(3, 0), rand(3, 2)]
        normals = [rand(3, 4), zeros(3, 0), rand(3, 2)]
        write_point_series(dir, points, normals)
        @test PVDFile(vtk_file(dir, "crossings.pvd")).timesteps == [0.0, 1.0, 2.0]
        for i in 1:3
            vtk = VTKFile(vtk_file(dir, "crossings_$i.vtu"))
            @test size(get_points(vtk), 2) == size(points[i], 2)
            if !isempty(points[i])
                @test get_points(vtk) == points[i]
                @test get_data(get_point_data(vtk)["normal"]) == normals[i]
                @test all(==(VTK_VERTEX), get_cells(vtk).types)
            end
        end
    end
end
