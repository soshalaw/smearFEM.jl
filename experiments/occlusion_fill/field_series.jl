# The fused field φ_s of every step as a ParaView series, next to a fill run's mesh series, so fill_view.py
# can draw the fused surface (φ_s = 0) and φ_s's level sets. Writes `<series>/vtkFiles/phi_<i>.vti` and
# `phi.pvd` (time i − 1 = step n, as fill.pvd), in mm on the voxel centres, point data phi (NaN: not
# observed) and count (views that saw the voxel). render_fill.jl calls `write_field_series` for new runs; as
# a script it adds the field to a run made before, from the same reconstruction (no new fill run).
#
# usage: julia --project=<repo> field_series.jl <recon.h5> <series_dir> [<series_dir> ...]
using smearFEM, WriteVTK

"""
    write_field_series(dir, recon; steps=length(recon.steps))

φ_s and the view count of the first `steps` steps of `recon` (`read_perception_steps`) as
`dir/vtkFiles/phi.pvd`.
"""
function write_field_series(dir, recon; steps=length(recon.steps))
    files = mkpath(joinpath(dir, "vtkFiles"))
    xs, ys, zs = smearFEM._grid_centres(recon.grid)
    paraview_collection(joinpath(files, "phi")) do pvd
        for (i, st) in enumerate(recon.steps[1:steps])
            st.n == i - 1 || throw(ArgumentError("step $i has n = $(st.n): the times would not be the n"))
            vtk_grid(joinpath(files, "phi_$i"), xs, ys, zs) do vtk
                vtk["phi", VTKPointData()] = st.phi
                vtk["count", VTKPointData()] = st.count
                pvd[i - 1] = vtk
            end
        end
    end
end

"""Number of steps in a series' `fill.pvd` (a stopped run has fewer than the recording)."""
series_steps(dir) = count(contains("<DataSet"), eachline(joinpath(dir, "vtkFiles", "fill.pvd")))

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 2 || error("usage: field_series.jl <recon.h5> <series_dir> [<series_dir> ...]")
    recon = read_perception_steps(ARGS[1])
    for dir in ARGS[2:end]
        write_field_series(dir, recon; steps=series_steps(dir))
        println(joinpath(dir, "vtkFiles", "phi.pvd"))
    end
end
