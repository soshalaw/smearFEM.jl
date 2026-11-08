# [not decided] The observed mesh on the paper-1 mesh-convergence case, overlaid on the template meshes.
#
# Reuses experiments/convergence_analysis/forward_convergence.jl: `mesh_convergence_analysis(; field_h5)`
# runs the observed series (finished sizes are reused), and its plotting helpers overlay three series:
# Hex2 (paper 1; its CSVs sit at the mesh_convergence_analysis root), the Tet2 template cylinder
# (`Tet2/`) and the observed Tet2 mesh (`Tet2_observed/`). The field must be of the same cylinder
# (r 25, h 40; e.g. Carreau/5, whose step 0 is undeformed).
#
# usage: SMEAR_DATA_DIR=<SMEAR-DataFiles/Data> julia -O3 --project=<repo> observed_convergence.jl \
#        [<field.h5> [nz ...]]    (no field: only plot the series already on disk)
include(joinpath(@__DIR__, "..", "convergence_analysis", "forward_convergence.jl"))

"""
    plot_hex_tet_observed(; root, plot_path)

Overlay the Hex2, Tet2 and observed Tet2 mesh-convergence series: the four comparison figures of
`compare_tet_hex_mesh_convergence` and `convergence_comparison.csv`. A missing series is skipped.
"""
function plot_hex_tet_observed(; root::String=conv_path("mesh_convergence_analysis"),
                               plot_path::String=joinpath(root, "comparison_hex_tet_observed"))
    dirs = ["Hex2" => root, "Tet2" => joinpath(root, "Tet2"),
            "Tet2_observed" => joinpath(root, "Tet2_observed")]
    series = Pair{String,NamedTuple}[]
    for (name, dir) in dirs
        data = _read_convergence_series(dir)
        isnothing(data) ? (@warn "No convergence series for $name in $dir, skipping") :
                          push!(series, name => data)
    end
    set_file(plot_path)
    h_label = "Effective element size (h)"
    figures = (
        ("radius_convergence_comparison.pdf",
         _overlay_panel(series, d->d.h, d->d.δr, h_label, "Relative RMSE")),
        ("height_convergence_comparison.pdf",
         _overlay_panel(series, d->d.h, d->d.δh, h_label, "Relative Absolute Error (RAE)")),
        ("cost_vs_elem_size_comparison.pdf",
         _overlay_panel(series, d->d.h, d->d.t, h_label, "Time per step (ms)")),
        ("radius_error_vs_cost_comparison.pdf",
         _overlay_panel(series, d->d.t, d->d.δr, "Time per step (ms)", "Relative RMSE")),
    )
    for (filename, plt) in figures
        Plots.savefig(plt, joinpath(plot_path, filename))
    end
    table = ["shape" "h_eff" "height_error" "radius_error" "ms_per_step"]
    for (name, d) in series, i in eachindex(d.h)
        table = vcat(table, [SHAPE_STYLE[name].label d.h[i] d.δh[i] d.δr[i] d.t[i]])
    end
    open(io -> writedlm(io, table, ','), joinpath(plot_path, "convergence_comparison.csv"), "w")
    @info "Wrote the Hex2 / Tet2 / observed comparison to $plot_path"
    return plot_path
end

if abspath(PROGRAM_FILE) == @__FILE__
    if !isempty(ARGS)
        nz = Union{Int,Float64}[length(ARGS) > 1 ? parse.(Int, ARGS[2:end]) : [4, 6, 8, 10, 12];]
        plot_convergence_mesh(mesh_convergence_analysis(; nz_list=nz, field_h5=ARGS[1]))
    end
    plot_hex_tet_observed()
end
