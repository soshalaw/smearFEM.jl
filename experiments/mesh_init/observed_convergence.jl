# [not decided] The observed mesh on the paper-1 mesh-convergence case, overlaid on the template meshes.
#
# Reuses experiments/convergence_analysis/forward_convergence.jl: `mesh_convergence_analysis(; field_h5)`
# runs the observed series (finished sizes are reused), and its plotting helpers overlay three series:
# Hex2 (paper 1; its CSVs sit at the mesh_convergence_analysis root), the Tet2 template cylinder
# (`Tet2/`) and the observed Tet2 mesh, with straight (`Tet2_observed/`) and [not decided] curved
# (`Tet2_observed_curved/`) boundary mid-nodes. Also the meshes' volumes (`plot_volumes`). The field
# must be of the same cylinder (r 25, h 40; e.g. Carreau/5, whose step 0 is undeformed).
#
# usage: SMEAR_DATA_DIR=<SMEAR-DataFiles/Data> julia -O3 --project=<repo> observed_convergence.jl \
#        [--curved] [--uniform] [<field.h5> [nz ...]]    (no field: only plot the series on disk)
# --uniform: [not decided] element size h/nz only, so observed nz matches Tet2 nz (`uniform_size`).
include(joinpath(@__DIR__, "..", "convergence_analysis", "forward_convergence.jl"))

# `_overlay_panel` puts every series in one legend row: four do not fit the figure's width
_panel(args...) = Plots.plot!(_overlay_panel(args...); legend_column=2)

const V_NOMINAL = π * 25.0^2 * 40.0   # the convergence case's cylinder, r 25, h 40
const GT_ROOT = joinpath("ground_truth", "sim_data", "Stokes", "force", "constant")
const OBSERVED_SERIES = ["Tet2_observed", "Tet2_observed_curved", "Tet2_observed_uniform",
                         "Tet2_observed_curved_uniform"]

# Ground-truth run folders of an observed series, `mesh_sz_<nz>` with nz ≤ `max_nz`.
function _observed_runs(name::String, max_nz)
    dir = resolve_data_path(joinpath(GT_ROOT, replace(name, "Tet2" => "Tet_2"), "convergence_analysis",
                                     "mesh_convergence_analysis"))
    isdir(dir) || return String[]
    nz(run) = (m = match(r"^mesh_sz_(\d+)$", basename(run)); isnothing(m) ? nothing : parse(Int, m[1]))
    return filter(run -> !isnothing(nz(run)) && nz(run) <= max_nz, readdir(dir; join=true))
end

# The runs' h_eff, from their element counts
_h_eff(run::String) = (V_NOMINAL / read_json(joinpath(run, "data", "sim_params.jld2"))["ne"])^(1 / 3)

"""
    plot_hex_tet_observed(; root, max_nz=Inf, plot_path)

Overlay the Hex2, Tet2 and observed Tet2 (straight and curved boundary) mesh-convergence series:
the four comparison figures of `compare_tet_hex_mesh_convergence` and `convergence_comparison.csv`.
A missing series is skipped. The observed series keep their runs with nz ≤ `max_nz` (nz sets the
whole mesh's resolution: element size h/nz everywhere).
"""
function plot_hex_tet_observed(; root::String=conv_path("mesh_convergence_analysis"), max_nz::Real=Inf,
                               plot_path::String=joinpath(root, "comparison_hex_tet_observed"))
    dirs = ["Hex2" => root, "Tet2" => joinpath(root, "Tet2")]
    append!(dirs, [name => joinpath(root, name) for name in OBSERVED_SERIES])
    series = Pair{String,NamedTuple}[]
    for (name, dir) in dirs
        data = _read_convergence_series(dir)
        isnothing(data) && (@warn "No convergence series for $name in $dir, skipping"; continue)
        if startswith(name, "Tet2_observed")
            hs = _h_eff.(_observed_runs(name, max_nz))
            keep = [any(isapprox(h; rtol=1e-9), hs) for h in data.h]
            data = map(v -> v[keep], data)
        end
        push!(series, name => data)
    end
    set_file(plot_path)
    h_label = "Effective element size (h)"
    figures = (
        ("radius_convergence_comparison.pdf",
         _panel(series, d->d.h, d->d.δr, h_label, "Relative RMSE")),
        ("height_convergence_comparison.pdf",
         _panel(series, d->d.h, d->d.δh, h_label, "Relative Absolute Error (RAE)")),
        ("cost_vs_elem_size_comparison.pdf",
         _panel(series, d->d.h, d->d.t, h_label, "Time per step (ms)")),
        ("radius_error_vs_cost_comparison.pdf",
         _panel(series, d->d.t, d->d.δr, "Time per step (ms)", "Relative RMSE")),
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

"""
    template_volumes(; nz_tet, nz_hex, path) -> String

Initial volume (`mesh_volume`) of the Tet2 and Hex2 template cylinders, built as the convergence
runs build them, written to `path` (shape, nz, ne, h_eff, V0). Their runs predate volume logging.
"""
function template_volumes(; nz_tet=[2, 3, 4, 5, 6, 8, 10, 12], nz_hex=[2, 4, 6, 8, 10, 12, 14, 16],
                          path=conv_path("mesh_convergence_analysis", "volume", "template_volumes.csv"))
    table = Any["shape" "nz" "ne" "h_eff" "V0"]
    for (shape, nzs) in ((:Tet, nz_tet), (:Hex, nz_hex)), nz in nzs
        mdl = set_model(Cylinder(25.0, 40.0), Float64(nz), [100.0], shape, 2, 3, shape, 1, 1, shape, 2;
                        filepath_mesh=mktempdir())
        ne = mdl.mesh_x.ne
        V0 = mesh_volume(mdl, smearFEM.StokesBasisCache(mdl))
        table = vcat(table, ["$(shape)2" nz ne (V_NOMINAL / ne)^(1 / 3) V0])
    end
    mkpath(dirname(path))
    open(io -> writedlm(io, table, ','), path, "w")
    return path
end

# Volume history (`data/volume.csv`) of each run of an observed series up to `max_nz`, by h_eff.
function _read_run_volumes(name::String, max_nz)
    runs = NamedTuple[]
    for run in _observed_runs(name, max_nz)
        file = joinpath(run, "data", "volume.csv")
        isfile(file) || continue
        dt = read_json(joinpath(run, "data", "sim_params.jld2"))["time_steps"]
        push!(runs, (h=_h_eff(run), dt=dt, V=vec(readdlm(file, ',', Float64))))
    end
    return sort(runs; by=r -> r.h)
end

"""
    plot_volumes(; root, max_nz=Inf, plot_path)

Mesh volume against effective element size for Hex2, Tet2 and the observed series (initial
volume relative to πr²h, log-log) and the observed runs' volume over time (relative to their
initial volume), plus `volume_comparison.csv`. The observed series up to nz = `max_nz` (the whole
mesh's resolution, element size h/nz).
"""
function plot_volumes(; root::String=conv_path("mesh_convergence_analysis"), max_nz::Real=Inf,
                      plot_path::String=joinpath(root, "volume"))
    ref_file = joinpath(root, "volume", "template_volumes.csv")
    isfile(ref_file) || template_volumes(; path=ref_file)
    ref = readdlm(ref_file, ',', Any; header=true)[1]
    series = Pair{String,NamedTuple}[]
    for name in ("Hex2", "Tet2")
        rows = ref[ref[:, 1] .== name, :]
        p = sortperm(Float64.(rows[:, 4]))
        push!(series, name => (h=Float64.(rows[p, 4]), V0=Float64.(rows[p, 5]), runs=NamedTuple[]))
    end
    for name in OBSERVED_SERIES
        runs = _read_run_volumes(name, max_nz)
        isempty(runs) && continue
        push!(series, name => (h=[r.h for r in runs], V0=[r.V[1] for r in runs], runs=runs))
    end

    set_file(plot_path)
    rel_err(d) = abs.(d.V0 ./ V_NOMINAL .- 1)
    plt = _panel(series, d -> d.h, rel_err, "Effective element size (h)",
                 L"Initial volume error $|V_0/\pi r^2 h - 1|$")
    Plots.savefig(plt, joinpath(plot_path, "volume_vs_elem_size.pdf"))

    for (name, d) in series   # one figure per series with runs, one line per h_eff
        isempty(d.runs) && continue
        plt = set_plot_from_config(PLOT_CONFIG)
        for (i, r) in enumerate(d.runs)
            t = (0:length(r.V)-1) .* r.dt
            Plots.plot!(plt, t, r.V ./ r.V[1] .- 1; label="h = $(round(r.h, digits=2))", xlabel="Time (s)",
                        ylabel=L"Volume change $V(t)/V_0 - 1$", legend_column=min(i, 3))
        end
        Plots.savefig(plt, joinpath(plot_path, "volume_vs_time_$name.pdf"))
    end

    table = ["mesh" "h_eff" "V0" "V0_rel_err" "V_end" "V_drift_rel"]
    for (name, d) in series, i in eachindex(d.h)
        V_end = isempty(d.runs) ? NaN : d.runs[i].V[end]
        err, drift = d.V0[i] / V_NOMINAL - 1, V_end / d.V0[i] - 1
        table = vcat(table, [SHAPE_STYLE[name].label d.h[i] d.V0[i] err V_end drift])
    end
    open(io -> writedlm(io, table, ','), joinpath(plot_path, "volume_comparison.csv"), "w")
    @info "Wrote the volume comparison to $plot_path"
    return plot_path
end

if abspath(PROGRAM_FILE) == @__FILE__
    curved_boundary, uniform_size = "--curved" in ARGS, "--uniform" in ARGS
    args = filter(a -> !startswith(a, "--"), ARGS)
    if !isempty(args)
        nz = Union{Int,Float64}[length(args) > 1 ? parse.(Int, args[2:end]) : [4, 6, 8, 10, 12];]
        plot_convergence_mesh(mesh_convergence_analysis(; nz_list=nz, field_h5=args[1], curved_boundary,
                                                         uniform_size))
    end
    plot_hex_tet_observed()
    plot_volumes()
end
