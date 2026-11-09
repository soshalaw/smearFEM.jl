# [not decided] The observed mesh on the paper-1 mesh-convergence case, overlaid on the template meshes.
#
# Reuses experiments/convergence_analysis/forward_convergence.jl: `mesh_convergence_analysis(; field_h5)`
# runs the observed series (finished sizes are reused), and its plotting helpers overlay three series:
# Hex2 (paper 1, `Hex2/`), the Tet2 template cylinder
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

# Ground-truth folder of a series ("Hex2" → Hex_2, "Tet2_observed" → Tet_2_observed, ...).
_gt_dir(name::String) = resolve_data_path(joinpath(GT_ROOT, replace(name, r"^(Hex|Tet)2" => s"\1_2"),
                                                   "convergence_analysis", "mesh_convergence_analysis"))

# Its finished run folders, `mesh_sz_<nz>` with nz ≤ `max_nz`.
function _gt_runs(name::String, max_nz)
    dir = _gt_dir(name)
    isdir(dir) || return String[]
    nz(run) = (m = match(r"^mesh_sz_(\d+)$", basename(run)); isnothing(m) ? nothing : parse(Int, m[1]))
    done(run) = isfile(joinpath(run, "data", "sim_params.jld2"))
    return filter(run -> !isnothing(nz(run)) && nz(run) <= max_nz && done(run), readdir(dir; join=true))
end

# The runs' h_eff, from their element counts
_h_eff(run::String) = (V_NOMINAL / read_json(joinpath(run, "data", "sim_params.jld2"))["ne"])^(1 / 3)

"""
    plot_hex_tet_observed(; root, max_nz=Inf, observed=OBSERVED_SERIES, style_as=Dict(), timing=true,
                            plot_path)

Overlay the Hex2, Tet2 and observed Tet2 (`observed`: straight/curved boundary, surface/uniform
sizing) mesh-convergence series: the four comparison figures of `compare_tet_hex_mesh_convergence`
and `convergence_comparison.csv`. A missing series is skipped. Series with run folders (Hex2, the
observed ones) keep their runs with nz ≤ `max_nz` (nz sets the whole mesh's resolution).
`style_as` draws a series under another's name and style, e.g.
`Dict("Tet2_observed_curved_uniform" => "Tet2_observed")` labels it "Observed". `timing=false`:
height and radius only (the series' timings span solver versions and are not comparable).
"""
function plot_hex_tet_observed(; root::String=conv_path("mesh_convergence_analysis"), max_nz::Real=Inf,
                               observed::Vector{String}=OBSERVED_SERIES,
                               style_as::Dict{String,String}=Dict{String,String}(), timing::Bool=true,
                               plot_path::String=joinpath(root, "comparison_hex_tet_observed"))
    dirs = [name => joinpath(root, name) for name in ["Hex2"; "Tet2"; observed]]
    series = Pair{String,NamedTuple}[]
    for (name, dir) in dirs
        data = _read_convergence_series(dir)
        isnothing(data) && (@warn "No convergence series for $name in $dir, skipping"; continue)
        if isdir(_gt_dir(name))   # the Tet2 template's runs are not on disk (its nz ≤ 8 anyway)
            hs = _h_eff.(_gt_runs(name, max_nz))
            keep = [any(isapprox(h; rtol=1e-6), hs) for h in data.h]
            data = map(v -> v[keep], data)
        end
        push!(series, get(style_as, name, name) => data)
    end
    set_file(plot_path)
    h_label = "Effective element size (h)"
    figures = [
        ("radius_convergence_comparison.pdf",
         _panel(series, d->d.h, d->d.δr, h_label, "Relative RMSE")),
        ("height_convergence_comparison.pdf",
         _panel(series, d->d.h, d->d.δh, h_label, "Relative Absolute Error (RAE)")),
    ]
    timing && append!(figures, [
        ("cost_vs_elem_size_comparison.pdf",
         _panel(series, d->d.h, d->d.t, h_label, "Time per step (ms)")),
        ("radius_error_vs_cost_comparison.pdf",
         _panel(series, d->d.t, d->d.δr, "Time per step (ms)", "Relative RMSE")),
    ])
    for (filename, plt) in figures
        Plots.savefig(plt, joinpath(plot_path, filename))
    end
    table = ["shape" "h_eff" "height_error" "radius_error" "ms_per_step"]
    for (name, d) in series, i in eachindex(d.h)
        table = vcat(table, [SHAPE_STYLE[name].label d.h[i] d.δh[i] d.δr[i] d.t[i]])
    end
    timing || (table = table[:, 1:4])
    open(io -> writedlm(io, table, ','), joinpath(plot_path, "convergence_comparison.csv"), "w")
    @info "Wrote the Hex2 / Tet2 / observed comparison to $plot_path"
    return plot_path
end

"""
    plot_radius_profiles(; root, series, max_nz=Inf, style_as=Dict(), plot_path)

Final radius profile r(z) of every run of each series with run folders (Hex2 and the observed ones;
the Tet2 template's runs are not on disk) over the reference, the TFEM `free_curve2000.csv`: one
figure per series, `radius_profiles_<name>.pdf`, one line per size (as forward_convergence.jl's
`radius_vs_height_mesh_sz_<nz>.pdf`, all sizes at once). `style_as` as in `plot_hex_tet_observed`.
"""
function plot_radius_profiles(; root::String=conv_path("mesh_convergence_analysis"),
                              series::Vector{String}=["Hex2"; OBSERVED_SERIES], max_nz::Real=Inf,
                              style_as::Dict{String,String}=Dict{String,String}(),
                              plot_path::String=joinpath(root, "radius_profiles"))
    tfem = joinpath(GT_ROOT, "Hex_2", "convergence_analysis", "mesh_convergence_analysis",
                    "mesh_convergence_tfem_data", "data")
    ref = get_r_curves(resolve_data_path(tfem))[end]
    set_file(plot_path)
    for name in series
        runs = sort(_gt_runs(name, max_nz); by=_h_eff, rev=true)
        isempty(runs) && continue
        plt = set_plot_from_config(PLOT_CONFIG)
        Plots.plot!(plt, ref.z, ref.r; label="TFEM", color=:black, linestyle=:dash)
        for (i, run) in enumerate(runs)
            r, z = get_r(joinpath(run, "data", "sim_data", "surface_nodes"))
            Plots.plot!(plt, z[end], r[end]; label="h = $(round(_h_eff(run), digits=2))", marker=:circle,
                        markersize=2, xlabel="z (mm)", ylabel="r (mm)", legend_column=2)
        end
        label = SHAPE_STYLE[get(style_as, name, name)].name
        Plots.savefig(plt, joinpath(plot_path, "radius_profiles_$label.pdf"))
    end
    @info "Wrote the radius profiles to $plot_path"
    return plot_path
end

"""
    template_volumes(; nz_tet, nz_hex, path) -> String

Initial volume (`mesh_volume`) of the Tet2 and Hex2 template cylinders, built as the convergence
runs build them, written to `path` (shape, nz, ne, h_eff, V0). Their runs predate volume logging.
Hex2 skips nz 8, 10 and 16: today's cylinder_hex.geo meshes differ from paper 1's there.
"""
function template_volumes(; nz_tet=[2, 3, 4, 5, 6, 8, 10, 12], nz_hex=[2, 4, 6, 12, 14],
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
    for run in _gt_runs(name, max_nz)
        file = joinpath(run, "data", "volume.csv")
        isfile(file) || continue
        dt = read_json(joinpath(run, "data", "sim_params.jld2"))["time_steps"]
        push!(runs, (h=_h_eff(run), dt=dt, V=vec(readdlm(file, ',', Float64))))
    end
    return sort(runs; by=r -> r.h)
end

"""
    plot_volumes(; root, max_nz=Inf, observed=OBSERVED_SERIES, style_as=Dict(), plot_path)

Mesh volume against effective element size for Hex2, Tet2 and the observed series (initial
volume relative to πr²h, log-log) and the observed runs' volume over time (relative to their
initial volume), plus `volume_comparison.csv`. Every series up to nz = `max_nz` (the whole mesh's
resolution). `style_as` as in `plot_hex_tet_observed`.
"""
function plot_volumes(; root::String=conv_path("mesh_convergence_analysis"), max_nz::Real=Inf,
                      observed::Vector{String}=OBSERVED_SERIES,
                      style_as::Dict{String,String}=Dict{String,String}(),
                      plot_path::String=joinpath(root, "volume"))
    ref_file = joinpath(root, "volume", "template_volumes.csv")
    isfile(ref_file) || template_volumes(; path=ref_file)
    ref = readdlm(ref_file, ',', Any; header=true)[1]
    series = Pair{String,NamedTuple}[]
    for name in ("Hex2", "Tet2")
        rows = ref[(ref[:, 1] .== name) .& (ref[:, 2] .<= max_nz), :]
        p = sortperm(Float64.(rows[:, 4]))
        push!(series, name => (h=Float64.(rows[p, 4]), V0=Float64.(rows[p, 5]), runs=NamedTuple[]))
    end
    for name in observed
        runs = _read_run_volumes(name, max_nz)
        isempty(runs) && continue
        push!(series, get(style_as, name, name) => (h=[r.h for r in runs], V0=[r.V[1] for r in runs],
                                                    runs=runs))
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
    # the figures as presented: up to nz 10, the curved uniform-size series named "Observed"
    final = (max_nz=10, style_as=Dict("Tet2_observed_curved_uniform" => "Tet2_observed"))
    plot_hex_tet_observed(; final..., observed=["Tet2_observed_curved_uniform"], timing=false)
    plot_volumes(; final..., observed=["Tet2_observed_curved_uniform"])
    plot_radius_profiles(; final..., series=["Hex2", "Tet2_observed_curved_uniform"])
end
