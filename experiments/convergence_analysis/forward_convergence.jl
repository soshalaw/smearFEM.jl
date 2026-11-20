# Convergence analysis for 3D Stokes FEM solutions
# Analyzes both mesh convergence and time integration convergence

using smearFEM
using Plots
using LinearAlgebra
using DelimitedFiles
using CSV
using DataFrames
using Plots.PlotMeasures
using LaTeXStrings
using Dates
using Statistics
using Printf
using CurveFit
using Dierckx

# Plot configuration constants

const PLOT_CONFIG = Dict(
    :font_size => 12,
    :plot_height => 360,
    :plot_width => 330,
    :left_margin => 1pt,
    :right_margin => 1pt,
    :top_margin => -3pt
)

# Root for this analysis's output tree.
conv_path(parts...) = resolve_data_path(joinpath("experiments", "sim_data", "convergence_analysis", "stokes_convergence", parts...))


"""
    get_r(filepath)

Read every CSV of 3D surface points in a directory and reduce each to a free-surface radius
profile. Points are sorted by height and one sample is kept per integer z level, so the result
is a single radius per height rather than a full point cloud.

# Arguments
- `filepath::String`: Directory of surface-point CSVs. Non-`.csv` entries are skipped.

# Returns
- `border_r_list::Vector{AbstractArray}`: Radius profile per file.
- `border_z_list::Vector{AbstractArray}`: Matching heights.
"""
function get_r(filepath::String)   
    if !isdir(filepath)
        throw(SystemError("Trying to read from $filepath, the directory does not exist."))
    end

    csv_files = sorted_csv_files(filepath)         # ordered by timestep index, not lexicographically
    border_r_list = AbstractArray[]
    border_z_list = AbstractArray[]
    for file in csv_files
        data = readdlm(file, ',', Float64, '\n', header=false)  # read the observation data
        data_sorted = data[sortperm(data[:, 3]), :]  # sort the data based on the z coordinate (3rd column)
        r = sqrt.(data_sorted[:, 1].^2 + data_sorted[:, 2].^2)  
        
        z_prev = data_sorted[1, 3]
        idx_list = [1]
        z_list = [z_prev]
        i = 1
        for zp in data_sorted[:, 3]
            if round(Int, z_prev) < round(Int, zp)
                push!(z_list, zp)
                push!(idx_list, i)
                z_prev = zp
            end
            i = i + 1
        end
        border_r = r[idx_list]
        push!(border_r_list, border_r)
        push!(border_z_list, z_list)
    end

    return border_r_list, border_z_list
end

"""
    get_r_curves(filepath)

Read the `free_curve*.csv` reference profiles in a directory and fit a linear spline to each,
extrapolating outside the sampled range so curves at different heights stay comparable.

# Arguments
- `filepath::String`: Directory holding the `free_curve*.csv` files.

# Returns
- `r_curves::Vector`: One named tuple per curve — `(z, r, spline, file)`, with `z` shifted to
  start at 0.
"""
function get_r_curves(filepath::String)
    csv_list = sort(filter(f -> startswith(basename(f), "free_curve") && endswith(f, ".csv"),
                           readdir(filepath, join=true)),
                    by = f -> something(tryparse(Int, replace(splitext(basename(f))[1], "free_curve" => "")), typemax(Int)))
    r_curves = []
    for file in csv_list
        name = basename(file)
        data = readdlm(file, ',', '\n')
        z = data[2:end, 1] .- minimum(data[2:end, 1])  # Normalize z to start from 0
        r = data[2:end, 2]
        idx = sortperm(z)
        spl = Spline1D(z[idx], r[idx]; k=1, bc="extrapolate")  # Cubic spline interpolation, clamp to boundary value outside range
        push!(r_curves, (z=z[idx], r=r[idx], spline=spl, file=name))
    end
    return r_curves
end

"""
    fit_convergence_rate(x_vals, y_vals)

Fit a power law by linear regression in log-log space, giving the observed order of convergence.

# Arguments
- `x_vals::Vector`: Independent variable — element size or time step.
- `y_vals::Vector`: Corresponding error.

# Returns
- `intercept::Float64`: Fitted intercept in log space.
- `rate::Float64`: Fitted slope, i.e. the convergence order.
"""
function fit_convergence_rate(x_vals::Vector, y_vals::Vector)
    # Linear regression in log-log space; returns (intercept, rate).
    log_x = log.(x_vals)
    log_y = log.(y_vals)
    A = [ones(length(log_x)) log_x]
    coeffs = A \ log_y
    return coeffs[1], coeffs[2]
end

"""
    plot_convergence_generic(x_vals, y_vals, x_label; series_label="RAE  ", y_label="Relative Absolute Error (RAE)")

Plot convergence data on log-log axes.

# Arguments
- `x_vals::Vector`: x-axis values (h for mesh, Δt for time).
- `y_vals::Vector`: error values.
- `x_label::String`: label for the x-axis.

# Keyword Arguments
- `series_label::String`: legend entry for the error series. `"RAE  "` suits a single
  relative absolute error; pass `"rRMSE  "` for an error pooled over several points.
- `y_label::String`: label for the y-axis, matching `series_label`.

# Returns
- `plt`: the convergence plot.
"""
function plot_convergence_generic(x_vals::Vector, y_vals::Vector, x_label::AbstractString;
                                  series_label::AbstractString="RAE  ",
                                  y_label::AbstractString="Relative Absolute Error (RAE)")
    # Filter valid data
    valid_idx = findall(x -> !isnan(x) && !isinf(x) && x > 0, y_vals)
    y_vals_clean = y_vals[valid_idx]
    x_vals_clean = x_vals[valid_idx]

    if length(y_vals_clean) < 2
        @warn "Not enough valid data points for plotting"
        return
    end

    _, rate = fit_convergence_rate(x_vals_clean, y_vals_clean)

    plt = set_plot_from_config(PLOT_CONFIG)

    Plots.plot!(plt, x_vals_clean, y_vals_clean,
                label=series_label, mode="markers",
                xlabel=x_label, ylabel=y_label,
                marker=:circle, markersize=4, markerstrokewidth=1.5, color="#FF7F0E",
                yscale=:log10, xscale=:log10)

    @info "Convergence rate: O(h^$(@sprintf("%.3f", rate)))"

    # Save plot
    return plt
end


# A size counts as done only with the full height series on disk; a partial run
# (killed mid-sweep) has a short or missing h.csv and is redone.
function _run_complete(filepath::String, steps::Int)
    h_file = joinpath(filepath, "data", "h.csv")
    isfile(h_file) || return false
    return size(readdlm(h_file, ',', Float64), 1) >= steps + 1
end

"""
    mesh_convergence_analysis(; radius=25.0, height=40.0, elem_sizes=[10, 8, 6, 4], template_mesh_geo_path=...)

Run the forward solve at a series of element sizes and record height and radius error against
the finest-mesh reference, writing the series to CSV for `plot_convergence_mesh`.

# Arguments
- `radius::Float64`, `height::Float64`: Cylinder dimensions, in mm.
- `elem_sizes::Vector`: Element sizes to sweep, coarsest first.
- `template_mesh_geo_path::String`: `.geo` template the meshes are generated from.
- `nz_list::Vector`: Elements along the height, one forward solve each.
- `force::Bool`: Re-run sizes that already have a complete result on disk.
- `field_h5`: [not decided] Perception's field file of the same cylinder: the meshes are built from
  its observation (`ObservedCylinder`) instead of the template; results go to `*_observed` folders.
- `curved_boundary::Bool`: [not decided] With `field_h5`: P2 mid-nodes on the observed surface;
  results go to `*_observed_curved` folders.
- `uniform_size::Bool`: [not decided] With `field_h5`: element size h/nz only, as the template
  cylinders (not also from the observed surface); folders get `_uniform`.
- `element_shape::Symbol`: `:Tet` (P2/P1) or `:Hex` (Q2/Q1), for all three meshes.

# Returns
- `::String`: Output directory the series were written to, one per element shape.
"""
function mesh_convergence_analysis(;radius::Float64=25.0, height::Float64=40.0, elem_sizes::Vector=[10, 8, 6, 4], 
                                  template_mesh_geo_path::String=joinpath(@__DIR__, "mesh.geo"),
                                  nz_list::Vector=Union{Int,Float64}[2, 4, 6, 8],
                                  force::Bool=false, field_h5::Union{Nothing,String}=nothing,
                                  curved_boundary::Bool=false, uniform_size::Bool=false,
                                  element_shape::Symbol=:Tet)

    height_list = AbstractArray[]
    height_error_list = Float64[]
    rad_error_list = Float64[]
    effective_element_size_list = Float64[]
    μ_list = AbstractArray[]
    time_list = []

    β::Float64 = 100.0 # penalty parameter for the ground truth
    η::Float64 = 100.0

    viscosity_type::String = "constant" # "constant" or "bulk_viscosity"
    element_shape_x::Symbol = element_shape
    basis_order_x::Int = 2
    element_shape_u::Symbol = element_shape
    basis_order_u::Int = 2
    element_shape_p::Symbol = element_shape
    basis_order_p::Int = 1
    control::String = "force" # "force" or "velocity"

    geometry::Symbol = isnothing(field_h5) ? :cylinder : :observed # geometry type for the mesh generation
    tag = isnothing(field_h5) ? "" :
          "_observed" * (curved_boundary ? "_curved" : "") * (uniform_size ? "_uniform" : "")

    out_dir = conv_path("mesh_convergence_analysis", "$(element_shape_x)$(basis_order_x)$tag")

    gt_path = resolve_data_path(joinpath("ground_truth", "sim_data", "Stokes", "force", "constant", "Hex_2", "convergence_analysis", "mesh_convergence_analysis", "mesh_convergence_tfem_data"))

    F_ext::Float64 = 9518.61 # force applied to the cylinder in N
    sim_time::Float64 = 5.0 # simulation time in seconds
    step_size = 2.5e-3 # time step size in seconds
    steps = round(Int, sim_time/step_size)  

    obj_pose = [150, 0.0, height/2]
    camera_matrix = get_camera_matrix()
    volume = π*radius^2*height # approximate volume of the cylinder divided by number of elements for the coarsest mesh
    
    h_ref = readdlm(joinpath(gt_path, "data", "h.csv"), ',', Float64, '\n', header=false)[end] # reference height from the finest mesh solution
    r_ref = get_r_curves(joinpath(gt_path, "data"))[end]

    for (iter_index,nz) in enumerate(nz_list)
        filepath = resolve_data_path(joinpath("ground_truth", "sim_data", "Stokes", control, viscosity_type, "$(element_shape_x)_$(basis_order_x)$tag", "convergence_analysis", "mesh_convergence_analysis", "mesh_sz_$nz"))

        # Extract element size from directory name
        @info "Running for element size = $nz"
        
        exp_params = Dict(
                "element_shape_u" => element_shape_u,
                "basis_order_u"   => basis_order_u,
                "element_shape_p" => element_shape_p,
                "basis_order_p"   => basis_order_p,
                "element_shape_x" => element_shape_x,
                "basis_order_x"   => basis_order_x,
                "ne_gt" => nz,
                "β_gt" => β,
                "η_gt" => η,
                "filepath_gt" => filepath,
                "control" => control,
                "viscosity_type" => viscosity_type,
                "obj_pose_gt" => obj_pose,
                "F_ext" => F_ext,
                "sim_time_gt" => sim_time,
                "steps_gt" => steps,
                "r" => radius,
                "h" => height,
                "camera_matrix" => camera_matrix,
                "animate" => false,
                "geometry" => geometry,
                "field_h5" => field_h5,
                "curved_boundary" => curved_boundary,
                "uniform_size" => uniform_size
            )
        
        if !force && _run_complete(filepath, steps)
            @info "Element size $nz already complete, reusing it"
        else
            try
                write_gt_data(exp_params)
            catch e
                @error "Simulation failed for element size $nz" exception=(e, catch_backtrace())
                continue
            end
        end
        
        # Read results
        try
            exp_params = read_json(joinpath(filepath, "data", "sim_params.jld2"))
            h_mesh = readdlm(joinpath(filepath, "data","h.csv"), ',', Float64)
            elapsed_time = readdlm(joinpath(filepath, "data","avg_time.csv"), ',', Float64)
            r, z = get_r(joinpath(filepath, "data", "sim_data", "surface_nodes"))

            in_range = (z[end] .>= minimum(r_ref.z)) .& (z[end] .<= maximum(r_ref.z))
            z_cmp = z[end][in_range]
            r_cmp = r[end][in_range]
            r_int = r_ref.spline(z_cmp)  # Evaluate reference curve at the z values of the current mesh

            ne = exp_params["ne"]
            effective_element_size = (volume / ne)^(1/3)

            δh = sqrt(mean(((h_mesh[end] - h_ref) / h_ref).^2))
            δr = sqrt(mean((r_cmp - r_int).^2)) / sqrt(mean(r_int.^2))   # relative RMSE

            path = joinpath(out_dir, "plots")
            set_file(path)
            Plots.plot(z[end], r[end], label="Current mesh", xlabel="z", ylabel="r", title="Radius vs Height for element size $nz")
            Plots.plot!(z_cmp, r_int, label="Reference mesh", linestyle=:dash)
            Plots.savefig(joinpath(path, "radius_vs_height_mesh_sz_$nz.pdf"))

            @debug "Height error: $(δh)"
            @debug "Radius error: $(δr)"

            push!(effective_element_size_list, effective_element_size)
            push!(height_list, h_mesh)
            push!(height_error_list, δh)
            push!(rad_error_list, δr)
            push!(time_list, elapsed_time)
            iter_index += 1
        catch e
            @error "Simulation failed for element size $nz" exception=(e, catch_backtrace())
            continue
        end
    end
    write_csv(joinpath(out_dir, "effective_element_size"), effective_element_size_list)
    write_csv(joinpath(out_dir, "height_list"), height_list)
    write_csv(joinpath(out_dir, "height_error_list"), height_error_list)
    write_csv(joinpath(out_dir, "rad_error_list"), rad_error_list)
    write_csv(joinpath(out_dir, "elem_sizes"), elem_sizes)
    write_csv(joinpath(out_dir, "time_list"), time_list)
    return out_dir
end

"""
    time_integration_convergence_analysis(; radius=25.0, height=40.0, dt_list=[...], template_mesh_geo_path=...)

Run the forward solve at a series of time steps and record the height error against the
smallest-step reference, writing the series to CSV for `plot_convergence_time`.

# Arguments
- `radius::Float64`, `height::Float64`: Cylinder dimensions, in mm.
- `dt_list::Vector`: Time steps to sweep, largest first.
- `template_mesh_geo_path::String`: `.geo` template the mesh is generated from.

# Returns
- `nothing`: Results are written under the ground-truth data tree.
"""
function time_integration_convergence_analysis(; radius::Float64=25.0, height::Float64=40.0, dt_list::Vector=[2, 1, 0.5, 0.1, 0.05, 0.01, 0.005, 0.001], 
                                  template_mesh_geo_path::String=joinpath(@__DIR__, "mesh.geo"))    
    height_list = AbstractArray[]
    final_height_list = Float64[]
    height_error_list = Float64[]
    effective_element_size_list = Float64[]
    border_r_list = AbstractArray[]
    _dt_list = []

    β::Float64 = 100.0 # penalty parameter for the ground truth
    η::Float64 = 100.0

    viscosity_type::String = "constant" # "constant" or "bulk_viscosity"
    element_shape_x::Symbol = :Hex
    basis_order_x::Int = 2
    element_shape_u::Symbol = :Hex
    basis_order_u::Int = 2
    element_shape_p::Symbol = :Hex
    basis_order_p::Int = 1
    control::String = "force" # "force" or "velocity"

    geometry::Symbol = :cylinder # geometry type for the mesh generation

    nz::Int = 4 # mesh held fixed across the time-step sweep

    F_ext::Float64 = 9518.61 # force applied to the cylinder in N
    sim_time::Float64 = 5.0 # simulation time in seconds

    obj_pose = [150, 0.0, height/2]
    camera_matrix = get_camera_matrix()
    filepath = resolve_data_path(joinpath("ground_truth", "sim_data", "Stokes", control, viscosity_type, "$(element_shape_x)_$(basis_order_x)", "convergence_analysis"))
    gt_path = resolve_data_path(joinpath("ground_truth", "sim_data", "Stokes", "force", "constant", "Hex_2", "convergence_analysis", "mesh_convergence_analysis", "mesh_convergence_tfem_data"))

    volume = π*radius^2*height # approximate volume of the cylinder divided by number of elements for the coarsest mesh

    mesh_dir = dirname(filepath)
    set_file(mesh_dir)  # create the directory if it doesn't exist

    iter_index = 1

    h_ref = readdlm(joinpath(gt_path, "data", "h.csv"), ',', Float64, '\n', header=false)[end] # reference height from the finest solution

    for (idx,step_size) in enumerate(Float64.(reverse(dt_list)))

        filepath = joinpath(mesh_dir, "convergence_analysis", "time_integration_convergence_analysis","step_$step_size", "simulation")
        @info "Running for time step size = $step_size"
        steps = round(Int, sim_time/step_size)
        
        # Run simulation with the generated mesh
        exp_params = Dict(
                "element_shape_u" => element_shape_u,
                "basis_order_u"   => basis_order_u,
                "element_shape_p" => element_shape_p,
                "basis_order_p"   => basis_order_p,
                "element_shape_x" => element_shape_x,
                "basis_order_x"   => basis_order_x,
                "ne_gt" => nz,
                "β_gt" => β,
                "η_gt" => η,
                "filepath_gt" => filepath,
                "control" => control,
                "viscosity_type" => viscosity_type,
                "obj_pose_gt" => obj_pose,
                "F_ext" => F_ext,
                "sim_time_gt" => sim_time,
                "steps_gt" => steps,
                "r" => radius,
                "h" => height,
                "camera_matrix" => camera_matrix,
                "animate" => true,
                "geometry" => geometry
            )

        try
            write_gt_data(exp_params)
        catch e
            @error "Simulation failed for time step size $step_size" exception=e
            continue
        end
        
        # Read results
        try
            exp_params = read_json(joinpath(filepath, "data", "sim_params.jld2"))
            h_mesh = readdlm(joinpath(filepath, "data","h.csv"), ',', Float64)
            dt = exp_params["time_steps"]
            ne = exp_params["ne"]
            effective_element_size = (volume / ne)^(1/3)
            border_r, _ = get_r(joinpath(filepath, "data", "sim_data", "surface_nodes"))

            δh = abs(h_mesh[end] - h_ref) / h_ref
            _δh = (h_mesh[end] - h_ref) / h_ref
            
            @debug "Height error: $(_δh)"
            push!(effective_element_size_list, effective_element_size)
            push!(height_list, h_mesh)
            push!(height_error_list, δh)
            push!(_dt_list, dt)
            push!(final_height_list, h_mesh[end])
            push!(border_r_list, border_r[end]) # final-timestep radius profile
            iter_index += 1
        catch e
            @warn "Failed to read results for time step size $step_size: $e"
        end
    end
    @debug "Final height list: $(final_height_list)"
    write_csv(conv_path("time_convergence_analysis/effective_element_size"), effective_element_size_list)
    write_csv(conv_path("time_convergence_analysis/height_list"), height_list)
    write_csv(conv_path("time_convergence_analysis/height_error_list"), height_error_list)
    write_csv(conv_path("time_convergence_analysis/t_steps"), _dt_list)
    write_csv(conv_path("time_convergence_analysis/final_height_list"), final_height_list)
    write_csv(conv_path("time_convergence_analysis/border_r_list"), border_r_list)
end

"""
    plot_convergence_mesh(file_path)

Plot the mesh-convergence study written by `mesh_convergence_analysis`: height and radius
convergence, their errors against element size, and the computational cost.

# Arguments
- `file_path::String`: Directory holding the CSVs the analysis wrote.

# Returns
- `nothing`: Six PDFs are written alongside the inputs.
"""
function plot_convergence_mesh(file_path::String)
    try
        radius = 25.0
        height = 40.0
        height_error_list = readdlm(joinpath(file_path, "height_error_list.csv"), ',', Float64)
        height_list_ = readdlm(joinpath(file_path, "height_list.csv"), ',', Float64)
        elem_sizes = readdlm(joinpath(file_path, "effective_element_size.csv"), ',', Float64)
        time_list_ = readdlm(joinpath(file_path, "time_list.csv"), ',', Float64)
        rad_error_list_ = readdlm(joinpath(file_path, "rad_error_list.csv"), ',', Float64)

        list_end = size(height_error_list, 1)
        relative_error = vec(height_error_list[1:(list_end), end])
        rad_error_list = vec(rad_error_list_[1:(list_end), end])
        height_list = vec(height_list_[1:(list_end), end])
        time_list = vec(time_list_[1:(list_end), end])
        elem_sizes_flat = vec(elem_sizes[1:(list_end), 1])
        
        selected_mesh_size =  (π*radius^2*height / 192)^(1/3) # effective element size for the experiment mesh.
        @info "Selected mesh size for experiment: $selected_mesh_size"
        plot_path = joinpath(file_path, "plots")

        plt1 = plot_convergence_generic(elem_sizes_flat, abs.(relative_error), "Effective element size (h)")
        Plots.ylims!(plt1, 10^(-4.5), 10^(-2.8))
        Plots.xlims!(plt1, 1,100)
        Plots.vline!(plt1, [selected_mesh_size], label=L"h_{\mathrm{exp}}", line=:dash, color=:red, legend_column=2)
        plt2 = set_plot_from_config(PLOT_CONFIG)
        Plots.plot!(plt2, elem_sizes_flat, time_list, label="Time per step", xlabel="Effective element size (h)", ylabel="Time per step (ms)", marker=:circle, yscale=:log10, xscale=:log10)
        Plots.vline!(plt2, [selected_mesh_size], label=L"h_{\mathrm{exp}}", line=:dash, color=:red, legend_column=2)
        Plots.ylabel!(plt2, "Time per step (ms)")
        Plots.xlims!(plt2, 1,100)
        Plots.ylims!(plt2, 1e1, 10^5.05)

        plt3 = set_plot_from_config(PLOT_CONFIG)
        Plots.plot!(plt3, elem_sizes_flat, relative_error, label="RMSE", xlabel="Effective element size (h)", ylabel="RMSE", marker=:circle)
            
        plt4 = set_plot_from_config(PLOT_CONFIG)
        Plots.plot!(plt4, elem_sizes_flat, time_list, label="Time per step", xlabel="Effective element size (h)", ylabel="Time per step (s)", marker=:circle, yscale=:log10, xscale=:log10)

        plt5 = plot_convergence_generic(elem_sizes_flat, abs.(rad_error_list), "Effective element size (h)";
                                        series_label="rRMSE  ", y_label="Relative RMSE")
        Plots.vline!(plt5, [selected_mesh_size], label=L"h_{\mathrm{exp}}", line=:dash, color=:red, legend_column=2)
        Plots.ylims!(plt5, 10^(-5), 10^(-2.05))
        Plots.xlims!(plt5, 1,100)

        plt6 = set_plot_from_config(PLOT_CONFIG)
        Plots.plot!(plt6, elem_sizes_flat, abs.(rad_error_list), label="RMSE", xlabel="Effective element size (h)", ylabel="RMSE", marker=:circle)


        Plots.savefig(plt1, joinpath(plot_path, "height_convergence.pdf"))
        Plots.savefig(plt2, joinpath(plot_path, "computational_cost_vs_elem_size.pdf"))
        Plots.savefig(plt3, joinpath(plot_path, "height_error_vs_elem_size.pdf"))
        Plots.savefig(plt4, joinpath(plot_path, "time_per_step_vs_elem_size.pdf"))
        Plots.savefig(plt5, joinpath(plot_path, "radius_convergence.pdf"))
        Plots.savefig(plt6, joinpath(plot_path, "radius_error_vs_elem_size.pdf"))

    catch e
        @warn "Failed to plot mesh convergence" exception=(e, catch_backtrace())
    end
end

"""
    plot_convergence_time(file_path)

Plot the time-integration convergence study: height error against time step, and the converged
final height against time step.

# Arguments
- `file_path::String`: Directory holding the CSVs the analysis wrote.

# Returns
- `nothing`: Two PDFs are written alongside the inputs.
"""
function plot_convergence_time(file_path::String)
        height_error_list = readdlm(joinpath(file_path, "height_error_list.csv"), ',', Float64)
        dt_list = readdlm(joinpath(file_path, "t_steps.csv"), ',', Float64)
        h_end_list = readdlm(joinpath(file_path, "final_height_list.csv"), ',', Float64)
        
        relative_error = vec(height_error_list[:])
        dt_sizes = vec(dt_list)
        
        selected_dt = 0.1 # time step size used in the experiment

        plot_path = joinpath(file_path, "plots")
        set_file(plot_path)
        # returns nothing when fewer than two valid points survive filtering
        plt1 = plot_convergence_generic(dt_sizes, relative_error, "Time step size (dt)")
        if plt1 === nothing
            @warn "Skipping time_convergence.pdf: not enough valid data points" file_path
        else
            Plots.vline!(plt1, [selected_dt], label=L"\Delta t_{\mathrm{exp}}", line=:dash, color=:red, legend_column=2)
            Plots.xlims!(plt1, 10^(-3), 5)
            Plots.ylims!(plt1, 1e-6, 10^(-2.2))
            Plots.savefig(plt1, joinpath(plot_path, "time_convergence.pdf"))
        end

        plt2 = set_plot_from_config(PLOT_CONFIG)
        Plots.plot(plt2, dt_list, h_end_list, label="Final height", xlabel="Time step size (dt)", ylabel="Final height", yscale=:log10, xscale=:log10, marker=:circle)

        Plots.savefig(plt2, joinpath(plot_path, "final_height_vs_dt.pdf"))
end

# Element-shape identity for the comparison figures. Colour and marker track the
# shape itself, never the series order, so a figure missing one shape keeps the
# other's appearance. Okabe-Ito blue/vermillion: separable under protan/deutan
# simulation and above 3:1 against white, with marker and line style carrying the
# same distinction so identity never rests on colour alone.
const SHAPE_STYLE = Dict(
    "Hex2" => (name="Hex", label="Hex (Q2/Q1)", color="#0072B2", marker=:circle, line=:solid),
    "Tet2" => (name="Tet", label="Tet (P2/P1)", color="#D55E00", marker=:rect,   line=:dash),
    "Tet2_observed" => (name="Observed", label="Observed Tet (P2/P1)", color="#009E73", marker=:diamond,
                        line=:dot),
    "Tet2_observed_curved" => (name="Obs. curved", label="Observed Tet, curved boundary (P2/P1)",
                               color="#CC79A7", marker=:utriangle, line=:dashdot),
    "Tet2_observed_uniform" => (name="Obs. uniform", label="Observed Tet, uniform size (P2/P1)",
                                color="#E69F00", marker=:hexagon, line=:dot),
    "Tet2_observed_curved_uniform" => (name="Obs. curved uniform",
                                       label="Observed Tet, curved boundary, uniform size (P2/P1)",
                                       color="#56B4E9", marker=:dtriangle, line=:dashdot),
)

# One element shape's mesh-convergence series, or `nothing` when the sweep has
# not written it yet. Sorted by element size so the connecting line is monotone.
function _read_convergence_series(dir::String)
    names = ("effective_element_size", "height_error_list", "rad_error_list", "time_list")
    all(n -> isfile(joinpath(dir, n * ".csv")), names) || return nothing
    col(n) = vec(readdlm(joinpath(dir, n * ".csv"), ',', Float64)[:, end])
    h, δh, δr, t = col.(names)
    n = minimum(length, (h, δh, δr, t))
    n >= 2 || return nothing
    p = sortperm(h[1:n])
    return (h=h[1:n][p], δh=δh[1:n][p], δr=δr[1:n][p], t=t[1:n][p])
end

# One overlaid log-log panel, styled like `plot_convergence_mesh`: the shared
# `PLOT_CONFIG` figure and an outer-bottom legend whose column count is set on
# the last series added.
function _overlay_panel(series, xf, yf, x_label::AbstractString, y_label::AbstractString)
    plt = set_plot_from_config(PLOT_CONFIG)
    x_all, y_all = Float64[], Float64[]
    entries = 0
    for (name, d) in series
        style = SHAPE_STYLE[name]
        x, y = xf(d), yf(d)
        keep = findall(i -> x[i] > 0 && y[i] > 0 && isfinite(x[i]) && isfinite(y[i]), eachindex(x))
        isempty(keep) && continue
        append!(x_all, x[keep]); append!(y_all, y[keep])
        entries += 1
        Plots.plot!(plt, x[keep], y[keep]; label=style.name, color=style.color,
                    linestyle=style.line, marker=style.marker, markersize=4,
                    markerstrokewidth=1.5, xlabel=x_label, ylabel=y_label,
                    xscale=:log10, yscale=:log10, legend_column=entries)
    end
    # Headroom so markers at the extremes are not clipped by the frame.
    isempty(y_all) || Plots.ylims!(plt, (minimum(y_all)/2.2, maximum(y_all)*2.2))
    isempty(x_all) || Plots.xlims!(plt, (minimum(x_all)/1.4, maximum(x_all)*1.4))
    return plt
end

"""
    compare_tet_hex_mesh_convergence(; shapes, root, plot_path)

Overlay the mesh-convergence series of two or more element shapes in one set of figures,
so the hex and tet sweeps can be read against each other rather than side by side.

Each shape's series is read from the per-shape directory `mesh_convergence_analysis`
writes (`<root>/Hex2`, `<root>/Tet2`). A shape whose sweep has not run yet is skipped with
a warning, so this is safe to call part-way through a sweep.

Four PDFs are written, plus a CSV of the same numbers so the comparison is legible
without the figures:

- `radius_convergence_comparison.pdf` — free-surface radius error vs element size
- `height_convergence_comparison.pdf` — height error vs element size
- `cost_vs_elem_size_comparison.pdf` — time per step vs element size
- `radius_error_vs_cost_comparison.pdf` — radius error vs time per step

# Arguments
- `shapes::Vector{String}`: Per-shape directory names to overlay, in legend order.
- `root::String`: Directory holding the per-shape subdirectories.
- `plot_path::String`: Output directory for the figures and the CSV.

# Returns
- `::Union{String,Nothing}`: Output directory, or `nothing` if fewer than two shapes were found.
"""
function compare_tet_hex_mesh_convergence(; shapes::Vector{String}=["Hex2", "Tet2"],
                                           root::String=conv_path("mesh_convergence_analysis"),
                                           plot_path::String=conv_path("mesh_convergence_analysis", "comparison"))
    series = Pair{String,NamedTuple}[]
    for shape in shapes
        haskey(SHAPE_STYLE, shape) || (@warn "No plot style defined for $shape, skipping"; continue)
        data = _read_convergence_series(joinpath(root, shape))
        isnothing(data) ? (@warn "No convergence series for $shape under $root, skipping") :
                          push!(series, shape => data)
    end
    if length(series) < 2
        @warn "Need at least two element shapes to compare, found $(length(series))"
        return nothing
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
    open(joinpath(plot_path, "convergence_comparison.csv"), "w") do io
        writedlm(io, table, ',')
    end

    @info "Wrote element-shape comparison to $plot_path"
    return plot_path
end

"""
    main()

Run the mesh convergence sweep, plot it per element shape, and overlay the shapes that
have results. Invoked automatically when this file is run as a script
(`julia forward_convergence.jl`), but not when it is `include`d.

The time-integration study is left commented out — uncomment both of its lines to run it.
"""
function main()
    # time_integration_convergence_analysis()
    # plot_convergence_time(conv_path("time_convergence_analysis"))
    plot_convergence_mesh(mesh_convergence_analysis())
    compare_tet_hex_mesh_convergence()
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end