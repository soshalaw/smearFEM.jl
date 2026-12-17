# Squeeze flow of the paper-1 cylinder with the top plate as a level-set probe (`FlatProbe`): the
# contact set is every boundary node on the probe's zero plane at t = 0, kept for the whole run
# (`contact_update=false`). Compared step for step with the plate run (`simulate`, contact = the
# top faces) on the same mesh and with the TFEM reference, at TFEM's dt.
#
#   julia -O3 --threads=auto --project experiments/stokes/levelset_contact_squeeze.jl [--force]

using smearFEM
using Plots
using DelimitedFiles
using Statistics
using Printf
using Dierckx

# get_r, get_r_curves (that file runs nothing when included)
include(joinpath(@__DIR__, "..", "convergence_analysis", "forward_convergence.jl"))

# Paper-1 forward-convergence case; dt and duration of the TFEM reference.
const CASE = (r=25.0, h=40.0, nz=6, η=100.0, β=100.0, F=9518.61, sim_time=5.0, dt=2.5e-3,
              shape=:Tet)

const TFEM_DIR = joinpath("ground_truth", "sim_data", "Stokes", "force", "constant", "Hex_2",
                          "convergence_analysis", "mesh_convergence_analysis",
                          "mesh_convergence_tfem_data", "data")

# TFEM writes a free-surface curve every 100 of its steps.
const TFEM_CURVE_EVERY = 100

case_dir(c) = resolve_data_path(joinpath("experiments", "sim_data", "levelset_contact_squeeze",
                                         "$(c.shape)2_nz$(c.nz)"))

"""
    build_case(c=CASE) -> (model, scene)

Force-controlled squeeze of a Gmsh cylinder (P2/P1), constant viscosity, from the case `c`.
"""
function build_case(c=CASE)
    steps = round(Int, c.sim_time / c.dt)
    F = -c.F * ones(steps)
    return def_problem(Cylinder(c.r, c.h), c.nz, c.η,
                       c.shape, 2, 3, c.shape, 1, 1, c.shape, 2,
                       c.β, F, "force", "constant", c.sim_time, c.dt)
end

_complete(dir, steps) = isfile(joinpath(dir, "data", "h.csv")) &&
                        size(readdlm(joinpath(dir, "data", "h.csv"), ',', Float64), 1) >= steps + 1

"""
    run_plate(model, scene, dir; force=false)

Reference run: the top plate of `simulate`, contact on the top faces. Writes `write_sim_data`'s
tree (VTK included) to `dir`; a complete run already there is kept unless `force`.
"""
function run_plate(model, scene, dir; force=false)
    steps = round(Int, scene.sim_time / scene.t_steps)
    if !force && _complete(dir, steps)
        @info "Plate run complete in $dir, reusing it"
        return dir
    end
    h = model.mesh_u.h
    write_sim_data(model, scene, get_camera_matrix(), [150.0, 0.0, h / 2], [0.0], dir;
                   ANIMATE=false, WRITECONTOUR=false, RENDER=false, WRITEVTK=true)
    return dir
end

"""
    run_levelset(model, scene, dir; force=false)

The top plate as a `FlatProbe` whose contact set is picked from the level set at t = 0 and never
updated. Writes h, volume, node/surface/velocity/pressure histories and VTK in `write_sim_data`'s
layout, plus the probe force and the contact set (with the top-face nodes for comparison).
"""
function run_levelset(model, scene, dir; force=false)
    steps = round(Int, scene.sim_time / scene.t_steps)
    if !force && _complete(dir, steps)
        @info "Level-set run complete in $dir, reusing it"
        return dir
    end
    isdir(dir) && rm(dir; recursive=true)

    t0 = time()
    res = simulate_probe(model, scene, FlatProbe(); contact_update=false)
    elapsed = time() - t0
    @info @sprintf("Level-set run: %.1f s, %.1f ms per step", elapsed, 1e3 * elapsed / steps)

    data = joinpath(dir, "data")
    side = model.mesh_u.side_nodes
    write_csv(joinpath(data, "avg_time"), 1e3 * elapsed / (steps + 1))   # ms per entry, as write_sim_data
    write_csv(joinpath(data, "h"), res.probe_position[3, :])
    write_csv(joinpath(data, "volume"), res.volume)
    write_csv(joinpath(data, "force"), permutedims(res.force))
    write_csv(joinpath(data, "contact_nodes"), res.contact_history[1])
    write_csv(joinpath(data, "top_face_nodes"), sort(unique(vec(model.mesh_u.IEN_top))))
    write_data(joinpath(data, "sim_data", "node_points"), res.pos3D)
    write_data(joinpath(data, "sim_data", "surface_nodes"), [X[:, side]' for X in res.pos3D])
    write_data(joinpath(data, "sim_data", "velocity_fields"), res.velocity)
    write_data(joinpath(data, "sim_data", "pressure_fields"), res.pressure)

    write_stokes_scene(data, model.mesh_u.NodeList, model.mesh_u.IEN, model.mesh_p.NodeList,
                       model.mesh_p.IEN, model.ne, model.ndim, res.velocity, res.pressure;
                       pos3D=AbstractArray[X for X in res.pos3D[1:end-1]],   # as simulate: geometry each step was solved on
                       element_shape_u=model.mesh_u.volume_element_shape,
                       basis_order_u=model.mesh_u.basis_order,
                       element_shape_p=model.mesh_p.volume_element_shape,
                       basis_order_p=model.mesh_p.basis_order)
    return dir
end

# Relative RMSE of the profile (z, r) against the reference spline, over the reference's z range
# (forward_convergence.jl's δr).
function radius_error(z, r, ref)
    keep = (z .>= minimum(ref.z)) .& (z .<= maximum(ref.z))
    r_ref = ref.spline(z[keep])
    return sqrt(mean((r[keep] .- r_ref) .^ 2)) / sqrt(mean(r_ref .^ 2))
end

# Profile of a run as a reference curve: (z, r, spline).
function as_curve(z, r)
    i = sortperm(z)
    return (z=z[i], r=r[i], spline=Spline1D(z[i], r[i]; k=1, bc="extrapolate"))
end

"""
    compare_runs(plate_dir, levelset_dir, out_dir; c=CASE)

Height at every step and free-surface radius at TFEM's curve instants, level-set run (B) against
the plate run (A) and both against TFEM, with forward_convergence.jl's δh and δr. Writes
`errors.csv`, `radius_errors.csv`, `contact_sets.txt` and the plots to `out_dir`.

# Returns
- `NamedTuple`: the error series and the contact-set summary.
"""
function compare_runs(plate_dir, levelset_dir, out_dir; c=CASE)
    mkpath(out_dir)
    tfem = resolve_data_path(TFEM_DIR)
    hA = vec(readdlm(joinpath(plate_dir, "data", "h.csv"), ',', Float64))
    hB = vec(readdlm(joinpath(levelset_dir, "data", "h.csv"), ',', Float64))
    hT = vec(readdlm(joinpath(tfem, "h.csv"), ',', Float64))
    n = min(length(hA), length(hB), length(hT))
    length(hA) == length(hB) == length(hT) ||
        @warn "h series differ in length (A $(length(hA)), B $(length(hB)), TFEM $(length(hT))); comparing the first $n"
    t = c.dt .* (0:n-1)
    rel(a, b) = abs.(a .- b) ./ b
    δh_BA, δh_AT, δh_BT = rel(hB[1:n], hA[1:n]), rel(hA[1:n], hT[1:n]), rel(hB[1:n], hT[1:n])
    open(joinpath(out_dir, "errors.csv"), "w") do io
        println(io, "t,h_plate,h_levelset,h_tfem,dh_levelset_vs_plate,dh_plate_vs_tfem,dh_levelset_vs_tfem")
        writedlm(io, [t hA[1:n] hB[1:n] hT[1:n] δh_BA δh_AT δh_BT], ',')
    end

    # free surface, every TFEM curve instant
    rA, zA = get_r(joinpath(plate_dir, "data", "sim_data", "surface_nodes"))
    rB, zB = get_r(joinpath(levelset_dir, "data", "sim_data", "surface_nodes"))
    curves = get_r_curves(tfem)
    ks = [k for k in 0:TFEM_CURVE_EVERY:(n - 1)]   # step index of each curve
    δr = zeros(length(ks), 3)                      # B vs A, A vs TFEM, B vs TFEM
    for (j, k) in enumerate(ks)
        refT = curves[j]
        δr[j, 1] = radius_error(zB[k+1], rB[k+1], as_curve(zA[k+1], rA[k+1]))
        δr[j, 2] = radius_error(zA[k+1], rA[k+1], refT)
        δr[j, 3] = radius_error(zB[k+1], rB[k+1], refT)
    end
    open(joinpath(out_dir, "radius_errors.csv"), "w") do io
        println(io, "t,dr_levelset_vs_plate,dr_plate_vs_tfem,dr_levelset_vs_tfem")
        writedlm(io, [c.dt .* ks δr], ',')
    end

    # nodal positions, B against A (same mesh, same node numbers)
    XA = readdlm(joinpath(plate_dir, "data", "sim_data", "node_points", _last_file(plate_dir)), ',', Float64)
    XB = readdlm(joinpath(levelset_dir, "data", "sim_data", "node_points", _last_file(levelset_dir)), ',', Float64)
    dX = maximum(sqrt.(sum((XB .- XA) .^ 2, dims=1)))

    # contact set at t = 0 against the top faces' nodes
    cB = vec(Int.(readdlm(joinpath(levelset_dir, "data", "contact_nodes.csv"), ',')))
    top = vec(Int.(readdlm(joinpath(levelset_dir, "data", "top_face_nodes.csv"), ',')))
    sets = (n_levelset=length(cB), n_top=length(top), only_levelset=setdiff(cB, top),
            only_top=setdiff(top, cB))
    open(joinpath(out_dir, "contact_sets.txt"), "w") do io
        println(io, "level-set contact nodes at t = 0: $(sets.n_levelset)")
        println(io, "top-face nodes:                   $(sets.n_top)")
        println(io, "only in the level-set set:        $(sets.only_levelset)")
        println(io, "only in the top faces:            $(sets.only_top)")
        println(io, "largest node distance B - A at the end (mm): $dX")
    end

    _plot_comparison(out_dir, t, hA[1:n], hB[1:n], hT[1:n], δh_BA, δh_AT, δh_BT, c.dt .* ks, δr,
                     (rA, zA), (rB, zB), curves, ks, levelset_dir, cB)
    return (; t, δh_BA, δh_AT, δh_BT, t_r=c.dt .* ks, δr, dX, sets)
end

# Last node_points file of a run (write_data names them by zero-padded step).
_last_file(dir) = last(sort(readdir(joinpath(dir, "data", "sim_data", "node_points"))))

# Floor for log axes: exact zeros (identical runs) would vanish.
_floor(v) = max.(v, 1e-16)

function _plot_comparison(out_dir, t, hA, hB, hT, δh_BA, δh_AT, δh_BT, t_r, δr, A, B, curves, ks,
                          levelset_dir, cB)
    p = plot(t, hT; label="TFEM", lw=3, color=:black, xlabel="t (s)", ylabel="h (mm)",
             title="Height")
    plot!(p, t, hA; label="plate (A)", lw=2, color=:steelblue)
    plot!(p, t, hB; label="level-set probe (B)", lw=2, ls=:dash, color=:darkorange)
    savefig(p, joinpath(out_dir, "height.pdf"))

    p = plot(t, _floor(δh_BA); yscale=:log10, label="B vs A", lw=2, color=:darkorange,
             xlabel="t (s)", ylabel="relative height error", title="Height error",
             legend=:bottomright)
    plot!(p, t, _floor(δh_AT); label="A vs TFEM", lw=2, color=:steelblue)
    plot!(p, t, _floor(δh_BT); label="B vs TFEM", lw=2, ls=:dash, color=:black)
    savefig(p, joinpath(out_dir, "height_error.pdf"))

    p = plot(t_r, _floor(δr[:, 1]); yscale=:log10, marker=:circle, label="B vs A", lw=2,
             color=:darkorange, xlabel="t (s)", ylabel="relative RMSE of r(z)",
             title="Free-surface error", legend=:bottomright)
    plot!(p, t_r, _floor(δr[:, 2]); marker=:square, label="A vs TFEM", lw=2, color=:steelblue)
    plot!(p, t_r, _floor(δr[:, 3]); marker=:utriangle, ls=:dash, label="B vs TFEM", lw=2,
          color=:black)
    savefig(p, joinpath(out_dir, "radius_error.pdf"))

    (rA, zA), (rB, zB) = A, B
    # t = 0 is left out: every side node is at r = R there, which zooms the axis into round-off
    panels = map((length(ks) ÷ 4 + 1, length(ks) ÷ 2 + 1, length(ks))) do j
        k = ks[j]
        q = plot(curves[j].r, curves[j].z; label="TFEM", lw=3, color=:black, xlabel="r (mm)",
                 ylabel="z (mm)", title=@sprintf("t = %.2f s", t_r[j]))
        plot!(q, rA[k+1], zA[k+1]; label="plate (A)", lw=2, color=:steelblue)
        plot!(q, rB[k+1], zB[k+1]; label="level set (B)", lw=2, ls=:dash, color=:darkorange)
        q
    end
    savefig(plot(panels...; layout=(1, 3), size=(1100, 380), margin=5Plots.mm),
            joinpath(out_dir, "free_surface.pdf"))

    X0 = readdlm(joinpath(levelset_dir, "data", "sim_data", "node_points",
                          first(sort(readdir(joinpath(levelset_dir, "data", "sim_data", "node_points"))))),
                 ',', Float64)
    p = scatter(X0[1, :], X0[2, :], X0[3, :]; ms=1, color=:lightgray, label="nodes",
                title="Contact set at t = 0 (level set)", camera=(30, 25))
    scatter!(p, X0[1, cB], X0[2, cB], X0[3, cB]; ms=3, color=:darkorange, label="contact")
    savefig(p, joinpath(out_dir, "contact_set.pdf"))
end

"""
    main(; force=false)

Plate run, level-set run and their comparison for `CASE`; prints the summary.
"""
function main(; force=false)
    root = case_dir(CASE)
    model, scene = build_case(CASE)
    plate = run_plate(model, scene, joinpath(root, "plate"); force)
    model, scene = build_case(CASE)
    levelset = run_levelset(model, scene, joinpath(root, "levelset"); force)
    res = compare_runs(plate, levelset, joinpath(root, "comparison"))
    @info "Results in $root"
    @info @sprintf("δh B vs A: max %.2e | δh vs TFEM at 5 s: A %.3e, B %.3e",
                   maximum(res.δh_BA), res.δh_AT[end], res.δh_BT[end])
    @info @sprintf("δr B vs A: max %.2e | δr vs TFEM at 5 s: A %.3e, B %.3e",
                   maximum(res.δr[:, 1]), res.δr[end, 2], res.δr[end, 3])
    @info "Contact set: $(res.sets.n_levelset) level-set nodes, $(res.sets.n_top) top-face nodes; " *
          "only level set: $(length(res.sets.only_levelset)), only top: $(length(res.sets.only_top)); " *
          @sprintf("largest node distance at the end %.2e mm", res.dX)
    return res
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(; force="--force" in ARGS)
end
