# Squeeze flow of the paper-1 cylinder with the top plate as a level-set probe (`FlatProbe`): the
# contact set starts as every boundary node on the probe's zero plane at t = 0 and, by default,
# grows each step as nodes enter the probe (`contact_update=true`; `--fixed` keeps the start set).
# Each run is compared step for step with a plate run (`simulate`, contact = the top faces) on the
# same mesh, and with the TFEM reference where the case is TFEM's (β = 100, F = 9518.61).
#
#   julia -O3 --threads=auto --project experiments/stokes/single_simulation.jl paper1_slip [T]
#   julia -O3 --threads=auto --project experiments/stokes/levelset_contact_squeeze.jl [--simtime=T] [--fixed] [--force]
#   julia ... -e 'include("experiments/stokes/levelset_contact_squeeze.jl"); contact_gifs(; sim_time=60.0)'
#   julia ... -e 'include("experiments/stokes/levelset_contact_squeeze.jl"); contact_vtks(; sim_time=60.0)'

using smearFEM
using Plots
using DelimitedFiles
using Statistics
using Printf
using Dierckx
using WriteVTK

# get_r, get_r_curves (that file runs nothing when included)
include(joinpath(@__DIR__, "..", "convergence_analysis", "forward_convergence.jl"))

const TFEM = (dir=joinpath("ground_truth", "sim_data", "Stokes", "force", "constant", "Hex_2",
                           "convergence_analysis", "mesh_convergence_analysis",
                           "mesh_convergence_tfem_data", "data"),
              β=100.0, F=9518.61, dt=2.5e-3, curve_every=100)   # a free_curve every 100 TFEM steps

# Plate runs of `single_simulation.jl paper1_slip` and where this script writes.
plate_root(shape, nz, T) = resolve_data_path(joinpath("sim_experiments", "single_simulation", "FEM", "Stokes",
                                                      "force", "constant", "paper1_slip", "$(shape)2_nz$nz",
                                                      "simtime_$T"))
out_root(shape, nz, T) = resolve_data_path(joinpath("experiments", "sim_data", "levelset_contact_squeeze",
                                                    "$(shape)2_nz$nz", "paper1_slip", "simtime_$T"))

"""
    case_from_plate(plate_dir; shape=:Tet, nz=6) -> (model, scene, params)

Model and scene of the plate run in `plate_dir`, rebuilt from its `sim_params` (β, η, force,
time grid, cylinder size) on the Gmsh mesh `shape`2 with `nz`; `params` is the dictionary read.
"""
function case_from_plate(plate_dir; shape=:Tet, nz=6)
    p = read_json(joinpath(plate_dir, "data", "sim_params.jld2"))
    c = p["cParam"]
    F = c isa AbstractMatrix ? c[1, :] : vec(c)
    c isa AbstractMatrix && size(c, 1) > 1 && any(!=(0), c[2:end, :]) &&
        throw(ArgumentError("the plate run has tangential control; only a vertical squeeze is set up here"))
    model, scene = def_problem(Cylinder(p["r"], p["h"]), nz, p["η"][1],
                               shape, 2, 3, shape, 1, 1, shape, 2,
                               p["β"][1], F, "force", p["viscosity_type"], p["simulation_time"],
                               p["time_steps"])
    return model, scene, p
end

_steps(scene) = round(Int, scene.sim_time / scene.t_steps)
_complete(dir, steps) = isfile(joinpath(dir, "data", "h.csv")) &&
                        size(readdlm(joinpath(dir, "data", "h.csv"), ',', Float64), 1) >= steps + 1

"""
    run_levelset(model, scene, dir; contact_update=true, force=false)

The top plate as a `FlatProbe` whose contact set is picked from the level set at t = 0, then grown
each step (`contact_update`) or kept. Writes h, volume, node/surface/velocity/pressure histories
and VTK in `write_sim_data`'s layout, plus the probe force, the contact nodes per step, the largest
projection per step and the start set beside the top-face nodes. A complete run in `dir` is kept
unless `force`.
"""
function run_levelset(model, scene, dir; contact_update=true, force=false)
    steps = _steps(scene)
    if !force && _complete(dir, steps)
        @info "Level-set run complete in $dir, reusing it"
        return dir
    end
    isdir(dir) && rm(dir; recursive=true)

    t0 = time()
    res = simulate_probe(model, scene, FlatProbe(); contact_update)
    elapsed = time() - t0
    @info @sprintf("Level-set run (update %s): %.1f s, %.1f ms per step", contact_update, elapsed,
                   1e3 * elapsed / steps)

    data = joinpath(dir, "data")
    side = model.mesh_u.side_nodes
    write_csv(joinpath(data, "avg_time"), 1e3 * elapsed / (steps + 1))   # ms per entry, as write_sim_data
    write_csv(joinpath(data, "h"), res.probe_position[3, :])
    write_csv(joinpath(data, "volume"), res.volume)
    write_csv(joinpath(data, "force"), permutedims(res.force))
    write_csv(joinpath(data, "contact_count"), length.(res.contact_history))
    write_csv(joinpath(data, "projection"), res.projection)
    write_csv(joinpath(data, "node_inversions"), res.node_inversions)
    write_csv(joinpath(data, "contact_nodes"), res.contact_history[1])
    write_csv(joinpath(data, "contact_nodes_end"), res.contact_nodes)
    # step after which each node is in contact (0 = from the start): the contact set at any step
    joined_after = Dict{Int,Int}()
    for (it, nodes) in enumerate(res.contact_history), k in nodes
        get!(joined_after, k, it - 1)
    end
    for k in res.contact_nodes
        get!(joined_after, k, length(res.contact_history))   # joined after the last solve
    end
    write_csv(joinpath(data, "contact_joined_after"), [collect(keys(joined_after)) collect(values(joined_after))])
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

_read(path) = readdlm(path, ',', Float64)
_node_files(dir) = (d = joinpath(dir, "data", "sim_data", "node_points"); joinpath.(d, sort(readdir(d))))

# Highest node outside the contact set relative to the plate at height h, per step (> 0: above the
# plate, i.e. through it). `in_contact(k)` is the contact set at entry k (k = 1: the start).
function plate_clearance(dir, h, in_contact)
    files = _node_files(dir)
    return map(eachindex(files)) do k
        X = _read(files[k])
        others = setdiff(axes(X, 2), in_contact(k))
        maximum(view(X, 3, others)) - h[k]
    end
end

"""
    compare_runs(plate_dir, levelset_dir, out_dir, dt; β, F)

Level-set run (B) against the plate run (A) at every step: height δh, free-surface δr (relative
RMSE of r(z)), largest node distance, nodes in contact, largest projection and each run's highest
non-contact node relative to the plate. Against TFEM too when (β, F) is TFEM's case, at the
instants both have. Writes `errors.csv`, `tfem.csv` (if any), `contact_sets.txt` and the plots.

# Returns
- `NamedTuple`: the series and a summary.
"""
function compare_runs(plate_dir, levelset_dir, out_dir, dt; β, F)
    mkpath(out_dir)
    hA = vec(_read(joinpath(plate_dir, "data", "h.csv")))
    hB = vec(_read(joinpath(levelset_dir, "data", "h.csv")))
    length(hA) == length(hB) || throw(DimensionMismatch("plate has $(length(hA)) heights, level set $(length(hB))"))
    n = length(hA)
    t = dt .* (0:n-1)
    δh = abs.(hB .- hA) ./ hA

    rA, zA = get_r(joinpath(plate_dir, "data", "sim_data", "surface_nodes"))
    rB, zB = get_r(joinpath(levelset_dir, "data", "sim_data", "surface_nodes"))
    δr = [k == 1 ? 0.0 : radius_error(zB[k], rB[k], as_curve(zA[k], rA[k])) for k in 1:n]
    dX = [maximum(sqrt.(sum((_read(a) .- _read(b)) .^ 2, dims=1)))
          for (a, b) in zip(_node_files(plate_dir), _node_files(levelset_dir))]

    data = joinpath(levelset_dir, "data")
    ncontact = vec(Int.(_read(joinpath(data, "contact_count.csv"))))
    proj = vec(_read(joinpath(data, "projection.csv")))
    # runs without the update never check (and older runs have no file): no inversions counted
    inv_file = joinpath(data, "node_inversions.csv")
    inv = isfile(inv_file) ? vec(Int.(_read(inv_file))) : zeros(Int, length(proj))
    start = vec(Int.(_read(joinpath(data, "contact_nodes.csv"))))
    ending = vec(Int.(_read(joinpath(data, "contact_nodes_end.csv"))))
    top = vec(Int.(_read(joinpath(data, "top_face_nodes.csv"))))
    clearA = plate_clearance(plate_dir, hA, _ -> top)
    # entry k is the geometry after step k - 1: a node that joined after step j is in contact from entry j + 1
    jf = joinpath(data, "contact_joined_after.csv")
    joined_after = isfile(jf) ? Int.(_read(jf)) : [start zeros(Int, length(start))]
    clearB = plate_clearance(levelset_dir, hB, k -> joined_after[joined_after[:, 2] .< k, 1])

    open(joinpath(out_dir, "errors.csv"), "w") do io
        println(io, "t,h_plate,h_levelset,dh,dr,node_distance_max,contact_nodes,projection_max," *
                    "plate_run_clearance,levelset_run_clearance,node_inversions")
        writedlm(io, [t hA hB δh δr dX [ncontact[1]; ncontact] [0.0; proj] clearA clearB [0; inv]], ',')
    end
    open(joinpath(out_dir, "contact_sets.txt"), "w") do io
        println(io, "level-set contact nodes at t = 0: $(length(start))")
        println(io, "top-face nodes:                   $(length(top))")
        println(io, "only in the level-set start set:  $(setdiff(start, top))")
        println(io, "only in the top faces:            $(setdiff(top, start))")
        println(io, "contact nodes at the end:         $(length(ending))")
        println(io, "joined during the run:            $(setdiff(ending, start))")
    end

    # TFEM, at the instants both have (TFEM's dt divides the run's)
    tf = nothing
    if β == TFEM.β && F == TFEM.F
        dir = resolve_data_path(TFEM.dir)
        hT = vec(_read(joinpath(dir, "h.csv")))
        stride = round(Int, dt / TFEM.dt)
        isapprox(stride * TFEM.dt, dt) || throw(ArgumentError("dt $dt is not a multiple of TFEM's"))
        kh = [k for k in 1:n if (k - 1) * stride + 1 <= length(hT)]
        hT_k = hT[(kh .- 1) .* stride .+ 1]
        curves = get_r_curves(dir)
        # curve j is TFEM step (j - 1)·curve_every; keep those on the run's grid
        kc = [(j, ((j - 1) * TFEM.curve_every) ÷ stride + 1) for j in eachindex(curves)
              if ((j - 1) * TFEM.curve_every) % stride == 0 && ((j - 1) * TFEM.curve_every) ÷ stride < n]
        δrA = [radius_error(zA[k], rA[k], curves[j]) for (j, k) in kc]
        δrB = [radius_error(zB[k], rB[k], curves[j]) for (j, k) in kc]
        open(joinpath(out_dir, "tfem.csv"), "w") do io
            println(io, "t,h_tfem,dh_plate,dh_levelset")
            writedlm(io, [t[kh] hT_k abs.(hA[kh] .- hT_k) ./ hT_k abs.(hB[kh] .- hT_k) ./ hT_k], ',')
            println(io, "t,dr_plate,dr_levelset")
            writedlm(io, [[t[k] for (_, k) in kc] δrA δrB], ',')
        end
        tf = (; t=t[kh], h=hT_k, t_r=[t[k] for (_, k) in kc], δrA, δrB, kc, curves)
    end

    _plot_case(out_dir, t, hA, hB, δh, δr, dX, ncontact, inv, clearA, clearB, (rA, zA), (rB, zB), tf,
               levelset_dir, start, ending)
    summary = (β=β, F=F, dh_max=maximum(δh), dr_max=maximum(δr), dX_max=maximum(dX),
               n_start=length(start), n_top=length(top), n_end=length(ending),
               projection_max=maximum(proj), node_inversions_max=maximum(inv; init=0),
               first_node_inversion_t=something(findfirst(>(0), inv), 0) * dt,
               plate_clearance_max=maximum(clearA),
               levelset_clearance_max=maximum(clearB),
               dh_tfem_plate=tf === nothing ? NaN : abs(hA[length(tf.h)] - tf.h[end]) / tf.h[end],
               dh_tfem_levelset=tf === nothing ? NaN : abs(hB[length(tf.h)] - tf.h[end]) / tf.h[end],
               dr_tfem_plate=tf === nothing ? NaN : tf.δrA[end],
               dr_tfem_levelset=tf === nothing ? NaN : tf.δrB[end])
    return summary
end

# Floor for log axes: exact zeros (identical runs) would vanish.
_floor(v) = max.(v, 1e-16)

function _plot_case(out_dir, t, hA, hB, δh, δr, dX, ncontact, inv, clearA, clearB, A, B, tf,
                    levelset_dir, start, ending)
    p = plot(t, hA; label="plate (A)", lw=2, color=:steelblue, xlabel="t (s)", ylabel="h (mm)",
             title="Height")
    plot!(p, t, hB; label="level-set probe (B)", lw=2, ls=:dash, color=:darkorange)
    tf === nothing || scatter!(p, tf.t, tf.h; label="TFEM", ms=3, color=:black)
    savefig(p, joinpath(out_dir, "height.pdf"))

    p = plot(t[2:end], _floor(δh[2:end]); yscale=:log10, label="δh", lw=2, color=:darkorange,
             xlabel="t (s)", ylabel="B vs A", title="Level-set probe against the plate", legend=:bottomright)
    plot!(p, t[2:end], _floor(δr[2:end]); label="δr (rel. RMSE of r(z))", lw=2, color=:steelblue)
    plot!(p, t[2:end], _floor(dX[2:end] ./ 40); label="largest node distance / h0", lw=2, ls=:dash,
          color=:black)
    if tf !== nothing
        kh = 1:length(tf.h)
        plot!(p, tf.t[2:end], _floor(abs.(hA[kh][2:end] .- tf.h[2:end]) ./ tf.h[2:end]);
              label="δh plate vs TFEM", lw=1, color=:gray)
        scatter!(p, tf.t_r[2:end], _floor(tf.δrA[2:end]); label="δr plate vs TFEM", ms=3, color=:gray)
    end
    savefig(p, joinpath(out_dir, "errors.pdf"))

    p = plot(t, clearA; label="plate run (A), nodes off the top faces", lw=2, color=:steelblue,
             xlabel="t (s)", ylabel="highest non-contact node - plate (mm)",
             title="Clearance below the plate (> 0: through it)", legend=:bottomright)
    plot!(p, t, clearB; label="level-set run (B), nodes off the contact set", lw=2, ls=:dash,
          color=:darkorange)
    hline!(p, [0.0]; color=:black, label=false)
    q = plot(t, [ncontact[1]; ncontact]; label="nodes in contact", lw=2, color=:darkorange, xlabel="t (s)",
             ylabel="nodes", title="Contact set (B)", legend=:topleft)
    plot!(twinx(q), t, [0; inv]; label="elements inverted at a node only", lw=2, ls=:dash, color=:purple,
          ylabel="elements", legend=:bottomright)
    savefig(plot(p, q; layout=(1, 2), size=(1100, 400), margin=5Plots.mm), joinpath(out_dir, "contact.pdf"))

    (rA, zA), (rB, zB) = A, B
    n = length(t)
    ks = unique([n ÷ 4 + 1, n ÷ 2 + 1, n])   # t = 0 is left out: r = R there zooms into round-off
    panels = map(ks) do k
        q = plot(rA[k], zA[k]; label="plate (A)", lw=2, color=:steelblue, xlabel="r (mm)",
                 ylabel="z (mm)", title=@sprintf("t = %.2f s", t[k]))
        plot!(q, rB[k], zB[k]; label="level set (B)", lw=2, ls=:dash, color=:darkorange)
        if tf !== nothing
            j = findfirst(((_, kk),) -> kk == k, tf.kc)
            j === nothing || plot!(q, tf.curves[tf.kc[j][1]].r, tf.curves[tf.kc[j][1]].z; label="TFEM",
                                   lw=1, color=:black)
        end
        q
    end
    savefig(plot(panels...; layout=(1, length(panels)), size=(1100, 380), margin=5Plots.mm),
            joinpath(out_dir, "free_surface.pdf"))

    X1 = _read(last(_node_files(levelset_dir)))
    joined = setdiff(ending, start)
    p = scatter(X1[1, :], X1[2, :], X1[3, :]; ms=1, color=:lightgray, label="nodes at the end",
                title="Contact set (B)", camera=(30, 25))
    scatter!(p, X1[1, start], X1[2, start], X1[3, start]; ms=3, color=:darkorange, label="start set")
    isempty(joined) || scatter!(p, X1[1, joined], X1[2, joined], X1[3, joined]; ms=4, color=:red,
                                label="joined")
    savefig(p, joinpath(out_dir, "contact_set.pdf"))
end

"""
    contact_gif(model, levelset_dir, out_file; dt, duration=10.0)

Animation of a level-set run: the mesh's boundary edges, the plates, the start contact set (orange) and
the nodes that joined later (red, from the step after they joined), in a 3D view and a view from above.
The title gives t, the contact count and the elements inverted at a node only. Plays in about
`duration` seconds: 20 fps (a GIF stores delays in hundredths of a second, and many players slow down
delays under 2), every `stride`-th step.
"""
function contact_gif(model, levelset_dir, out_file; dt, duration=10.0)
    files = _node_files(levelset_dir)
    data = joinpath(levelset_dir, "data")
    h = vec(_read(joinpath(data, "h.csv")))
    joined_after = Int.(_read(joinpath(data, "contact_joined_after.csv")))
    inv_file = joinpath(data, "node_inversions.csv")
    inv = isfile(inv_file) ? [0; vec(Int.(_read(inv_file)))] : zeros(Int, length(files))
    edges, _ = smearFEM._tet_boundary_paths(Matrix(model.mesh_x.IEN))
    X0, Xend = _read(first(files)), _read(last(files))
    top_plate = plate_frames(X0, unique(vec(model.mesh_x.IEN_top)), [diff(h)'; zeros(2, length(h) - 1)])
    table = bottom_plate_frame(X0, unique(vec(model.mesh_x.IEN_bottom)))
    start = joined_after[joined_after[:, 2] .== 0, 1]
    R = maximum(hypot.(Xend[1, :], Xend[2, :])) + 5     # room for the bulge at the end

    fps = 20
    stride = max(1, round(Int, length(files) / (fps * duration)))
    frames = unique([1:stride:length(files); length(files)])
    anim = @animate for i in frames
        X = _read(files[i])
        now = joined_after[joined_after[:, 2] .< i, 1]   # entry i is the geometry after step i - 1
        joined = setdiff(now, start)
        line(k) = [v for path in edges for v in (X[k, path]..., NaN)]
        function panel(cam, plates)
            p = plot(line(1), line(2), line(3); color=:gray65, lw=0.6, label="", camera=cam,
                     xlims=(-R, R), ylims=(-R, R), zlims=(-3, maximum(h) + 3), aspect_ratio=:equal,
                     xlabel="x (mm)", ylabel="y (mm)", zlabel="z (mm)", legend=:bottomright)
            plates && foreach(pl -> smearFEM._draw_plate!(p, pl, i), (top_plate, table))
            scatter3d!(p, X[1, start], X[2, start], X[3, start]; ms=2, mc=:darkorange, msw=0,
                       label="start contact")
            isempty(joined) || scatter3d!(p, X[1, joined], X[2, joined], X[3, joined]; ms=6, mc=:red,
                                         msw=0, label="joined")
            return p
        end
        plot(panel((30, 15), true), panel((0, 90), false); layout=(1, 2), size=(1100, 540),
             plot_title=@sprintf("t = %.1f s   contact %d nodes (%d joined)   elements inverted at a node: %d",
                                 (i - 1) * dt, length(now), length(joined), inv[i]),
             plot_titlefontsize=11)
    end
    gif(anim, out_file; fps)
    return out_file
end

"""
    contact_gifs(; shape=:Tet, nz=6, sim_time=60.0, duration=10.0)

`contact_gif` of every growing-set run of `main`'s cases, into `comparison_update/contact.gif`.
"""
function contact_gifs(; shape=:Tet, nz=6, sim_time=60.0, duration=10.0)
    proot, oroot = plate_root(shape, nz, sim_time), out_root(shape, nz, sim_time)
    for c in filter(d -> startswith(d, "beta_"), readdir(oroot))
        run = joinpath(oroot, c, "levelset_update")
        isdir(run) || continue
        model, scene, _ = case_from_plate(joinpath(proot, c); shape, nz)
        @info "GIF of $c"
        contact_gif(model, run, joinpath(oroot, c, "comparison_update", "contact.gif"); dt=scene.t_steps, duration)
    end
end

# Boundary faces of a Tet10 mesh as 6-node triangles in VTK's order (corners, then the mid-nodes of
# edges 12, 23, 31): faces that only one element has.
function _boundary_tri6(IEN::AbstractMatrix{Int})
    mid = Dict((a, b) => m for (a, m, b) in smearFEM._TET_EDGES)
    edge(e, a, b) = IEN[get(mid, (a, b), get(mid, (b, a), 0)), e]
    count = Dict{NTuple{3,Int},Int}()
    for e in axes(IEN, 2), f in smearFEM._TET_FACES
        key = Tuple(sort(IEN[collect(f), e]))
        count[key] = get(count, key, 0) + 1
    end
    faces = Vector{Vector{Int}}()
    for e in axes(IEN, 2), (a, b, c) in smearFEM._TET_FACES
        count[Tuple(sort(IEN[[a, b, c], e]))] == 1 || continue
        push!(faces, [IEN[a, e], IEN[b, e], IEN[c, e], edge(e, a, b), edge(e, b, c), edge(e, c, a)])
    end
    return faces
end

"""
    contact_vtk(model, levelset_dir; dt) -> String

The contact surface of a level-set run as its own ParaView series, to open over the run's
`geometry.pvd`, `pressure.pvd` and `velocity.pvd` (same time axis: the step number):
- `data/vtkFiles/contact.pvd`: the contact surface mesh at each step, the boundary faces (6-node
  triangles) with all six nodes in contact (the solver's slip faces). Cell field `joined`: 1 for a face
  with a node that joined after the start. Field data `t_s`.
- `data/vtkFiles/contact_nodes.pvd`: every node in contact, as points, with `joined` (a joined rim
  node seldom completes a face, so it shows here first).
"""
function contact_vtk(model, levelset_dir; dt)
    files = _node_files(levelset_dir)
    data = joinpath(levelset_dir, "data")
    ja = Int.(_read(joinpath(data, "contact_joined_after.csv")))
    after = fill(-1, size(model.mesh_x.NodeList, 2))
    after[ja[:, 1]] = ja[:, 2]
    faces = _boundary_tri6(Matrix(model.mesh_x.IEN))
    dir = mkpath(joinpath(data, "vtkFiles"))
    collection(name) = paraview_collection(joinpath(dir, name)) do pvd
        for (i, f) in enumerate(files)
            X = _read(f)
            on = findall(a -> 0 <= a < i, after)        # entry i is the geometry after step i - 1
            in_contact = falses(length(after))
            in_contact[on] .= true
            if name == "contact"
                cf = filter(c -> all(in_contact[c]), faces)
                used = sort(unique(reduce(vcat, cf; init=Int[])))
                local_id = Dict(k => j for (j, k) in enumerate(used))
                cells = [MeshCell(VTKCellTypes.VTK_QUADRATIC_TRIANGLE, [local_id[k] for k in c]) for c in cf]
                vtk = vtk_grid(joinpath(dir, "contact_$i"), X[:, used], cells)
                vtk["joined", VTKCellData()] = [Int(any(>(0), after[c])) for c in cf]
            else
                vtk = vtk_grid(joinpath(dir, "contact_nodes_$i"), X[:, on],
                               [MeshCell(VTKCellTypes.VTK_VERTEX, [j]) for j in eachindex(on)])
                vtk["joined", VTKPointData()] = Int.(after[on] .> 0)
            end
            vtk["t_s", VTKFieldData()] = (i - 1) * dt
            pvd[i - 1] = vtk
            vtk_save(vtk)
        end
    end
    collection("contact_nodes")
    collection("contact")
    return joinpath(dir, "contact.pvd")
end

"""
    contact_surface_gif(levelset_dir, out_gif; duration=10.0, pvbatch="/opt/ParaView/bin/pvbatch")

GIF of a run's `contact.pvd` (write it with `contact_vtk` first), rendered by ParaView's `pvbatch` with
`contact_surface_view.py`: the surface at an angle and from straight above, faces grey (free),
orange (in contact from the start) or red (in contact after a node joined), joined nodes as red dots.
At most 200 frames, played in `duration` s.
"""
function contact_surface_gif(levelset_dir, out_gif; duration=10.0, pvbatch="/opt/ParaView/bin/pvbatch")
    pvd = joinpath(levelset_dir, "data", "vtkFiles", "contact.pvd")
    frames = mktempdir()
    Base.run(`$pvbatch --force-offscreen-rendering $(joinpath(@__DIR__, "contact_surface_view.py")) $pvd $frames 200`)
    fps = round(Int, count(endswith(".png"), readdir(frames)) / duration)   # strided frames play in ~duration
    palette = joinpath(frames, "palette.png")
    Base.run(`ffmpeg -v error -y -framerate $fps -i $(joinpath(frames, "f_%04d.png")) -vf palettegen $palette`)
    Base.run(`ffmpeg -v error -y -framerate $fps -i $(joinpath(frames, "f_%04d.png")) -i $palette -lavfi paletteuse $out_gif`)
    return out_gif
end

"""
    contact_vtks(; shape=:Tet, nz=6, sim_time=60.0)

`contact_vtk` and `contact_surface_gif` (into `comparison_update/contact_surface.gif`) of every growing-set run of `main`'s cases.
"""
function contact_vtks(; shape=:Tet, nz=6, sim_time=60.0)
    proot, oroot = plate_root(shape, nz, sim_time), out_root(shape, nz, sim_time)
    for c in filter(d -> startswith(d, "beta_"), readdir(oroot))
        run = joinpath(oroot, c, "levelset_update")
        isdir(run) || continue
        model, scene, _ = case_from_plate(joinpath(proot, c); shape, nz)
        @info "contact.pvd of $c: " * contact_vtk(model, run; dt=scene.t_steps)
        @info "Contact surface GIF: " * contact_surface_gif(run, joinpath(oroot, c, "comparison_update",
                                                                         "contact_surface.gif"))
    end
end

"""
    run_case(plate_dir, out_dir; shape=:Tet, nz=6, contact_update=true, force=false)

Level-set run of the plate run's case into `out_dir/levelset_update` (or `levelset_fixed`) and its
comparison into `out_dir/comparison_update` (or `_fixed`). Returns the comparison's summary.
"""
function run_case(plate_dir, out_dir; shape=:Tet, nz=6, contact_update=true, force=false)
    tag = contact_update ? "update" : "fixed"
    model, scene, p = case_from_plate(plate_dir; shape, nz)
    _complete(plate_dir, _steps(scene)) || throw(ArgumentError("no complete plate run in $plate_dir"))
    ls = run_levelset(model, scene, joinpath(out_dir, "levelset_$tag"); contact_update, force)
    return compare_runs(plate_dir, ls, joinpath(out_dir, "comparison_$tag"), scene.t_steps;
                        β=p["β"][1], F=-scene.cParam[1])
end

"""
    main(; shape=:Tet, nz=6, sim_time=20.0, contact_update=true, force=false)

Every paper-1 slip case under `plate_root(shape, nz, sim_time)` (make them with `single_simulation.jl
paper1_slip`): level-set run, comparison, and a table across β in `summary_<update|fixed>.csv`.
"""
function main(; shape=:Tet, nz=6, sim_time=20.0, contact_update=true, force=false)
    proot, oroot = plate_root(shape, nz, sim_time), out_root(shape, nz, sim_time)
    cases = sort(filter(d -> startswith(d, "beta_"), readdir(proot)); by=d -> parse(Float64, d[6:end]))
    isempty(cases) && throw(ArgumentError("no plate runs in $proot: run single_simulation.jl paper1_slip $sim_time"))
    rows = [run_case(joinpath(proot, c), joinpath(oroot, c); shape, nz, contact_update, force) for c in cases]

    tag = contact_update ? "update" : "fixed"
    keys_ = collect(keys(first(rows)))
    open(joinpath(oroot, "summary_$tag.csv"), "w") do io
        println(io, join(string.(keys_), ","))
        writedlm(io, [r[k] for r in rows, k in keys_], ',')
    end
    for r in rows
        @info @sprintf("β %7.2f: B vs A δh %.1e δr %.1e dX %.1e mm | contact %d -> %d (top %d) | proj %.1e | clearance plate %.3f, level set %.3f mm",
                       r.β, r.dh_max, r.dr_max, r.dX_max, r.n_start, r.n_end, r.n_top,
                       r.projection_max, r.plate_clearance_max, r.levelset_clearance_max)
    end
    @info "Results in $oroot"
    return rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    simtime_arg = filter(startswith("--simtime="), ARGS)
    T = isempty(simtime_arg) ? 20.0 : parse(Float64, split(only(simtime_arg), "=")[2])
    main(; sim_time=T, contact_update=!("--fixed" in ARGS), force="--force" in ARGS)
end
