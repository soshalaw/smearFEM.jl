# What the probe experiments share: a run that retries before a fold, the files and ParaView series of a run, and its
# GIFs. Used by probe_sizes.jl, probe_stress.jl and levelset_contact_squeeze.jl.

using smearFEM
using Plots
using Printf
using LinearAlgebra
using WriteVTK

"""
    run_until_fold(build, probe, n) -> (; model, scene, res, x_p, d0, t, n_fold)

`simulate_probe` for `n` steps on what `build(n) -> (model, scene, x_p, d0)` makes. On "folded at step k" with
k > 2 it builds again with k - 1 steps and runs once more (`n_fold = k`); any other error is rethrown.
`t` is the run time of `simulate_probe` in s; `n_fold` is `nothing` when nothing folded.
"""
function run_until_fold(build::Function, probe, n::Int)
    function run(n)
        model, scene, x_p, d0 = build(n)
        kw = x_p === nothing ? (;) : (; x_p)
        t = @elapsed res = simulate_probe(model, scene, probe; kw...)
        return (; model, scene, res, x_p, d0, t)
    end
    try
        return (; run(n)..., n_fold=nothing)
    catch e
        m = match(r"folded at step (\d+)", sprint(showerror, e))
        (m === nothing || parse(Int, m[1]) <= 2) && rethrow()
        k = parse(Int, m[1])
        @warn "fold at step $k: running again to step $(k - 1)"
        return (; run(k - 1)..., n_fold=k)
    end
end

# A UV sphere (triangles) or a square (flat probe), in the probe's frame.
function probe_surface(probe, R; nθ=24, nφ=48, half=40.0)
    if R === nothing
        P = [-half half half -half; -half -half half half; 0.0 0.0 0.0 0.0]
        return P, [MeshCell(VTKCellTypes.VTK_QUAD, [1, 2, 3, 4])]
    end
    P = zeros(3, 0)
    for i in 0:nθ, j in 0:(nφ - 1)
        θ, φ = π * i / nθ, 2π * j / nφ
        P = hcat(P, [R[1] * sin(θ) * cos(φ), R[2] * sin(θ) * sin(φ), R[3] * cos(θ)])
    end
    id(i, j) = i * nφ + mod(j, nφ) + 1
    cells = MeshCell[]
    for i in 0:(nθ - 1), j in 0:(nφ - 1)
        push!(cells, MeshCell(VTKCellTypes.VTK_TRIANGLE, [id(i, j), id(i + 1, j), id(i + 1, j + 1)]))
        push!(cells, MeshCell(VTKCellTypes.VTK_TRIANGLE, [id(i, j), id(i + 1, j + 1), id(i, j + 1)]))
    end
    return P, cells
end

"""
    write_probe_run(dir, model, res; dt, probe, R) -> String

The files of a `simulate_probe` run under `dir/data`: CSVs (time column first) of the probe position, travel, force,
contact count, node inversions, volume and projection, `contact_joined_after.csv` (node, step after which it is in
contact), `write_stokes_scene`'s series, `vtkFiles/contact.pvd` + `contact_nodes.pvd` (`write_contact_series`) and
`vtkFiles/probe.pvd` (the probe's surface; `R` its semi-axes, `nothing` for the flat probe: a square). Returns `dir`.
"""
function write_probe_run(dir, model, res; dt, probe, R)
    data = joinpath(dir, "data")
    n = length(res.velocity)
    t = dt .* (0:n)
    travel = res.probe_position[3, 1] .- res.probe_position[3, :]
    write_csv(joinpath(data, "probe_position"), [t res.probe_position'])
    write_csv(joinpath(data, "travel"), [t travel])
    write_csv(joinpath(data, "force"), [t[2:end] res.force'])
    write_csv(joinpath(data, "contact_count"), [t[1:n] length.(res.contact_history)])
    write_csv(joinpath(data, "node_inversions"), [t[2:end] res.node_inversions])
    write_csv(joinpath(data, "volume"), [t res.volume])
    write_csv(joinpath(data, "projection"), [t[2:end] res.projection])
    join_steps = contact_join_steps(res, model.mesh_u.nNodes)
    joined = findall(>=(0), join_steps)
    write_csv(joinpath(data, "contact_joined_after"), [joined join_steps[joined]])

    pos3D = AbstractArray[X for X in res.pos3D[1:end-1]]      # the geometry each step was solved on
    write_stokes_scene(data, model.mesh_u.NodeList, model.mesh_u.IEN, model.mesh_p.NodeList, model.mesh_p.IEN,
                       model.ne, model.ndim, res.velocity, res.pressure; pos3D,
                       element_shape_u=model.mesh_u.volume_element_shape, basis_order_u=model.mesh_u.basis_order,
                       element_shape_p=model.mesh_p.volume_element_shape, basis_order_p=model.mesh_p.basis_order)
    write_contact_series(data, model, pos3D, join_steps; dt)

    P, cells = probe_surface(probe, R)
    paraview_collection(joinpath(data, "vtkFiles", "probe")) do pvd
        for i in 1:n
            vtk_grid(joinpath(data, "vtkFiles", "probe_$i"), P .+ res.probe_position[:, i], cells) do v
                v["t_s", VTKFieldData()] = (i - 1) * dt
                pvd[i - 1] = v
            end
        end
    end
    return dir
end

"""
    contact_gif(file, model, pos3D, join_steps; dt, probe_position, R=nothing, title="", inversions=nothing,
                views=(:oblique, :section), duration=10.0, fps=20) -> String

Animation of a probe run on a Tet mesh (`ArgumentError` otherwise): the mesh's boundary edges, the contact at the
start (orange) and the nodes that joined later (red, from the entry after they joined), the probe (`R` its
semi-axes, `nothing`: the flat probe). Entry i of `pos3D` and of the 3 × n `probe_position` is the geometry after step
i - 1. `views` is a subset of `:oblique`, `:above` (3D views) and `:section` (the x-z plane, |y| < 3 mm). The
title gives `title`, t, the probe's travel, the contact count and, with `inversions` (one per entry), the elements
inverted at a node only. Plays in about `duration` s: `fps` 20 (many players slow down shorter GIF delays).
"""
function contact_gif(file, model, pos3D, join_steps; dt, probe_position, R=nothing, title="", inversions=nothing,
                     views=(:oblique, :section), duration=10.0, fps=20)
    model.mesh_x.volume_element_shape === :Tet || throw(ArgumentError("contact_gif draws Tet meshes only"))
    n = length(pos3D)
    edges, _ = smearFEM._tet_boundary_paths(Matrix(model.mesh_x.IEN))
    bnd = unique(vcat(edges...))
    start = bnd[join_steps[bnd] .== 0]
    W = maximum(hypot.(pos3D[n][1, :], pos3D[n][2, :])) + 5
    zmax = maximum(pos3D[1][3, :]) + 6
    stride = max(1, round(Int, n / (fps * duration)))
    frames = unique([1:stride:n; n])
    anim = @animate for i in frames
        X, xp = pos3D[i], probe_position[:, i]
        incontact = bnd[0 .<= join_steps[bnd] .< i]
        joined = setdiff(incontact, start)
        panels = map(views) do view
            view === :section ? _section_panel(X, xp, bnd, incontact, R, W, zmax) :
                _surface_panel(X, xp, edges, start, joined, R, W, zmax, view)
        end
        text = @sprintf("%s   t = %.1f s   travel %.2f mm   contact %d nodes (%d joined)", title, (i - 1) * dt,
                        probe_position[3, 1] - xp[3], length(incontact), length(joined))
        inversions === nothing || (text *= "   elements inverted at a node: $(inversions[i])")
        plot(panels...; layout=(1, length(panels)), size=(575 * length(panels), 520), plot_titlefontsize=11,
             plot_title=text)
    end
    gif(anim, file; fps)
    return file
end

# The lower half of the probe as a wireframe (the flat probe: a square), clipped to the view.
function _draw_probe!(p, xp, R, W)
    if R === nothing
        plot!(p, [-W, W, W, -W, -W], [-W, -W, W, W, -W], fill(xp[3], 5); color=:steelblue, lw=1.5, label="probe")
        return p
    end
    a, b, c = R
    clip(x, y, z) = abs(x) <= W && abs(y) <= W ? (x, y, z) : (NaN, NaN, NaN)
    pts(t, f) = clip(xp[1] + a * sin(t) * cos(f), xp[2] + b * sin(t) * sin(f), xp[3] + c * cos(t))
    wire = NTuple{3,Float64}[]
    for f in range(0, 2π; length=25)[1:end-1]          # meridians
        append!(wire, [pts(t, f) for t in range(π / 2, π; length=20)]); push!(wire, (NaN, NaN, NaN))
    end
    for t in range(π / 2, π; length=7)[1:end-1]        # rings
        append!(wire, [pts(t, f) for f in range(0, 2π; length=73)]); push!(wire, (NaN, NaN, NaN))
    end
    plot!(p, first.(wire), getindex.(wire, 2), last.(wire); color=:steelblue, lw=0.8, label="probe")
end

function _surface_panel(X, xp, edges, start, joined, R, W, zmax, view)
    line(k) = [v for path in edges for v in (X[k, path]..., NaN)]
    p = plot(line(1), line(2), line(3); color=:gray65, lw=0.5, label="", camera=view === :above ? (0, 90) : (30, 20),
             xlims=(-W, W), ylims=(-W, W), zlims=(-2, zmax), aspect_ratio=:equal,
             xlabel="x (mm)", ylabel="y (mm)", zlabel="z (mm)", legend=:topright)
    if view === :oblique
        R === nothing && surface!(p, [-W, W], [-W, W], fill(xp[3], 2, 2); color=:steelblue, fillalpha=0.35,
                                  colorbar=false, label="")
        _draw_probe!(p, xp, R, W)
    end
    scatter3d!(p, X[1, start], X[2, start], X[3, start]; ms=2, mc=:darkorange, msw=0, label="start contact")
    isempty(joined) || scatter3d!(p, X[1, joined], X[2, joined], X[3, joined]; ms=4, mc=:red, msw=0, label="joined")
    return p
end

# x-z section: boundary nodes within 3 mm of the plane y = 0, the contact coloured, the probe's section
function _section_panel(X, xp, bnd, incontact, R, W, zmax)
    sec = bnd[abs.(X[2, bnd]) .< 3.0]
    p = scatter(X[1, sec], X[3, sec]; ms=2, mc=:gray55, msw=0, label="boundary nodes (|y| < 3 mm)",
                xlims=(-W, W), ylims=(-2, zmax), aspect_ratio=:equal, xlabel="x (mm)", ylabel="z (mm)",
                legend=:bottomleft)
    ic = intersect(incontact, sec)
    isempty(ic) || scatter!(p, X[1, ic], X[3, ic]; ms=3.5, mc=:red, msw=0, label="contact")
    if R === nothing
        plot!(p, [-W, W], [xp[3], xp[3]]; color=:steelblue, lw=2, label="probe")
    else
        ts = range(0, 2π; length=120)
        plot!(p, xp[1] .+ R[1] .* cos.(ts), xp[3] .+ R[3] .* sin.(ts); color=:steelblue, lw=2, label="probe")
    end
    return p
end

"""
    contact_surface_gif(run_dir, out_gif; duration=10.0, pvbatch="/opt/ParaView/bin/pvbatch") -> String

GIF of a run's `data/vtkFiles/contact.pvd` (`write_probe_run` or `write_contact_series` writes it), rendered by
ParaView's `pvbatch` with `contact_surface_view.py`: the surface at an angle and from straight above, faces grey
(free), orange (in contact from the start) or red (in contact after a node joined), joined nodes as red dots.
At most 200 frames, played in `duration` s.
"""
function contact_surface_gif(run_dir, out_gif; duration=10.0, pvbatch="/opt/ParaView/bin/pvbatch")
    pvd = joinpath(run_dir, "data", "vtkFiles", "contact.pvd")
    frames = mktempdir()
    Base.run(`$pvbatch --force-offscreen-rendering $(joinpath(@__DIR__, "contact_surface_view.py")) $pvd $frames 200`)
    fps = round(Int, count(endswith(".png"), readdir(frames)) / duration)   # strided frames play in ~duration
    palette = joinpath(frames, "palette.png")
    Base.run(`ffmpeg -v error -y -framerate $fps -i $(joinpath(frames, "f_%04d.png")) -vf palettegen $palette`)
    Base.run(`ffmpeg -v error -y -framerate $fps -i $(joinpath(frames, "f_%04d.png")) -i $palette -lavfi paletteuse $out_gif`)
    return out_gif
end
