# Views of a sculpted letter: ParaView series with the fingers, the pinch table, a top-view GIF and the
# combined "X MAS" picture. Include after gripper.jl, outline.jl and planner.jl.

using WriteVTK
using Plots
using Printf

# Every frame of a letter's run, over all pinches: the model it is on (remeshes change it), the shape, the
# nodal velocity of the step that leaves it (zero at the end of a pinch), the two finger centres, the pinch.
function letter_frames(history)
    frames = NamedTuple[]
    for (k, h) in enumerate(history)
        segs = h.run.segments
        for (j, (model, res)) in enumerate(segs)
            n = res.steps_done
            for i in 1:n
                push!(frames, (; model, X=res.pos3D[i], v=res.velocity[i], xA=res.probe_position[:, 1, i],
                               xB=res.probe_position[:, 2, i], pinch=k, θ=h.action.θ))
            end
            if j == length(segs)
                push!(frames, (; model, X=res.pos3D[n + 1], v=zero(res.velocity[max(n, 1)]),
                               xA=res.probe_position[:, 1, n + 1], xB=res.probe_position[:, 2, n + 1],
                               pinch=k, θ=h.action.θ))
            end
        end
    end
    return frames
end

# The 8 corners of a finger's bounding box at centre c (the rounding is not drawn), VTK hexahedron order.
function finger_corners(g::Gripper, θ, c)
    hx, hy, hz = g.thickness / 2, g.width / 2, (g.zhi - g.zlo) / 2
    cθ, sθ = cosd(θ), sind(θ)
    local_pts = ((-hx, -hy, -hz), (hx, -hy, -hz), (hx, hy, -hz), (-hx, hy, -hz),
                 (-hx, -hy, hz), (hx, -hy, hz), (hx, hy, hz), (-hx, hy, hz))
    return reduce(hcat, [[c[1] + cθ * p[1] - sθ * p[2], c[2] + sθ * p[1] + cθ * p[2], c[3] + p[3]]
                         for p in local_pts])
end

# A finger's cross-section seen from above: the rectangle thickness × width with its vertical edges rounded
# by g.radius (a circle for a cylindrical finger), `n` points per quarter arc, counter-clockwise, at centre c.
function finger_section(g::Gripper, θ, c; n=8)
    hx, hy, r = g.thickness / 2, g.width / 2, g.radius
    pts = Tuple{Float64, Float64}[]
    for (cx, cy, a0) in ((hx - r, hy - r, 0.0), (-(hx - r), hy - r, 90.0), (-(hx - r), -(hy - r), 180.0),
                         (hx - r, -(hy - r), 270.0))
        for t in range(a0, a0 + 90; length=n + 1)[1:n]   # the next arc starts where this one ends
            push!(pts, (cx + r * cosd(t), cy + r * sind(t)))
        end
    end
    cθ, sθ = cosd(θ), sind(θ)
    return [c[1] + cθ * p[1] - sθ * p[2] for p in pts], [c[2] + sθ * p[1] + cθ * p[2] for p in pts]
end

# Finger outline seen from above (closed polygon, x and y).
function finger_outline(g::Gripper, θ, c)
    x, y = finger_section(g, θ, c)
    return [x; x[1]], [y; y[1]]
end

# A finger as a prism of its rounded cross-section (points, cells): bottom and top polygons and side quads.
function finger_prism(g::Gripper, θ, c, offset::Int)
    x, y = finger_section(g, θ, c)
    m = length(x)
    hz = (g.zhi - g.zlo) / 2
    P = hcat(vcat(x', y', fill(c[3] - hz, 1, m)), vcat(x', y', fill(c[3] + hz, 1, m)))
    cells = [MeshCell(VTKCellTypes.VTK_POLYGON, offset .+ (m:-1:1)),
             MeshCell(VTKCellTypes.VTK_POLYGON, offset .+ m .+ (1:m))]
    for i in 1:m
        j = i % m + 1
        push!(cells, MeshCell(VTKCellTypes.VTK_QUAD, offset .+ [i, j, m + j, m + i]))
    end
    return P, cells
end

"""
    write_letter_series(dir, history, g) -> nframes

ParaView series of a sculpted letter under `dir/data/vtkFiles`: `geometry_<k>.vtu` (quadratic tets, point data
v = nodal velocity, mm/s) with `geometry.pvd`, and `fingers_<k>.vtu` (the two fingers as the hexahedra of
their bounding boxes) with `fingers.pvd`, frames numbered from 1 over all pinches (time = frame index). Also
`dir/plan.csv`, one row per pinch.
"""
function write_letter_series(dir::AbstractString, history, g::Gripper)
    vtk = joinpath(dir, "data", "vtkFiles")
    mkpath(vtk)
    frames = letter_frames(history)
    paraview_collection(joinpath(vtk, "geometry")) do gp
        paraview_collection(joinpath(vtk, "fingers")) do fp
            for (k, f) in enumerate(frames)
                IEN = f.model.mesh_x.IEN
                cells = [MeshCell(VTKCellTypes.VTK_QUADRATIC_TETRA, IEN[:, e]) for e in axes(IEN, 2)]
                vtk_grid(joinpath(vtk, "geometry_$k"), f.X, cells) do v
                    v["v", VTKPointData()] = f.v
                    v["pinch", VTKFieldData()] = f.pinch
                    gp[k - 1] = v
                end
                PA, cA = finger_prism(g, f.θ, f.xA, 0)
                PB, cB = finger_prism(g, f.θ, f.xB, size(PA, 2))
                P, fc = hcat(PA, PB), vcat(cA, cB)
                vtk_grid(joinpath(vtk, "fingers_$k"), P, fc) do v
                    v["finger", VTKCellData()] = [fill(1, length(cA)); fill(2, length(cB))]
                    fp[k - 1] = v
                end
            end
        end
    end
    open(joinpath(dir, "plan.csv"), "w") do io
        println(io, "pinch,theta_deg,s_mm,d_mm,d_done_mm,prescore_mm2,iou_before,iou_pred,iou_plant,",
                "F_A,F_B,steps,folded,remeshes,wall_s")
        for (k, h) in enumerate(history)
            a, r = h.action, h.run
            row = findfirst(l -> l.θ == a.θ && l.s == a.s && l.d == a.d, h.log)
            pre = row === nothing ? NaN : h.log[row].prescore
            steps = sum(res.steps_done for (_, res) in r.segments)
            folded = any(res.folded for (_, res) in r.segments)
            @printf(io, "%d,%.1f,%.2f,%.2f,%.4f,%.2f,%.5f,%.5f,%.5f,%.6g,%.6g,%d,%s,%d,%.1f\n", k, a.θ, a.s,
                    a.d, r.d_done, pre, h.iou_before, h.iou_pred, h.iou_achieved, hypot(h.force_A...),
                    hypot(h.force_B...), steps, folded, h.remeshes, h.wall)
        end
    end
    return length(frames)
end

# One raster that holds every frame of every given frame list (bbox of all shapes + margin).
function common_raster(framesets; h=0.25, margin=12.0)
    x0 = minimum(minimum(view(f.X, 1, :)) for fs in framesets for f in fs)
    x1 = maximum(maximum(view(f.X, 1, :)) for fs in framesets for f in fs)
    y0 = minimum(minimum(view(f.X, 2, :)) for fs in framesets for f in fs)
    y1 = maximum(maximum(view(f.X, 2, :)) for fs in framesets for f in fs)
    return Raster(x0 - margin, y0 - margin, h, ceil(Int, (x1 - x0 + 2margin) / h),
                  ceil(Int, (y1 - y0 + 2margin) / h))
end

_mask_xy(r::Raster, m) = (xs = _centres(r); (xs[1], xs[2], Float64.(m)'))

function _top_panel(r::Raster, sh, target; title="", fingers=nothing, g=nothing, θ=0.0)
    xs, ys, M = _mask_xy(r, sh)
    p = heatmap(xs, ys, M; c=cgrad([:white, :gray55]), clims=(0, 1), colorbar=false, aspect_ratio=:equal,
                xlims=extrema(xs), ylims=extrema(ys), xlabel="x (mm)", ylabel="y (mm)", title,
                titlefontsize=10, framestyle=:box)
    _, _, T = _mask_xy(r, target)
    contour!(p, xs, ys, T; levels=[0.5], c=:red, lw=1.5, ls=:dash, colorbar=false)
    if fingers !== nothing
        for c in fingers
            fx, fy = finger_outline(g, θ, c)
            plot!(p, fx, fy; seriestype=:shape, c=:royalblue, fillalpha=0.45, lc=:royalblue, label="")
        end
    end
    return p
end

"""
    topview_gif(file, history, letter, g; fps=20) -> file

Top view of the sculpting of `letter`: per frame the shadow of the body (grey), the target outline matched to
the end of the current pinch (red dashed), the two fingers (blue), the pinch number and the IoU with that
target.
"""
function topview_gif(file::AbstractString, history, letter::Symbol, g::Gripper; fps=20)
    frames = letter_frames(history)
    r = common_raster([frames])
    targets = map(eachindex(history)) do k
        last_k = frames[findlast(f -> f.pinch == k, frames)]
        sh = shadow(last_k.model, last_k.X, r)
        _target_mask(letter, sh, r)
    end
    anim = @animate for f in frames
        sh = shadow(f.model, f.X, r)
        iou = _iou(sh, targets[f.pinch])
        _top_panel(r, sh, targets[f.pinch]; fingers=(f.xA, f.xB), g, θ=f.θ,
                   title=@sprintf("%s   pinch %d of %d   θ %.1f°   IoU %.3f", letter, f.pinch,
                                  length(history), f.θ, iou))
        plot!(size=(560, 560))
    end
    gif(anim, file; fps, loop=-1)          # play once, stop on the final shape
    return file
end

"""
    xmas_figure(out, histories) -> (png, gif)

`histories` maps each letter (`:X, :M, :A, :S`) to its sculpt history. Writes `out/xmas.png` (the four final
shadows with their matched targets, X — gap — M A S) and `out/xmas.gif` (all letters advance pinch by pinch
together, one frame per pinch end).
"""
function xmas_figure(out::AbstractString, histories)
    letters = [L for L in (:X, :dash, :M, :A, :S) if haskey(histories, L)]
    ends = Dict(L => letter_frames(histories[L]) for L in letters)
    r = common_raster([ends[L] for L in letters])
    pinch_ends(L) = begin
        fs = ends[L]
        [fs[findlast(f -> f.pinch == k, fs)] for k in eachindex(histories[L])]
    end
    fin = Dict(L => pinch_ends(L) for L in letters)
    function panel(L, k)
        fs = fin[L]
        f = k == 0 || isempty(fs) ? ends[L][1] : fs[min(k, length(fs))]
        sh = shadow(f.model, f.X, r)
        target = _target_mask(L, sh, r)
        _top_panel(r, sh, target; title=@sprintf("%s  (%d pinches, IoU %.3f)", L, min(k, length(fs)),
                                                  _iou(sh, target)))
    end
    function row(k)
        ps = Any[]
        for L in letters
            push!(ps, panel(L, k))
            L == :X && :dash ∉ letters && push!(ps, plot(framestyle=:none))
        end
        return plot(ps...; layout=(1, length(ps)), size=(300 * length(ps), 340), xlabel="", ylabel="",
                    plot_title=k == typemax(Int) ? "X MAS" :
                               k == 0 ? "X MAS   start" : "X MAS   after pinch $k")
    end
    png = joinpath(out, "xmas.png")
    savefig(row(typemax(Int)), png)
    n = maximum(length(fin[L]) for L in letters)
    anim = @animate for k in [0:n; fill(n, 4)]
        row(k)
    end
    gifpath = joinpath(out, "xmas.gif")
    gif(anim, gifpath; fps=1, loop=-1)     # play once, stop on the final shape
    return png, gifpath
end
