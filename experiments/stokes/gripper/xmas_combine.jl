# The combined "X MAS" picture from letters run separately (e.g. in parallel processes): each letter's saved
# shapes are reduced to top-view triangles by shadow_tris.py, rasterised here on one common raster.
#
#   julia --project experiments/stokes/gripper/xmas_combine.jl <out> <X dir> [<dash dir>] <M dir> <A dir>
#         <S dir>
#
# Each letter dir holds data/vtkFiles/geometry_k.vtu (written by xmas.jl); the letter is the dir's name.
# Writes <out>/xmas.png (final shapes) and <out>/xmas.gif (start, then after each pinch).

using smearFEM
include(joinpath(@__DIR__, "outline.jl"))
using DelimitedFiles
using Plots
using Printf

function _target_mask(target::Symbol, sh, raster)
    _, shift, scale = match_score(sh, target, raster)
    return letter_mask(target, raster; shift, scale)
end

function _top_panel(r::Raster, sh, target; title="")
    xs, ys = _centres(r)
    p = heatmap(xs, ys, Float64.(sh)'; c=cgrad([:white, :gray55]), clims=(0, 1), colorbar=false,
                aspect_ratio=:equal, xlims=extrema(xs), ylims=extrema(ys), xlabel="", ylabel="", title,
                titlefontsize=10, framestyle=:box)
    contour!(p, xs, ys, Float64.(target)'; levels=[0.5], c=:red, lw=1.5, ls=:dash, colorbar=false)
    return p
end

# Triangles (rows x1,y1,x2,y2,x3,y3) of each saved shape: tris[k + 1] after pinch k (k = 0: start).
function letter_triangles(dir::AbstractString)
    sdir = joinpath(dir, "shadow")
    run(`python3 -I $(joinpath(@__DIR__, "shadow_tris.py")) $dir $sdir`)
    n = count(f -> occursin(r"^tris_\d+\.csv$", f), readdir(sdir))
    return [readdlm(joinpath(sdir, "tris_$k.csv"), ',', Float64) for k in 0:(n - 1)]
end

function shadow_from_triangles(T::AbstractMatrix, r::Raster)
    mask = falses(r.nx, r.ny)
    for t in axes(T, 1)
        _fill_triangle!(mask, r, T[t, 1:2], T[t, 3:4], T[t, 5:6])
    end
    return mask
end

function xmas_combine(out::AbstractString, dirs::AbstractVector{<:AbstractString}; h=0.25, margin=12.0)
    letters = [Symbol(basename(rstrip(d, '/'))) for d in dirs]
    tris = Dict(L => letter_triangles(d) for (L, d) in zip(letters, dirs))
    all = reduce(vcat, [reduce(vcat, ts) for ts in values(tris)])
    xs, ys = all[:, [1, 3, 5]], all[:, [2, 4, 6]]
    r = Raster(minimum(xs) - margin, minimum(ys) - margin, h,
               ceil(Int, (maximum(xs) - minimum(xs) + 2margin) / h),
               ceil(Int, (maximum(ys) - minimum(ys) + 2margin) / h))
    npinch(L) = length(tris[L]) - 1
    gapless = :dash in letters               # "X-MAS": the hyphen takes the space's place
    word = gapless ? "X-MAS" : "X MAS"
    function panel(L, k)
        k = min(k, npinch(L))
        sh = shadow_from_triangles(tris[L][k + 1], r)
        target = _target_mask(L, sh, r)
        name = L == :dash ? "-" : String(L)
        title = @sprintf("%s  (%d pinches, IoU %.3f)", name, k, _iou(sh, target))
        return _top_panel(r, sh, target; title)
    end
    function row(k, title)
        ps = Any[]
        for L in letters
            push!(ps, panel(L, k))
            L == :X && !gapless && push!(ps, plot(framestyle=:none))
        end
        w = fill(0.235, length(letters))
        :X in letters && !gapless && insert!(w, findfirst(==(:X), letters) + 1, 0.06)   # the word space
        return plot(ps...; layout=grid(1, length(ps); widths=w ./ sum(w)),
                    size=(round(Int, 1280 * sum(w)), 380),
                    plot_title=title, plot_titlevspan=0.08, top_margin=4Plots.mm)
    end
    mkpath(out)
    n = maximum(npinch, letters)
    png = joinpath(out, "xmas.png")
    savefig(row(n, word), png)
    anim = @animate for k in [0:n; fill(n, 4)]
        row(k, k == 0 ? "$word   start" : "$word   after pinch $k")
    end
    gifpath = joinpath(out, "xmas.gif")
    gif(anim, gifpath; fps=1, loop=-1)     # play once, stop on the final shape
    for L in letters
        sh = shadow_from_triangles(tris[L][end], r)
        @info @sprintf("%s: %d pinches, final IoU %.4f", L, npinch(L), _iou(sh, _target_mask(L, sh, r)))
    end
    return png, gifpath
end

if abspath(PROGRAM_FILE) == @__FILE__
    xmas_combine(ARGS[1], ARGS[2:end])
end
