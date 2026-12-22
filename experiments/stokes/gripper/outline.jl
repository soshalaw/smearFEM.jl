# Top-view outline of the body and the letters it should become: the shadow of the free surface on the table
# (rasterised), the target letters as a 40 mm square minus removal polygons, and the match (IoU over shifts).

"""
    Raster(x0, y0, h, nx, ny)

A pixel grid on the table: pixel (i, j) has its centre at (x0 + (i − 1/2) h, y0 + (j − 1/2) h).
"""
struct Raster
    x0::Float64
    y0::Float64
    h::Float64
    nx::Int
    ny::Int
end

_centres(r::Raster) = (r.x0 .+ ((1:r.nx) .- 0.5) .* r.h, r.y0 .+ ((1:r.ny) .- 0.5) .* r.h)

"""
    body_raster(X; h=0.25, margin=6.0) -> Raster

A raster of pixel size `h` (mm) over the bounding box of the node positions X in x, y plus `margin`, so it
follows the body wherever it has moved.
"""
function body_raster(X::AbstractMatrix; h=0.25, margin=6.0)
    x0, x1 = extrema(view(X, 1, :))
    y0, y1 = extrema(view(X, 2, :))
    return Raster(x0 - margin, y0 - margin, h, ceil(Int, (x1 - x0 + 2margin) / h),
                  ceil(Int, (y1 - y0 + 2margin) / h))
end

# Mark the pixel centres inside triangle (a, b, c) (xy).
function _fill_triangle!(mask::BitMatrix, r::Raster, a, b, c)
    det = (b[1] - a[1]) * (c[2] - a[2]) - (c[1] - a[1]) * (b[2] - a[2])
    abs(det) < 1e-14 && return mask
    i0 = max(1, floor(Int, (min(a[1], b[1], c[1]) - r.x0) / r.h))
    i1 = min(r.nx, ceil(Int, (max(a[1], b[1], c[1]) - r.x0) / r.h) + 1)
    j0 = max(1, floor(Int, (min(a[2], b[2], c[2]) - r.y0) / r.h))
    j1 = min(r.ny, ceil(Int, (max(a[2], b[2], c[2]) - r.y0) / r.h) + 1)
    for j in j0:j1, i in i0:i1
        px, py = r.x0 + (i - 0.5) * r.h, r.y0 + (j - 0.5) * r.h
        l1 = ((b[1] - px) * (c[2] - py) - (c[1] - px) * (b[2] - py)) / det
        l2 = ((c[1] - px) * (a[2] - py) - (a[1] - px) * (c[2] - py)) / det
        l1 >= 0 && l2 >= 0 && 1 - l1 - l2 >= 0 && (mask[i, j] = true)
    end
    return mask
end

"""
    shadow(mdl, X, raster) -> BitMatrix

The body's shadow on the table seen from above: the free-surface faces (`mesh_u.IEN_sides`, Tri6, each split
into four straight triangles through its mid-nodes) at node positions X, projected on xy and rasterised (pixel
centres).
"""
function shadow(mdl::Stokes, X::AbstractMatrix, raster::Raster)
    F = mdl.mesh_u.IEN_sides
    size(F, 1) == 6 ||
        throw(ArgumentError("shadow needs Tri6 free-surface faces, got $(size(F, 1)) nodes a face"))
    mask = falses(raster.nx, raster.ny)
    for f in axes(F, 2)
        p = [view(X, 1:2, F[k, f]) for k in 1:6]
        for (a, b, c) in ((1, 4, 6), (4, 2, 5), (6, 5, 3), (4, 5, 6))
            _fill_triangle!(mask, raster, p[a], p[b], p[c])
        end
    end
    return mask
end

# The target letters: a 40 mm square centred at the origin minus these polygons (mm; spec "Target letters").
const LETTERS = Dict(
    :X => [[(-12.0, 20.0), (0.0, 8.0), (12.0, 20.0)], [(-12.0, -20.0), (12.0, -20.0), (0.0, -8.0)],
           [(20.0, -12.0), (20.0, 12.0), (8.0, 0.0)], [(-20.0, -12.0), (-8.0, 0.0), (-20.0, 12.0)]],
    :M => [[(-10.0, 20.0), (0.0, 8.0), (10.0, 20.0)],
           [(-6.0, -20.0), (6.0, -20.0), (6.0, -6.0), (0.0, -2.0), (-6.0, -6.0)]],
    :A => [[(-20.0, 20.0), (-20.0, 0.0), (-6.0, 20.0)], [(20.0, 20.0), (6.0, 20.0), (20.0, 0.0)],
           [(-6.0, -20.0), (6.0, -20.0), (6.0, -8.0), (-6.0, -8.0)]],
    :S => [[(6.0, 0.0), (20.0, 0.0), (20.0, 10.0), (6.0, 10.0)],
           [(-20.0, -10.0), (-6.0, -10.0), (-6.0, 0.0), (-20.0, 0.0)]],
    # the hyphen of "X-MAS": a 40 × 16 bar (63 × 25 mm once scaled to the cube's 1600 mm²)
    :dash => [[(-20.0, 8.0), (20.0, 8.0), (20.0, 20.0), (-20.0, 20.0)],
              [(-20.0, -20.0), (20.0, -20.0), (20.0, -8.0), (-20.0, -8.0)]],
)

# Even-odd point-in-polygon test.
function _inside(poly, x, y)
    c = false
    n = length(poly)
    for k in 1:n
        (xa, ya), (xb, yb) = poly[k], poly[mod1(k + 1, n)]
        ((ya > y) != (yb > y)) && x < xa + (y - ya) * (xb - xa) / (yb - ya) && (c = !c)
    end
    return c
end

"""
    letter_mask(name, raster; shift=(0.0, 0.0), scale=1.0) -> BitMatrix

The target letter `name` (`:X`, `:M`, `:A`, `:S`, `:dash`) on `raster`, scaled by `scale` about its centre
and moved by `shift` (mm): the 40 mm square minus the letter's removal polygons in `LETTERS`.
"""
function letter_mask(name::Symbol, raster::Raster; shift=(0.0, 0.0), scale=1.0)
    polys = LETTERS[name]
    xs, ys = _centres(raster)
    mask = falses(raster.nx, raster.ny)
    for (j, y) in enumerate(ys), (i, x) in enumerate(xs)
        u, v = (x - shift[1]) / scale, (y - shift[2]) / scale
        abs(u) <= 20 && abs(v) <= 20 && !any(p -> _inside(p, u, v), polys) && (mask[i, j] = true)
    end
    return mask
end

"""
    mask_centroid(mask, raster) -> Vector{Float64}

The centroid (x, y, mm) of the pixels set in `mask`.
"""
function mask_centroid(mask::AbstractMatrix{Bool}, raster::Raster)
    xs, ys = _centres(raster)
    idx = findall(mask)
    isempty(idx) && throw(ArgumentError("empty mask"))
    return [sum(xs[I[1]] for I in idx), sum(ys[I[2]] for I in idx)] ./ length(idx)
end

# Area (mm²) of a letter at scale 1: the square minus its removal polygons (shoelace; they lie inside it
# and do not overlap).
_poly_area(p) = abs(sum(p[i][1] * p[mod1(i + 1, end)][2] - p[mod1(i + 1, end)][1] * p[i][2]
                        for i in eachindex(p))) / 2
letter_area(name::Symbol) = 1600.0 - sum(_poly_area, LETTERS[name])

_iou(a, b) = (u = count(a .| b); u == 0 ? 0.0 : count(a .& b) / u)

# `m` moved by (di, dj) whole pixels, emptied where it comes in.
function _shift_pixels(m::BitMatrix, di::Int, dj::Int)
    out = falses(size(m))
    nx, ny = size(m)
    for j in max(1, 1 + dj):min(ny, ny + dj), i in max(1, 1 + di):min(nx, nx + di)
        out[i, j] = m[i - di, j - dj]
    end
    return out
end

"""
    match_score(sh, target, raster; search=4.0, step=0.5) -> (iou, shift, scale)

The best intersection over union of the shadow `sh` with the target over shifts of the target within ±`search`
mm in x and y (grid `step`): `target` a letter `Symbol` or a `BitMatrix` on the same raster (moved by whole
pixels, scale 1). A letter is scaled to the shadow's area, √(A_shadow / A_letter): the material is
incompressible, so a pinch moves material and keeps the area of the shadow nearly unchanged, and a letter at
the cube's size could never be reached. Returns the IoU, the shift (mm) and the scale that gave it.
"""
function match_score(sh::BitMatrix, target, raster::Raster; search=4.0, step=0.5)
    shifts = collect(-search:step:search)
    scale = target isa Symbol ? sqrt(count(sh) * raster.h^2 / letter_area(target)) : 1.0
    best, at = -1.0, (0.0, 0.0)
    for sx in shifts, sy in shifts
        t = target isa Symbol ? letter_mask(target, raster; shift=(sx, sy), scale) :
            _shift_pixels(target, round(Int, sx / raster.h), round(Int, sy / raster.h))
        v = _iou(sh, t)
        v > best && ((best, at) = (v, (sx, sy)))
    end
    return best, at, scale
end
