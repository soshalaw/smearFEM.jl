# Node-to-surface matching (volume_fill.tex Part I): each FE surface node searches the observed surface along
# its own normal. One matcher for the volume fill (`_corridor_visibility`) and the estimation cost
# (`NormalSearchCost`), so the two cannot pair a node differently.

# v of a node with surface near it but no gated match: a label only, the diffusion places it.
const _IN_BETWEEN = 0.5

"""
    _match_along_normal(x, n̂, points, normals; reach, width, min_cos, partial_patch=0.0) -> (; matched, v)

For each node (columns of `x`, unit outward normals `n̂`) the observed points in its corridor x + t n̂
(|t| ≤ `reach`, at most `width` off the line); of those whose normal faces the same way as n̂ (one facing
away is the far side; NaN normals are skipped), the one with the smallest |t| is the node's crossing. It is
the node's match (`matched[i]` its index, v = 1) when the normals agree (cos ≥ `min_cos`), else the node is
in between (v = 1/2, `matched[i]` = 0). Without a crossing, any point inside the partial patch (a cube of edge
`partial_patch` centred on the node) makes the node in between; otherwise v = 0.
"""
function _match_along_normal(x::AbstractMatrix{Float64}, n̂::AbstractMatrix{Float64},
                             points::AbstractMatrix{Float64}, normals::AbstractMatrix{Float64};
                             reach::Real, width::Real, min_cos::Real, partial_patch::Real=0.0)
    matched, v = zeros(Int, size(x, 2)), zeros(size(x, 2))
    size(points, 2) == 0 && return (; matched, v)
    tree = KDTree(points)
    half = partial_patch / 2
    # one ball holds both the corridor and the partial patch
    radius = max(hypot(reach, width), half * sqrt(3))
    for i in axes(x, 2)
        best, best_t, near = 0, Inf, false
        for j in inrange(tree, x[:, i], radius)
            δx, δy, δz = points[1, j] - x[1, i], points[2, j] - x[2, i], points[3, j] - x[3, i]
            near |= max(abs(δx), abs(δy), abs(δz)) <= half
            t = n̂[1, i] * δx + n̂[2, i] * δy + n̂[3, i] * δz
            (abs(t) <= reach && abs(t) < best_t) || continue
            δx^2 + δy^2 + δz^2 - t^2 <= width^2 || continue             # lateral distance
            n̂[1, i] * normals[1, j] + n̂[2, i] * normals[2, j] + n̂[3, i] * normals[3, j] > 0 || continue
            best, best_t = j, abs(t)
        end
        if best > 0 && _normals_agree(view(n̂, :, i), view(normals, :, best), min_cos)
            matched[i], v[i] = best, 1.0
        elseif best > 0 || near
            v[i] = _IN_BETWEEN
        end
    end
    return (; matched, v)
end
