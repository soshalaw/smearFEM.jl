# The zero level of a perception field: the twin of smearPerception's `voxels.field_gradient` and
# `voxels.zero_crossings`, so the FE side can match against the field it receives.

# Gradient of a field (NaN where undefined) at voxel I: central differences where both neighbours
# are defined, one-sided where only one is, NaN otherwise.
function _voxel_gradient(phi::AbstractArray{<:Real,3}, I::CartesianIndex{3}, delta::Float64)
    p = Float64(phi[I])
    return ntuple(3) do ax
        e = CartesianIndex(ntuple(k -> k == ax ? 1 : 0, 3))
        lo = checkbounds(Bool, phi, I - e) ? Float64(phi[I - e]) : NaN
        hi = checkbounds(Bool, phi, I + e) ? Float64(phi[I + e]) : NaN
        isfinite(lo) && isfinite(hi) ? (hi - lo) / 2delta :
            isfinite(hi) ? (hi - p) / delta : (p - lo) / delta
    end
end

"""
    zero_crossings(phi, grid) -> (points, normals)

Surface points of a field's zero level and their unit normals, as smearPerception's
`voxels.zero_crossings`: a point on every voxel edge whose two end values are defined and differ
in sign, placed by linear interpolation between them (exact for the trilinear field, which is
linear along an edge). The normal is ∇φ/|∇φ|, the voxels' gradients (central differences,
one-sided next to an undefined voxel) interpolated the same way; it points out of the material
(φ < 0 inside).

# Arguments
- `phi::AbstractArray{<:Real,3}`: Field (nx, ny, nz), e.g. `step.phi` [mm]; NaN where undefined.
- `grid::PerceptionGrid`: Its grid.

# Returns
- `points::Matrix{Float64}`: (3, P) in the world frame [mm].
- `normals::Matrix{Float64}`: (3, P) unit normals; NaN where the gradient is undefined or zero.
"""
function zero_crossings(phi::AbstractArray{<:Real,3}, grid::PerceptionGrid)
    centres = _grid_centres(grid)
    points, normals = Float64[], Float64[]
    for ax in 1:3
        e = CartesianIndex(ntuple(k -> k == ax ? 1 : 0, 3))
        for I in CartesianIndices(phi)
            J = I + e
            checkbounds(Bool, phi, J) || continue
            p0, p1 = Float64(phi[I]), Float64(phi[J])
            (isfinite(p0) && isfinite(p1) && sign(p0) != sign(p1) && p0 != p1) || continue
            t = p0 / (p0 - p1)
            for k in 1:3
                x0, x1 = centres[k][I[k]], centres[k][J[k]]
                push!(points, x0 + t * (x1 - x0))
            end
            g = (1 - t) .* _voxel_gradient(phi, I, grid.delta) .+ t .* _voxel_gradient(phi, J, grid.delta)
            len = norm(g)
            append!(normals, len > 0 ? g ./ len : fill(NaN, 3))
        end
    end
    return reshape(points, 3, :), reshape(normals, 3, :)
end
