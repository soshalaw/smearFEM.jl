"""
    volume_correspondences(mdl::LinearElasticity, nodes, field; gate) -> (nodes, normals, d)

Constraints of the volume update ([`volume_update!`](@ref)) from the measured surface: each
candidate node is paired with a zero crossing of φ_s exactly as [`GatedClosestPointCost`](@ref)
pairs it (the closest crossing inside the node's patch or ball, kept when its normal agrees with
the node's outward normal within `gate.max_angle_deg`), and is moved along the crossing's normal
n_c onto the plane through the crossing c: `d = n_c·(c − x)`. Only the normal distance is
prescribed, so how far along the surface the nearest crossing lies does not matter. Nodes without
a kept pair (hidden or unobserved surface) are left out, i.e. free.

# Arguments
- `mdl::LinearElasticity`: Model at its current geometry (`mdl.mesh.NodeList`).
- `nodes::AbstractVector{Int}`: Candidate surface nodes, e.g. the side nodes.
- `field`: The perception field, `(; phi, grid)`: φ_s [mm] and its [`PerceptionGrid`](@ref).
- `gate::GatedClosestPointCost`: The search region and normal tolerance.

# Returns
- `nodes::Vector{Int}`: Paired nodes.
- `normals::Matrix{Float64}`: (3, length(nodes)) unit normals n_c of their crossings.
- `d::Vector{Float64}`: Displacement of each node along its normal [mm].
"""
function volume_correspondences(mdl::LinearElasticity, nodes::AbstractVector{Int}, field;
                                gate::GatedClosestPointCost)
    X = mdl.mesh.NodeList
    x = X[:, nodes]
    crossings, crossing_normals = zero_crossings(field.phi, field.grid)
    pairs = _gated_pairs(gate, x, _boundary_normals(mdl.mesh, X, nodes), crossings, crossing_normals)
    s, o = pairs[:, 1], pairs[:, 2]
    normals = crossing_normals[:, o]
    d = vec(sum(normals .* (crossings[:, o] .- x[:, s]); dims=1))
    return collect(nodes[s]), normals, d
end
