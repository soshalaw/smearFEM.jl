# The volume update with hole filling (claud_docs/specs/2026-12-01-occlusion-fill-design.md), in the owner's
# four steps: (1) a visibility v per free-surface node, from a search along its normal and, in contact, the
# probe, (2) v = 1 nodes move onto their match and v = 0 nodes keep the prediction, (3) nodes in between are
# filled by diffusing the displacement, (4) the interior follows.

# v of a node with surface near it but no gated match: a label only, the diffusion places it.
const _IN_BETWEEN = 0.5
# [mm] how far behind a probe sample's tangent plane a point must be to count as inside
const _INSIDE_TOL = 1e-9

# Displacement of x onto the plane through the observed point c along its normal n: (n̂·(c − x)) n̂.
function _onto_plane(x::AbstractVector, c::AbstractVector, n::AbstractVector)
    n̂ = n / norm(n)
    return dot(n̂, c - x) * n̂
end

"""
    _corridor_visibility(x, n̂, points, normals, width, cap, partial_patch, min_cos) -> (v, u_obs)

The camera part of step 1. For each node (columns of `x`, unit outward normals `n̂`) the observed points in
its corridor x ± t n̂ (|t| ≤ `cap`, at most `width` off the line); of those whose normal faces the same way
as n̂ (one facing away is the far side; NaN normals are skipped), the one with the smallest |t| is the
node's crossing. It gives v = 1 and `u_obs` onto the plane through it when the normals agree (cos ≥
`min_cos`), else in between. Without one, any point inside the partial patch (a cube of edge `partial_patch`
centred on the node) makes the node in between (partly observed); otherwise v = 0 and `u_obs` stays 0.
"""
function _corridor_visibility(x::AbstractMatrix{Float64}, n̂::AbstractMatrix{Float64},
                              points::AbstractMatrix{Float64}, normals::AbstractMatrix{Float64},
                              width::Real, cap::Real, partial_patch::Real, min_cos::Real)
    v, u_obs = zeros(size(x, 2)), zeros(3, size(x, 2))
    size(points, 2) == 0 && return v, u_obs
    tree = KDTree(points)
    half = partial_patch / 2
    # one ball holds both the corridor and the partial patch
    radius = max(hypot(cap, width), half * sqrt(3))
    for i in axes(x, 2)
        best, best_t, near = 0, Inf, false
        for j in inrange(tree, x[:, i], radius)
            δx, δy, δz = points[1, j] - x[1, i], points[2, j] - x[2, i], points[3, j] - x[3, i]
            near |= max(abs(δx), abs(δy), abs(δz)) <= half
            t = n̂[1, i] * δx + n̂[2, i] * δy + n̂[3, i] * δz
            (abs(t) <= cap && abs(t) < best_t) || continue
            δx^2 + δy^2 + δz^2 - t^2 <= width^2 || continue             # lateral distance
            n̂[1, i] * normals[1, j] + n̂[2, i] * normals[2, j] + n̂[3, i] * normals[3, j] > 0 || continue
            best, best_t = j, abs(t)
        end
        if best > 0 && _normals_agree(view(n̂, :, i), view(normals, :, best), min_cos)
            v[i] = 1.0
            u_obs[:, i] = _onto_plane(view(x, :, i), view(points, :, best), view(normals, :, best))
        elseif best > 0 || near
            v[i] = _IN_BETWEEN
        end
    end
    return v, u_obs
end

# v and target of the nodes `idx` from the patch matches `m` (indexed like idx) against points/normals.
function _assign!(v, u_obs, idx, m, x, points, normals)
    for (k, i) in enumerate(idx)
        if m.matched[k] > 0
            v[i] = 1.0
            j = m.matched[k]
            u_obs[:, i] = _onto_plane(view(x, :, i), view(points, :, j), view(normals, :, j))
        elseif m.seen[k]
            v[i] = max(v[i], _IN_BETWEEN)
        end
    end
    return v, u_obs
end

"""
    _visibility(cost, x, n̂, field, probe, cap, partial_patch) -> (v, u_obs)

Step 1 of the fill: v and target of each candidate node (columns of `x`, outward normals `n̂`) against the
field's zero crossings by [`_corridor_visibility`](@ref) (corridor width the voxel size, reach `cap`, the
gate angle of `cost`). Then, when a `probe` is given (`(; points, normals)` in the world frame, normals
outward; only while in contact), for the nodes the cameras did not match: inside the probe → v = 1 onto its
surface; otherwise the patch test of `cost` against the probe surface. v is 1 (`u_obs` its target),
`_IN_BETWEEN` or 0 (`u_obs` stays 0).
"""
function _visibility(cost::GatedClosestPointCost, x::AbstractMatrix{Float64}, n̂::AbstractMatrix{Float64},
                     field, probe, cap::Real, partial_patch::Real)
    crossings, crossing_normals = zero_crossings(field.phi, field.grid)
    v, u_obs = _corridor_visibility(x, n̂, crossings, crossing_normals, field.grid.delta, cap, partial_patch,
                                    cosd(cost.max_angle_deg))
    isnothing(probe) && return v, u_obs
    open = findall(<(1), v)
    (; inside, push) = _inside_probe(probe, x[:, open])
    v[open[inside]] .= 1.0
    u_obs[:, open[inside]] = push[:, inside]
    open = open[.!inside]
    # the material's outward normal faces into the probe
    m = _patch_matches(cost, x[:, open], n̂[:, open], probe.points, -probe.normals)
    _assign!(v, u_obs, open, m, x, probe.points, probe.normals)
    return v, u_obs
end

"""
    _surface_neighbours(IEN, nodes) -> Vector{Vector{Int}}

For each candidate node, the other candidates it shares a volume element with (indices into `nodes`). Works
on any mesh; on a body one element thick it would also link opposite faces.
"""
function _surface_neighbours(IEN::AbstractMatrix{Int}, nodes::AbstractVector{Int})
    local_index = zeros(Int, maximum(IEN))
    local_index[nodes] = eachindex(nodes)
    nbrs = [Set{Int}() for _ in nodes]
    for e in axes(IEN, 2)
        ks = [local_index[a] for a in view(IEN, :, e) if local_index[a] > 0]
        for k in ks, l in ks
            k != l && push!(nbrs[k], l)
        end
    end
    return [sort!(collect(s)) for s in nbrs]
end

"""
    _diffuse(nbrs, v, u_fixed) -> (u, v)

Step 3: the displacement of each in-between node (0 < v < 1) is the mean of its neighbours' (one sparse
system, three right-hand sides); v = 1 nodes are fixed at `u_fixed`, v = 0 nodes at 0 (the FE prediction).
A group of in-between nodes touching no fixed node has nothing to diffuse from: it is held at the
prediction (v set to 0) with a warning.
"""
function _diffuse(nbrs::Vector{Vector{Int}}, v::AbstractVector{Float64}, u_fixed::AbstractMatrix{Float64})
    v = copy(v)
    between(k) = 0 < v[k] < 1
    # connected groups of in-between nodes, and whether each touches a fixed node
    group = zeros(Int, length(v))
    held = Int[]
    for k0 in eachindex(v)
        (between(k0) && group[k0] == 0) || continue
        group[k0] = k0
        stack, members, anchored = [k0], Int[], false
        while !isempty(stack)
            k = pop!(stack)
            push!(members, k)
            for l in nbrs[k]
                if !between(l)
                    anchored = true
                elseif group[l] == 0
                    group[l] = k0
                    push!(stack, l)
                end
            end
        end
        anchored || append!(held, members)
    end
    if !isempty(held)
        @warn "volume fill: $(length(held)) in-between nodes touch no seen or unseen node; " *
              "held at the prediction"
        v[held] .= 0.0
    end

    u = zeros(3, length(v))
    fixed = v .== 1
    u[:, fixed] = u_fixed[:, fixed]
    free = findall(between, eachindex(v))
    isempty(free) && return u, v
    row = zeros(Int, length(v))
    row[free] = eachindex(free)
    Is, Js, Vs = Int[], Int[], Float64[]
    b = zeros(length(free), 3)
    for (i, k) in enumerate(free)
        push!(Is, i); push!(Js, i); push!(Vs, length(nbrs[k]))
        for l in nbrs[k]
            if row[l] > 0
                push!(Is, i); push!(Js, row[l]); push!(Vs, -1.0)
            else
                b[i, :] .+= view(u, :, l)
            end
        end
    end
    u[:, free] = permutedims(sparse(Is, Js, Vs, length(free), length(free)) \ b)
    return u, v
end

"""
    _inside_probe(probe, points) -> (; inside, push)

Which `points` (3 × n) lie inside the probe (`(; points, normals)`, outward normals, world frame): behind the
tangent plane of the closest probe sample. `push` moves each inside point onto that plane (0 elsewhere). The
samples must be dense: on a convex patch a point up to ~s²/(2R) outside (spacing s, radius R; 0.04 mm at 2 mm
on R 15) counts as inside and is pushed by that much.
"""
function _inside_probe(probe, points::AbstractMatrix{Float64})
    nearest, _ = nn(KDTree(probe.points), points)
    inside = falses(size(points, 2))
    push = zeros(size(points))
    for i in axes(points, 2)
        j = nearest[i]
        δ = _onto_plane(view(points, :, i), view(probe.points, :, j), view(probe.normals, :, j))
        # the plane is ahead of the point along the outward normal: the point is inside (by more than
        # round-off, else a node already pushed onto the plane would count as inside again)
        if dot(δ, view(probe.normals, :, j)) > _INSIDE_TOL * norm(view(probe.normals, :, j))
            inside[i] = true
            push[:, i] = δ
        end
    end
    return (; inside, push)
end

"""
    _fill(nbrs, v, u_obs, x, probe; rounds=5) -> (u, v)

Step 3 with the push-out: diffuse, then fix every node that ended inside the probe onto its surface (v = 1)
and diffuse again, until none is inside or after `rounds` rounds (then a warning). `probe` is `nothing` (not
in contact) or `(; points, normals)` in the world frame; `x` the candidates' positions.
"""
function _fill(nbrs::Vector{Vector{Int}}, v::AbstractVector{Float64}, u_obs::AbstractMatrix{Float64},
               x::AbstractMatrix{Float64}, probe; rounds::Int=5)
    u, v = _diffuse(nbrs, v, u_obs)
    isnothing(probe) && return u, v
    u_obs = copy(u_obs)
    for _ in 1:rounds
        (; inside, push) = _inside_probe(probe, x + u)
        any(inside) || return u, v
        v[inside] .= 1.0
        u_obs[:, inside] = u[:, inside] + push[:, inside]
        u, v = _diffuse(nbrs, v, u_obs)
    end
    still = count(_inside_probe(probe, x + u).inside)
    still > 0 && @warn "volume fill: $still nodes still inside the probe after $rounds push-out rounds"
    return u, v
end

# Candidate nodes by default: the free surface of a mesh that names it.
function _free_surface_nodes(mesh::AbstractMeshgrid)
    hasproperty(mesh, :IEN_free) ||
        throw(ArgumentError("this mesh has no free-surface faces (IEN_free): pass the candidate `nodes`"))
    return unique(vec(mesh.IEN_free))
end

# Probe samples in the world frame, or nothing without a probe or a tracked pose (NaN until OptiTrack).
function _probe_in_world(probe)
    (isnothing(probe) || any(isnan, probe.pose)) && return nothing
    R, t = probe.pose[1:3, 1:3], probe.pose[1:3, 4]
    return (; points=R * probe.points .+ t, normals=R * probe.normals)
end

"""
    volume_update!(mdl::LinearElasticity, field; gate, nodes, probe=nothing, contact=false, cap=10.0,
                   partial_patch=10.0, interior=:elastic, β_table=0.0) -> (; u, nodes, v)

Volume update of a window start with hole filling (owner's four steps, spec
`claud_docs/specs/2026-12-01-occlusion-fill-design.md`): (1) each candidate node gets a visibility v from
the field's zero crossings along its normal (1: the nearest same-facing crossing within `cap` passes the
normal gate of `gate`; in between: it fails the gate, or there is none but surface lies within the partial
patch; 0: nothing measured); while `contact`, a node the cameras did not match is matched to the probe (v =
1 when inside it, else the patch test of `gate`); (2) v = 1 nodes move onto the plane through their match, v
= 0 nodes keep the FE prediction; (3) in-between nodes take the mean displacement of their neighbours (one
sparse solve), and, while `contact`, nodes that end inside the probe are pushed onto it; (4) the interior
follows. Table nodes (`IEN_bottom`) keep u_z = 0. The estimation cost is not affected: it pairs only gated
camera matches.

# Arguments
- `mdl::LinearElasticity`: Model at its window-start geometry; its mesh is moved (`NodeList` replaced).
- `field`: Perception's field, anything with `phi` and `grid` (e.g. `(; phi, grid)`), mm.
- `gate::GatedClosestPointCost`: Normal gate (and the patch of the probe's patch test), shared with the
  estimation cost.
- `nodes::AbstractVector{Int}`: Candidate nodes; default the mesh's free surface (`IEN_free`, observed
  meshes). Duplicates are ignored.
- `probe`: `nothing` or `(; points, normals, pose)`: probe surface samples and outward normals (3 × P, probe
  frame, mm) and the pose (4 × 4, probe → world, mm). A pose with NaN (untracked) leaves the probe out.
- `contact::Bool`: The step's contact flag (|F| above perception's threshold); without it the probe is not
  used at all, so a node the prediction put inside it stays there.
- `cap::Real`: `[not decided]` Reach of the search along the node normal, in mm (> 0). The search corridor
  is one voxel wide.
- `partial_patch::Real`: `[not decided]` Edge of the cube, centred on a node with no crossing along its
  normal, in which any crossing makes the node in between, in mm; 0 turns it off.
- `interior::Symbol`: `:elastic` (the pseudo-elastic solve of `volume_update!(mdl, nodes, normals, d)` with
  every candidate fully prescribed) or `:poisson` (`[not decided]` a Laplace solve per component; its
  formulation is not worked out with the owner yet).
- `β_table::Real`: Navier slip on the table for `:elastic`, in kPa/mm.

# Returns
- `u::Matrix{Float64}`: Nodal displacements (3 × nNodes).
- `nodes::Vector{Int}`: The candidate nodes, unique.
- `v::Vector{Float64}`: Visibility of each candidate after the push-out: 1, 0 or 0.5 (in between).
"""
function volume_update!(mdl::LinearElasticity, field; gate::GatedClosestPointCost,
                        nodes::AbstractVector{Int}=_free_surface_nodes(mdl.mesh), probe=nothing,
                        contact::Bool=false, cap::Real=10.0, partial_patch::Real=10.0,
                        interior::Symbol=:elastic, β_table::Real=0.0)
    interior in (:poisson, :elastic) ||
        throw(ArgumentError("interior must be :poisson or :elastic, got $interior"))
    isempty(nodes) && throw(ArgumentError("no candidate nodes"))
    cap > 0 || throw(ArgumentError("cap must be positive, got $cap"))
    partial_patch >= 0 || throw(ArgumentError("partial_patch must not be negative, got $partial_patch"))
    mesh = mdl.mesh
    nN::Int = mesh.nNodes
    X::Matrix{Float64} = mesh.NodeList
    nodes = unique(nodes)
    x = X[:, nodes]
    probe_world = contact ? _probe_in_world(probe) : nothing
    v, u_obs = _visibility(gate, x, _boundary_normals(mesh, X, nodes), field, probe_world, cap, partial_patch)
    u_surface, v = _fill(_surface_neighbours(mesh.IEN, nodes), v, u_obs, x, probe_world)

    table = unique(vec(mesh.IEN_bottom))
    u = zeros(3, nN)
    u[:, nodes] = u_surface
    u[3, table] .= 0.0              # the table wins over the fill at the rim
    if interior == :poisson
        fixed = falses(3, nN)
        fixed[:, nodes] .= true
        fixed[3, table] .= true
        u = _laplace_extend(mesh, X, u, fixed)
        mesh.NodeList = X + u
    else
        on_table = falses(nN)
        on_table[table] .= true
        c_nodes, c_normals, c_d = Int[], Vector{Float64}[], Float64[]
        for a in nodes, i in (on_table[a] ? (1, 2) : (1, 2, 3))   # the table already holds u_z
            push!(c_nodes, a); push!(c_normals, Float64.(1:3 .== i)); push!(c_d, u[i, a])
        end
        u = volume_update!(mdl, c_nodes, reduce(hcat, c_normals), c_d; β_table)
    end
    return (; u, nodes, v)
end
