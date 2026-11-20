using LinearAlgebra: norm
using Statistics: median
using ImageMorphology: label_components, component_lengths, dilate, strel_diamond
using MarchingCubes: MC, march
using NearestNeighbors: KDTree, knn, inrange

# Paper-2 initial mesh: the FE mesh at t = 0, built from perception's fused field φ_s (a truncated
# signed distance, NaN where no camera saw the voxel). The table closes the unobserved bottom; any
# other unobserved patch is an error, not a guess.

"""
    mesh_from_field(phi, grid; table_z=0.0, elem_size, basis_order=2, out_dir=mktempdir(),
                    curved_boundary=false, uniform_size=false, feature_angle=nothing,
                    conform=false, lattice=false, free=nothing) -> MeshgridObserved
    mesh_from_field(step::PerceptionStep, grid; kwargs...) -> MeshgridObserved

Paper-2 initial mesh: tet mesh of the specimen perception observed, from its fused field φ_s. The
zero surface of φ_s is closed at the bottom by the table plane z = `table_z`; voxels no camera saw are
inside where the observed surface encloses them, else outside. Pieces of material apart from the
specimen are dropped, and pockets of outside enclosed by material (noise) filled, with a warning.
The cap is about one voxel smaller in radius than the true base: marching cubes bevels the bottom
edge, and the bevel belongs to the free surface.

# Arguments
- `phi::AbstractArray{<:Real,3}`: φ_s (nx, ny, nz) [mm], NaN where unobserved, e.g. `step.phi`.
- `grid::PerceptionGrid`: Its grid.
- `table_z::Real`: Height of the table top [mm]: 0 on the rig, the plate top in synthetic bags.
- `elem_size::Real`: Target element size [mm].
- `basis_order::Int`: 1 or 2 (quadratic tets keep straight edges).
- `out_dir::String`: Folder for `surface.msh` (the closed surface, to inspect), `observed.geo` and
  `observed.msh`.
- `curved_boundary::Bool`: [not decided] Tet2 only: free-surface mid-nodes on the observed surface
  (`_curve_boundary!`) instead of on the straight edges.
- `uniform_size::Bool`: [not decided] Element size from `elem_size` only. By default Gmsh also sizes
  from the surface's fine triangles: a finer mesh than asked, that stops coarsening above ~8 mm.
- `feature_angle`: [not decided] Smallest dihedral angle [deg] of a sharp edge, e.g. 60, or `nothing`
  (off). On: the free surface is split at its sharp edges (`_sharp_edge_patches`), so the mesh has nodes
  along them; off, element edges of size `elem_size` cut across them (0.6 mm at a 90° edge, 3 mm elements).
- `conform::Bool`: [not decided] Every boundary node on the camera observations, the zero crossings of
  `phi` (`_conform_to_observations!`): on the faces, sharp edges and corners at any element size. Splits
  the free surface at its sharp edges (`feature_angle`, 60 if `nothing`) and sets `uniform_size`.
  Replaces `curved_boundary`.
- `lattice::Bool`: [not decided] Uniform interior: a BCC lattice of points (mean tet edge `elem_size`)
  embedded inside, at least `elem_size / 2` from the surface (`_lattice_points`). Its tets are all alike
  except at its border, where Gmsh joins it to the layer next to the surface (97 % of the interior tets
  on a 60 × 40 mm cylinder at 6 mm). Sets `uniform_size`.
- `free`: Perception's free-space counts F(x) (as `phi`; `step.free`), or `nothing`: unobserved
  voxels a camera saw as empty are outside, so a cavity the cameras looked into closes (`_close_field`).

# Returns
- `MeshgridObserved`: Boundary groups `IEN_bottom` (on the table) and `IEN_free`.

Throws an `ArgumentError` for `table_z` outside the grid, no material, or material that does not
reach the table, and an error when the observed surface is not closed (an unobserved patch).
"""
function mesh_from_field(phi::AbstractArray{<:Real,3}, grid::PerceptionGrid; table_z::Real=0.0,
                         elem_size::Real, basis_order::Int=2, out_dir::String=mktempdir(),
                         curved_boundary::Bool=false, uniform_size::Bool=false,
                         feature_angle::Union{Nothing,Real}=nothing, conform::Bool=false,
                         lattice::Bool=false, free::Union{Nothing,AbstractArray{<:Integer,3}}=nothing)
    elem_size > 0 || throw(ArgumentError("elem_size must be positive, got $elem_size"))
    basis_order in (1, 2) || throw(ArgumentError("basis_order must be 1 or 2, got $basis_order"))
    curved_boundary && basis_order == 1 && throw(ArgumentError("curved_boundary needs basis_order 2"))
    # curved_boundary would put the mid-nodes back on the marching-cubes surface, bevelled at edges
    conform && curved_boundary && throw(ArgumentError("conform places the mid-nodes itself: drop curved_boundary"))
    conform && isnothing(feature_angle) && (feature_angle = 60)
    # the finer elements Gmsh sizes from the bevel's triangles fold when their nodes move to the edge;
    # around a lattice they would refine the layer next to the surface
    uniform_size |= conform | lattice
    field, coords = _close_field(phi, grid, table_z; free)
    V, T, on_cap = _field_surface(field, coords, table_z, grid.delta)
    # radius 3Δ: smooth marching-cubes facets spread < 14°, a 90° edge > 30° (Carreau/5, Δ 0.5 and 1 mm)
    patch = isnothing(feature_angle) ? Int.(.!on_cap) :
        _sharp_edge_patches(V, T, .!on_cap; feature_angle, radius=3 * grid.delta, min_area=elem_size^2)
    mkpath(out_dir)
    _write_surface_msh(joinpath(out_dir, "surface.msh"), V, T, ifelse.(on_cap, 1, patch .+ 1))
    # the template includes it: empty without a lattice
    _write_lattice_geo(joinpath(out_dir, "lattice.geo"),
                       lattice ? _lattice_points(field, coords, V, T, elem_size) : zeros(3, 0))
    n_free = maximum(patch)
    mesh_path = joinpath(out_dir, "observed.msh")
    rm(mesh_path; force=true)   # _get_mesh_data meshes only when the file is missing
    template = _template_path("observed_tet.geo")
    NodeList, IEN, face_IENs, nNodes, node_sets, ne = _get_mesh_data(mesh_path;
        params=Dict{String,Any}("elem_size" => Float64(elem_size), "uniform_size" => Int(uniform_size),
                                "n_free" => n_free),
        template_path=template,
        mesh_order=basis_order, mesh_dim=3, body_group="Volume", body_dim=3,
        face_groups=["Bottom", "Free", (conform ? ["Patch$i" for i in 1:n_free] : String[])...],
        node_set_groups=["Bottom", "Free"])
    # every node of the table face stays on the table: the rim curve's Gmsh point nodes too, which are
    # in no surface group, so in no node set
    conform && _conform_to_observations!(NodeList, IEN, face_IENs[3:end], unique(vec(face_IENs[1])),
                                         zero_crossings(phi, grid)...; delta=grid.delta)
    curved_boundary && _curve_boundary!(NodeList, IEN, face_IENs[2], V, T[:, .!on_cap];
                                        planes=(table_z,), tol=1e-3 * grid.delta)
    return MeshgridObserved(NodeList=NodeList, IEN=IEN, IEN_bottom=face_IENs[1], IEN_free=face_IENs[2],
        ID=_dof_ids(3, nNodes), basis_order=basis_order, nNodes=nNodes, ne=ne,
        bottom_nodes=node_sets[1], free_nodes=node_sets[2], effect_elem_sze=Float64(elem_size))
end

mesh_from_field(step::PerceptionStep, grid::PerceptionGrid; kwargs...) =
    mesh_from_field(step.phi, grid; free=step.free, kwargs...)

"""
    _close_field(phi, grid, table_z; free=nothing) -> (field, coords)

φ_s made meshable: padded by one voxel on every side, the table plane as the bottom, every NaN voxel
decided inside or outside, one piece of material without enclosed pockets of outside, |value| ≥ 1e-3·Δ.
With perception's free-space counts `free` (as `phi`), unobserved voxels a camera saw as empty are
outside, and unobserved voxels the material encloses next to them are an error: an unobserved patch of
the surface or a cavity the cameras did not see into, not the interior behind the observed surface.
`field` is negative inside [mm];
`coords` are the padded grid's voxel centres along each axis [mm].
"""
function _close_field(phi::AbstractArray{<:Real,3}, grid::PerceptionGrid, table_z::Real;
                      free::Union{Nothing,AbstractArray{<:Integer,3}}=nothing)
    Δ = grid.delta
    xs, ys, zs = _grid_centres(grid)
    zs[1] <= table_z < zs[end] ||
        throw(ArgumentError("table_z = $table_z mm is outside the grid's z range [$(zs[1]), $(zs[end])) mm"))
    px, py, pz = (vcat(c[1] - Δ, collect(c), c[end] + Δ) for c in (xs, ys, zs))
    F = fill(NaN, length(px), length(py), length(pz))
    F[2:end-1, 2:end-1, 2:end-1] .= phi
    plane = reshape(table_z .- pz, 1, 1, :)     # signed distance to the table, positive below

    # Seal: at and below the table is outside. This also cuts the unobserved region under the
    # material off from the one below the table, through which the interior would reach the border.
    F .= ifelse.(plane .>= 0, plane, F)

    # Unobserved voxels a camera saw as empty space are outside: a cavity the cameras looked into.
    seen_empty = falses(size(F))
    if !isnothing(free)
        size(free) == size(phi) || throw(ArgumentError("free has size $(size(free)), phi $(size(phi))"))
        seen_empty[2:end-1, 2:end-1, 2:end-1] .= free .> 0
        seen_empty .&= isnan.(F)
        F[seen_empty] .= Δ
    end

    # An unobserved region reaching the border is outside; one enclosed by observed surface is the
    # material's interior, deeper than perception's distance cap.
    unobserved = isnan.(F)
    labels = label_components(unobserved)
    outside_labels = _border_labels(labels)
    enclosed = unobserved .& .!in.(labels, Ref(outside_labels))
    # the interior lies behind the observed surface, not next to space a camera saw as empty
    next_to_empty = enclosed .& dilate(seen_empty, strel_diamond(seen_empty))
    if any(next_to_empty)
        z = [pz[I[3]] for I in findall(next_to_empty)]
        error("observed surface is not closed: unobserved voxels the material encloses border space a camera " *
              "saw as empty (z = $(round(minimum(z), digits=1)) … $(round(maximum(z), digits=1)) mm); an " *
              "unobserved patch of the surface, or a cavity the cameras did not see into")
    end
    n_inside = count(enclosed)
    F[enclosed] .= -Δ * norm(size(F))           # below every distance inside the grid
    filled_outside = unobserved .& .!enclosed
    F[filled_outside] .= Δ
    F .= max.(F, plane)                         # the cap lies exactly on the table

    pieces = label_components(F .< 0)
    n = maximum(pieces)
    n == 0 && throw(ArgumentError("no material above the table: φ_s has no negative value"))
    if n > 1
        lengths = component_lengths(pieces)
        keep = argmax(l -> lengths[l], 1:n)
        @warn "dropped $(n - 1) spurious piece(s) of material apart from the specimen " *
              "($(sum(lengths[1:n]) - lengths[keep]) voxels)"
        F[(pieces .> 0) .& (pieces .!= keep)] .= Δ
    end

    # outside voxels the material encloses have no way out to the air: noise in an observed surface
    pockets = label_components(F .>= 0)
    inner = setdiff(unique(pockets), 0, _border_labels(pockets))
    if !isempty(inner)
        @warn "filled $(length(inner)) pocket(s) of outside enclosed by material as inside (noise)"
        F[in.(pockets, Ref(inner))] .= -Δ
    end

    ringed = _ringed_slices(F, filled_outside, pz, table_z)
    isempty(ringed) || error("observed surface is not closed: the material's interior is open to the " *
        "outside (ring-shaped cross-sections at z = $(round(first(ringed), digits=1)) … " *
        "$(round(last(ringed), digits=1)) mm); an unobserved patch of the surface, or table_z too low")

    inner = view(F, 2:size(F, 1)-1, 2:size(F, 2)-1, 2:size(F, 3)-1)
    outer_layers = (selectdim(inner, 1, 1), selectdim(inner, 1, size(inner, 1)),
                    selectdim(inner, 2, 1), selectdim(inner, 2, size(inner, 2)),
                    selectdim(inner, 3, size(inner, 3)))
    any(any(<(0), layer) for layer in outer_layers) &&
        @warn "the material reaches the grid boundary: the mesh is cut flat there"

    # a voxel centre on the surface, or within float noise of it, makes marching cubes emit needles
    # too thin for Gmsh's parametrization (quality 6e-15 ran Gmsh out of memory)
    ε = 1e-3 * Δ
    F .= ifelse.(abs.(F) .< ε, ifelse.(F .< 0, -ε, ε), F)   # -0.0 is outside, as in the labelling above
    @info "closed φ_s: $n_inside unobserved voxels filled as inside, " *
          "$(count(unobserved) - n_inside) as outside, $(count(seen_empty)) seen as empty"
    return F, (px, py, pz)
end

"""
    _field_surface(field, coords, table_z, delta) -> (V, T, on_cap)

Zero surface of a closed field (`_close_field`) by marching cubes: vertices `V` (3, nv) [mm],
triangles `T` (3, nt) as vertex indices, and `on_cap` (nt), the triangles on the table that close
the bottom.
"""
function _field_surface(field::Array{Float64,3}, coords::NTuple{3,Vector{Float64}}, table_z::Real,
                        delta::Real)
    mc = MC(field, Int; x=coords[1], y=coords[2], z=coords[3])
    march(mc, 0.0)
    V = stack(mc.vertices)
    T = stack(mc.triangles)
    # exactly on the plane: Float32 rounding of φ_s moves the cap, and `_close_field`'s |φ| ≥ 1e-3·Δ
    # lifts a cap on a voxel plane by up to 1e-3·Δ
    on_table = abs.(V[3, :] .- table_z) .< 1e-2 * delta
    V[3, on_table] .= table_z
    on_cap = vec(all(on_table[T], dims=1))
    any(on_cap) ||
        throw(ArgumentError("the material does not reach the table at z = $table_z mm; check table_z"))
    return V, T, on_cap
end

"""
    _sharp_edge_patches(V, T, free; feature_angle, radius, min_area) -> Vector{Int}

[not decided] The free surface split at its sharp edges: the patch (1, 2, …) of each triangle in `free`,
0 for the others. Each patch becomes its own Gmsh surface, so Gmsh meshes a curve along each sharp edge
and puts nodes on it, instead of cutting across it with straight element edges.

Marching cubes spreads a sharp edge over several shallow steps (a 90° edge as about two 45° ones), so
no single triangle edge shows it. The test is the spread of the triangle normals within `radius` [mm] of
a triangle's centroid, acos(|Σ aₖnₖ| / Σ aₖ) (area aₖ, unit normal nₖ): about half the dihedral angle
next to an edge, a few degrees on a smooth surface. Triangles spreading more than `feature_angle / 4`
form a band around the edges, which cuts the rest into patches. Patches smaller than `min_area` [mm²]
join the band; then band triangles join, front by front, the neighbouring patch whose triangle normal is
closest to their own.
"""
function _sharp_edge_patches(V::Matrix{Float64}, T::Matrix{Int}, free::AbstractVector{Bool};
                             feature_angle::Real, radius::Real, min_area::Real)
    ids = findall(free)
    crosses = [cross(V[:, T[2, t]] - V[:, T[1, t]], V[:, T[3, t]] - V[:, T[1, t]]) for t in axes(T, 2)]
    area = norm.(crosses) ./ 2
    normal = crosses ./ (2 .* area)
    centroids = (V[:, T[1, ids]] .+ V[:, T[2, ids]] .+ V[:, T[3, ids]]) ./ 3
    near = inrange(KDTree(centroids), centroids, radius)
    is_band = falses(size(T, 2))
    for (i, t) in enumerate(ids)
        nb = ids[near[i]]
        spread = acosd(clamp(norm(sum(area[nb] .* normal[nb])) / sum(area[nb]), 0.0, 1.0))
        is_band[t] = spread > feature_angle / 4
    end

    # free triangles sharing an edge
    neighbours = [Int[] for _ in axes(T, 2)]
    first_owner = Dict{Tuple{Int,Int},Int}()
    for t in ids, (a, b) in ((1, 2), (2, 3), (3, 1))
        e = minmax(T[a, t], T[b, t])
        u = get!(first_owner, e, t)
        u == t || (push!(neighbours[t], u); push!(neighbours[u], t))
    end

    # patches: the pieces the band leaves
    patch = zeros(Int, size(T, 2))
    n = 0
    for s in ids
        (is_band[s] || patch[s] > 0) && continue
        n += 1
        patch[s] = n
        members, queue = [s], [s]
        while !isempty(queue)
            for u in neighbours[pop!(queue)]
                (is_band[u] || patch[u] > 0) && continue
                patch[u] = n
                push!(members, u)
                push!(queue, u)
            end
        end
        if sum(area[members]) < min_area   # too small for a surface of its own
            patch[members] .= 0
            is_band[members] .= true
            n -= 1
        end
    end
    if n == 0
        @warn "sharp-edge patches: every free triangle is near a sharp edge; the free surface stays one patch"
        patch[ids] .= 1
        return patch
    end

    # the band joins its neighbouring patches, one front at a time
    pending = filter(t -> patch[t] == 0, ids)
    while !isempty(pending)
        joins = Tuple{Int,Int}[]
        for t in pending
            best, best_dot = 0, -Inf
            for u in neighbours[t]
                patch[u] > 0 && dot(normal[t], normal[u]) > best_dot &&
                    ((best, best_dot) = (patch[u], dot(normal[t], normal[u])))
            end
            best > 0 && push!(joins, (t, best))
        end
        isempty(joins) && error("sharp-edge patches: $(length(pending)) band triangles touch no patch")
        for (t, p) in joins
            patch[t] = p
        end
        filter!(t -> patch[t] == 0, pending)
    end
    @info "sharp-edge patches: free surface split into $n patch(es) at edges sharper than $(feature_angle)°"
    return patch
end

# The closed surface for Gmsh as MSH 2.2 with shared nodes, so neighbouring entities (the cap 1, the
# free surface's patches 2, 3, …) meet along shared curves; STL repeats the vertices of every triangle.
# Physical tag 0 (none): the templates' named groups take the tags 1, 2, … and would merge with these.
function _write_surface_msh(path::String, V::Matrix{Float64}, T::Matrix{Int}, entity_of::Vector{Int})
    open(path, "w") do io
        println(io, "\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$Nodes\n", size(V, 2))
        for a in axes(V, 2)
            println(io, a, " ", V[1, a], " ", V[2, a], " ", V[3, a])
        end
        println(io, "\$EndNodes\n\$Elements\n", size(T, 2))
        for t in axes(T, 2)
            println(io, t, " 2 2 0 ", entity_of[t], " ", T[1, t], " ", T[2, t], " ", T[3, t])
        end
        println(io, "\$EndElements")
    end
end

"""
    _lattice_points(field, coords, V, T, elem_size; margin=elem_size / 2) -> Matrix{Float64}

Points (3, P) of a BCC lattice inside the closed field (`_close_field`), at least `margin` from its
surface (V, T) (`_field_surface`) [mm]. The cube edge a = 3 elem_size / (1 + √3) makes the lattice's
tets (2 edges a, 4 edges √3/2 a, all alike) have mean edge `elem_size`. Axis-aligned, centred on the
surface's bounding box.
"""
function _lattice_points(field::Array{Float64,3}, coords::NTuple{3,Vector{Float64}}, V::Matrix{Float64},
                         T::Matrix{Int}, elem_size::Real; margin::Real=elem_size / 2)
    a = 3 * elem_size / (1 + √3)
    lo, hi = vec(minimum(V; dims=2)), vec(maximum(V; dims=2))
    centre = (lo + hi) / 2
    n = ceil(Int, maximum(hi - lo) / a)
    P = reduce(hcat, [centre + a * ([i, j, k] .+ s / 2) for s in (0, 1), i in -n:n, j in -n:n, k in -n:n])
    P = P[:, [all(lo .< p .< hi) && field[_nearest_voxel(p, coords)] < 0 for p in eachcol(P)]]
    isempty(P) && return P
    return P[:, _distance_to_surface(P, V, T) .>= margin]
end

_nearest_voxel(p, coords) = CartesianIndex(ntuple(d -> clamp(round(Int, (p[d] - coords[d][1]) /
    (coords[d][2] - coords[d][1])) + 1, 1, length(coords[d])), 3))

# Distance from each column of P to the triangles (V, T), over the triangles at P's 32 nearest vertices:
# enough next to a marching-cubes surface, whose triangles are under a voxel.
function _distance_to_surface(P::Matrix{Float64}, V::Matrix{Float64}, T::Matrix{Int})
    at_vertex = [Int[] for _ in axes(V, 2)]
    for t in axes(T, 2), a in T[:, t]
        push!(at_vertex[a], t)
    end
    near, _ = knn(KDTree(V), P, min(32, size(V, 2)))
    return map(axes(P, 2)) do i
        p = P[:, i]
        minimum(unique(reduce(vcat, at_vertex[near[i]]))) do t
            norm(p - _closest_on_triangle(p, V[:, T[1, t]], V[:, T[2, t]], V[:, T[3, t]]))
        end
    end
end

# The lattice for the template's `Include "lattice.geo"`: points embedded in the volume (none: empty).
function _write_lattice_geo(path::String, P::AbstractMatrix{<:Real})
    open(path, "w") do io
        println(io, "// [not decided] lattice points embedded in the volume (mesh_from_field)")
        for (i, p) in enumerate(eachcol(P))
            println(io, "Point(", 100000 + i, ") = {", p[1], ", ", p[2], ", ", p[3], ", elem_size};")
        end
        isempty(P) || println(io, "Point{100001:", 100000 + size(P, 2), "} In Volume{1};")
    end
end

# Labels (other than 0) of the components touching the array's border.
function _border_labels(labels::AbstractArray{<:Integer})
    faces = (selectdim(labels, d, i) for d in 1:ndims(labels) for i in (1, size(labels, d)))
    return setdiff(union((unique(f) for f in faces)...), 0)
end

# z of each slice above the table where the material encloses unobserved voxels filled as outside: a
# ring around a leaked interior. Rings of observed voxels are dimples of noise under a flat top.
function _ringed_slices(F::Array{Float64,3}, filled_outside::BitArray{3}, pz::Vector{Float64}, table_z::Real)
    ringed = Float64[]
    for k in axes(F, 3)
        pz[k] > table_z || continue
        labels = label_components(view(F, :, :, k) .>= 0)
        inner = setdiff(unique(labels), 0, _border_labels(labels))
        any(in(inner), labels[view(filled_outside, :, :, k)]) && push!(ringed, pz[k])
    end
    return ringed
end

"""
    observed_cylinder_meshes(phi, grid; table_z=0.0, elem_size, out_dir=mktempdir(),
                             curved_boundary=false, uniform_size=false, feature_angle=nothing,
                             conform=false, free=nothing) -> (mesh_u, mesh_p, mesh_x)

[not decided] Squeeze-flow meshes of a specimen perception observed at t = 0 under a flat top plate
(synthetic squeeze runs such as Carreau/5; paper 2 itself has a probe, not a plate): `mesh_from_field`'s
surface with the top face on the plate's plane as its own surface, so the three groups are those of a
Gmsh cylinder (`Top`, `Bottom`, `Lateral`) and `set_boundary_cond` finds the plates. The plate's height
is the median over the grid columns of the highest upward zero crossing (the top face; the rim's lip is
a minority); the field is cut at it like at the table, so nothing stands above the plate. More than 1 %
of the material above it is an `ArgumentError`, not cut off: the top is not flat (a dome, a frustum
with a small top), or the plate does not rest on it.

Coordinates as the Stokes model expects: the table at z = 0 (x, y stay in perception's world frame),
the table nodes exactly at 0 and the plate nodes exactly at the plate's height `h`.

# Arguments
- `phi::AbstractArray{<:Real,3}`: φ_s (nx, ny, nz) [mm], NaN where unobserved.
- `grid::PerceptionGrid`: Its grid.
- `table_z::Real`: Height of the table top [mm] in perception's frame.
- `elem_size::Real`: Target element size [mm].
- `out_dir::String`: Folder for `surface.msh`, `observed_cylinder.geo` and `.msh`.
- `curved_boundary::Bool`: [not decided] Lateral mid-nodes on the observed surface
  (`_curve_boundary!`) instead of on the straight edges.
- `uniform_size::Bool`: [not decided] Element size from `elem_size` only, as `mesh_from_field`.
- `feature_angle`: [not decided] The lateral surface split at sharp edges sharper than this [deg], as
  `mesh_from_field`; `nothing`: off.
- `conform::Bool`: [not decided] Every boundary node on the camera observations, as `mesh_from_field`
  (sets `uniform_size`); table and plate nodes move in their plane only.
- `free`: Perception's free-space counts (as `phi`), or `nothing`, as `mesh_from_field`.

# Returns
- `mesh_u`: Tet2, 3 DOF per node (velocity).
- `mesh_p`: Tet1 on the corner nodes of the same tets, 1 DOF (pressure).
- `mesh_x`: Tet2, 1 DOF (geometry).
"""
function observed_cylinder_meshes(phi::AbstractArray{<:Real,3}, grid::PerceptionGrid;
                                  table_z::Real=0.0, elem_size::Real, out_dir::String=mktempdir(),
                                  curved_boundary::Bool=false, uniform_size::Bool=false,
                                  feature_angle::Union{Nothing,Real}=nothing, conform::Bool=false,
                                  free::Union{Nothing,AbstractArray{<:Integer,3}}=nothing)
    elem_size > 0 || throw(ArgumentError("elem_size must be positive, got $elem_size"))
    conform && curved_boundary && throw(ArgumentError("conform places the mid-nodes itself: drop curved_boundary"))
    conform && isnothing(feature_angle) && (feature_angle = 60)
    # the finer elements Gmsh sizes from the bevel's triangles fold when their nodes move to the rim
    uniform_size |= conform
    Δ = grid.delta
    field, coords = _close_field(phi, grid, table_z; free)
    z_top = _plate_height(field, coords[3])
    # above the plate: 0.33 % of a flat top with 0.3-voxel noise, 12 % of a dome
    cut = count((field .< 0) .& reshape(coords[3] .> z_top, 1, 1, :)) / count(<(0), field)
    cut > 0.01 && throw(ArgumentError("$(round(100cut, digits=1)) % of the material stands above the plate at " *
        "z = $(round(z_top, digits=2)) mm (the median top height): the top is not flat, or the plate does not rest on it"))
    # the plate as a plane like the table: max with the distance below it
    field .= max.(field, reshape(coords[3] .- z_top, 1, 1, :))
    ε = 1e-3 * Δ   # as `_close_field`: no voxel centre on the surface (marching-cubes needles)
    field .= ifelse.(abs.(field) .< ε, ifelse.(field .< 0, -ε, ε), field)
    V, T, on_cap = _field_surface(field, coords, table_z, Δ)
    on_plate = abs.(V[3, :] .- z_top) .< 1e-2 * Δ
    V[3, on_plate] .= z_top
    on_top = vec(all(on_plate[T], dims=1)) .& .!on_cap
    any(on_top) || error("no top face on the plate's plane z = $z_top mm")
    @info "plate at z = $(round(z_top, digits=4)) mm ($(round(z_top - table_z, digits=4)) mm above the table)"

    lateral = .!on_cap .& .!on_top
    patch = isnothing(feature_angle) ? Int.(lateral) :
        _sharp_edge_patches(V, T, lateral; feature_angle, radius=3 * Δ, min_area=elem_size^2)
    n_lat = maximum(patch)
    mkpath(out_dir)
    # 1 table, 2 … n_lat + 1 the lateral patches, n_lat + 2 plate
    entity_of = [c ? 1 : t ? n_lat + 2 : p + 1 for (c, t, p) in zip(on_cap, on_top, patch)]
    _write_surface_msh(joinpath(out_dir, "surface.msh"), V, T, entity_of)
    msh = joinpath(out_dir, "observed_cylinder.msh")
    rm(msh; force=true)   # _get_mesh_data meshes only when the file is missing
    NodeList, IEN, faces, nNodes, sets, ne = _get_mesh_data(msh;
        params=Dict{String,Any}("elem_size" => Float64(elem_size), "uniform_size" => Int(uniform_size),
                                "n_lat" => n_lat),
        template_path=_template_path("observed_cylinder_tet.geo"), mesh_order=2, mesh_dim=3,
        body_group="Volume", body_dim=3,
        face_groups=["Top", "Bottom", "Lateral", (conform ? ["Patch$i" for i in 1:n_lat] : String[])...],
        node_set_groups=["Lateral"])
    side = only(sets)
    # every node of a plate or table face is on that plane: the rim curves' Gmsh point nodes too, which
    # are in no surface group (so in no node set) and must not leave the plane when conformed
    top, bottom = sort(unique(vec(faces[1]))), sort(unique(vec(faces[2])))
    conform && _conform_to_observations!(NodeList, IEN, faces[4:end], union(top, bottom),
                                         zero_crossings(phi, grid)...; delta=Δ)
    curved_boundary && _curve_boundary!(NodeList, IEN, faces[3], V, T[:, lateral];
                                        planes=(table_z, z_top), tol=1e-3 * Δ)
    h = z_top - table_z
    NodeList[3, :] .-= table_z
    # Gmsh's nodes on the planes are within rounding of them; the Stokes BCs test z == 0 and z == max z
    NodeList[3, :] .= clamp.(NodeList[3, :], 0.0, h)
    NodeList[3, bottom] .= 0.0
    NodeList[3, top] .= h
    # a node clamped onto a plane is held there by the BCs (they test z == 0 and z == h): in the sets too
    top = sort(union(top, findall(==(h), NodeList[3, :])))
    bottom = sort(union(bottom, findall(==(0.0), NodeList[3, :])))
    r = (maximum(NodeList[1, :]) - minimum(NodeList[1, :])) / 2

    tet2_mesh(ndof) = MeshgridCylinder(r=r, h=h, NodeList=copy(NodeList), IEN=IEN, IEN_top=faces[1],
        IEN_bottom=faces[2], IEN_sides=faces[3], ID=_dof_ids(ndof, nNodes), volume_element_shape=:Tet,
        basis_order=2, nNodes=nNodes, ne=ne, top_nodes=top, bottom_nodes=bottom, side_nodes=side,
        effect_elem_sze=Float64(elem_size))
    # P1 on the corners of the same tets: no second Gmsh run that could place the nodes differently
    corners = sort(unique(vec(IEN[1:4, :])))
    index = zeros(Int, nNodes)
    index[corners] = 1:length(corners)
    on_corners(nodes) = index[filter(a -> index[a] > 0, nodes)]
    mesh_p = MeshgridCylinder(r=r, h=h, NodeList=NodeList[:, corners], IEN=index[IEN[1:4, :]],
        IEN_top=index[faces[1][1:3, :]], IEN_bottom=index[faces[2][1:3, :]],
        IEN_sides=index[faces[3][1:3, :]],
        ID=_dof_ids(1, length(corners)), volume_element_shape=:Tet, basis_order=1, nNodes=length(corners),
        ne=ne, top_nodes=on_corners(top), bottom_nodes=on_corners(bottom), side_nodes=on_corners(side),
        effect_elem_sze=Float64(elem_size))
    @info "observed cylinder: h = $(round(h, digits=4)) mm, $nNodes nodes (P2), $(length(corners)) (P1), " *
          "$ne tets, $(length(top)) plate nodes"
    return tet2_mesh(3), mesh_p, tet2_mesh(1)
end

# The plate's height: the median over the grid columns of the highest upward zero crossing of the
# closed field (most columns cross at the top face; the rim's lip is a few columns).
function _plate_height(field::Array{Float64,3}, pz::Vector{Float64})
    tops = Float64[]
    for i in axes(field, 1), j in axes(field, 2)
        col = view(field, i, j, :)
        k = findlast(k -> col[k] < 0 <= col[k+1], 1:length(col)-1)
        isnothing(k) && continue
        push!(tops, pz[k] + (pz[k+1] - pz[k]) * col[k] / (col[k] - col[k+1]))
    end
    isempty(tops) && throw(ArgumentError("no material in the field"))
    return median(tops)
end

"""
    _curve_boundary!(NodeList, IEN, faces, V, T; planes, tol) -> Int

[not decided] Curved Tet2 boundary: each mid-node of the boundary faces `faces` (Tri6, mid-nodes in
rows 4–6) moves to the closest point of the observed surface (vertices `V`, triangles `T` of the same
part of it), so the quadratic faces follow the surface instead of its chords, which lose volume. Gmsh
keeps the edges straight (`SecondOrderLinear`): its curving on the reparametrized surface folds tets.
Mid-nodes within `tol` of a plane z ∈ `planes` (table, plate) stay. An element whose Jacobian changes
sign at its nodes or Gauss points gets its mid-nodes back. Returns the number of mid-nodes moved.
"""
function _curve_boundary!(NodeList::Matrix{Float64}, IEN::AbstractMatrix{Int}, faces::AbstractMatrix{Int},
                          V::Matrix{Float64}, T::AbstractMatrix{Int}; planes, tol::Real)
    mids = unique(vec(faces[4:6, :]))
    filter!(a -> all(abs(NodeList[3, a] - z) > tol for z in planes), mids)
    straight = NodeList[:, mids]
    moved = falses(size(NodeList, 2))
    moved[mids] .= true
    slot = zeros(Int, size(NodeList, 2))
    slot[mids] = eachindex(mids)

    # the element's Jacobian at its nodes, edge midpoints and Gauss points; its sign before the move
    # (straight edges: constant) is the reference
    ΔNs = _tet2_jacobian_gradients()
    detJ(e, ΔN) = det(NodeList[:, view(IEN, :, e)] * ΔN)
    elems = filter(e -> any(moved[view(IEN, :, e)]), collect(axes(IEN, 2)))
    sign0 = Dict(e => sign(detJ(e, ΔNs[end])) for e in elems)

    centroids = (V[:, T[1, :]] .+ V[:, T[2, :]] .+ V[:, T[3, :]]) ./ 3
    tree = KDTree(centroids)
    k = min(16, size(T, 2))
    shift = 0.0
    for a in mids
        p = NodeList[:, a]
        best, d_best = p, Inf
        for t in knn(tree, p, k)[1]
            q = _closest_on_triangle(p, V[:, T[1, t]], V[:, T[2, t]], V[:, T[3, t]])
            d = norm(q - p)
            d < d_best && ((best, d_best) = (q, d))
        end
        NodeList[:, a] = best
        shift = max(shift, d_best)
    end

    inverted(e) = any(sign(detJ(e, ΔN)) != sign0[e] for ΔN in ΔNs)
    n_reverted = 0
    bad = filter(inverted, elems)
    while !isempty(bad)
        for e in bad, a in view(IEN, :, e)
            moved[a] || continue
            NodeList[:, a] = straight[:, slot[a]]
            moved[a] = false
            n_reverted += 1
        end
        bad = filter(e -> inverted(e) && any(moved[view(IEN, :, e)]), elems)
    end
    n_moved = length(mids) - n_reverted
    @info "curved boundary: $n_moved mid-nodes on the observed surface (max shift " *
          "$(round(shift, digits=3)) mm), $n_reverted back on their edges (inverted elements)"
    return n_moved
end

# Gradients of the Tet2 shape functions at the nodes, the edge midpoints and the Gauss points: where
# det J (a cubic on a curved tet) is checked for a change of sign
function _tet2_jacobian_gradients()
    λs = [ntuple(i -> i == j ? 1.0 : 0.0, 4) for j in 1:4]
    append!(λs, [ntuple(i -> i in (j, k) ? 0.5 : 0.0, 4) for j in 1:4 for k in j+1:4])
    append!(λs, get_quadrature(:Tet, 4)[1])
    return [basis_function(λ..., :Tet, 2)[2] for λ in λs]
end

"""
    _conform_to_observations!(X, IEN, patches, in_plane, P, N; delta) -> (; moved, halved, undone, unobserved)

[not decided] Every boundary node on the camera observations: the zero crossings `P` (3, m) [mm] with
unit normals `N` out of the material (NaN columns are ignored). A node on one patch of the observed
surface (`patches[i]`: its boundary faces, Tri3 or Tri6, corners first) moves along the patch's normal
onto it; a node on two patches moves onto the sharp edge where they meet, on three or more onto the
corner. The move is the least-squares fit of the crossings' tangent planes (dual contouring's vertex
placement, Ju et al. 2002) along only that many directions, so a face node next to an edge is not
dragged onto it. Nodes in `in_plane` (on the table or the plate) move in their plane z = const only;
nodes on no patch do not move.

A patch near a node uses the crossings within R of it whose normal is within 30° of the patch's outward
FE normal there: this drops the table's own crossings and the blended normals right at an edge. R is
2Δ (`delta`) on a face, and 5Δ on an edge or corner, where it must reach past the marching-cubes bevel.
Tet2 mid-nodes start at the midpoints of their (moved) edges. A move that inverts an element (det J at
its nodes, edge midpoints and Gauss points) is halved, up to four times, then undone. Nodes with no
crossings in reach (unobserved) stay. Returns the number of nodes in each case.
"""
function _conform_to_observations!(X::Matrix{Float64}, IEN::AbstractMatrix{Int},
                                   patches::AbstractVector{<:AbstractMatrix{Int}}, in_plane::AbstractVector{Int},
                                   P::AbstractMatrix{<:Real}, N::AbstractMatrix{<:Real}; delta::Real)
    ok = vec(all(isfinite, N; dims=1))
    P, N = Float64.(P[:, ok]), Float64.(N[:, ok])
    tree = KDTree(P)
    orig = copy(X)
    planar = falses(size(X, 2))
    planar[in_plane] .= true

    # each patch's outward normal (area-weighted) around each of its nodes
    opposite = Dict{NTuple{3,Int},Int}()   # a tet face's corners -> the tet's fourth corner
    for e in axes(IEN, 2), j in 1:4
        opposite[Tuple(sort([IEN[i, e] for i in 1:4 if i != j]))] = IEN[j, e]
    end
    normals = Dict{Int,Dict{Int,Vector{Float64}}}()   # node -> patch -> normal
    for (i, F) in enumerate(patches), f in eachcol(F)
        a, b, c = f[1], f[2], f[3]
        n = cross(X[:, b] - X[:, a], X[:, c] - X[:, a])
        dot(n, X[:, opposite[Tuple(sort([a, b, c]))]] - X[:, a]) > 0 && (n = -n)
        for node in f
            around = get!(() -> Dict{Int,Vector{Float64}}(), normals, node)
            around[i] = get(around, i, zeros(3)) + n
        end
    end

    # node a's move from x onto the observations, or nothing when no crossings are in reach
    function fit(a, x)
        ms = [normalize(m) for m in values(normals[a])]
        R = (length(ms) + planar[a] >= 2 ? 5 : 2) * delta
        A, b, hits = zeros(3, 3), zeros(3), zeros(Int, length(ms))
        for j in inrange(tree, x, R)
            n = view(N, :, j)
            closest, i = findmax(m -> dot(n, m), ms)
            closest >= cosd(30) || continue
            hits[i] += 1
            A .+= n * n'
            b .+= n * dot(n, view(P, :, j) - x)
        end
        k = count(>=(3), hits)   # patches the crossings show near the node
        k == 0 && return nothing
        B = planar[a] ? [1.0 0; 0 1; 0 0] : Matrix(1.0I, 3, 3)   # directions it may move in
        F = svd(B' * A * B)
        use = [d for d in 1:min(k, size(B, 2)) if F.S[d] > 0.05 * F.S[1]]
        return B * (F.V[:, use] * ((F.U[:, use]' * (B' * b)) ./ F.S[use]))
    end

    corner = falses(size(X, 2))
    corner[vec(IEN[1:4, :])] .= true
    d = zeros(3, size(X, 2))    # each node's move
    s = ones(size(X, 2))        # the share of it applied
    moving(a) = s[a] > 0 && any(!iszero, view(d, :, a))
    function place!()
        for a in axes(X, 2)
            corner[a] && (X[:, a] = orig[:, a] + s[a] * d[:, a])
        end
        size(IEN, 1) == 10 || return
        for e in axes(IEN, 2), (ia, im, ib) in _TET_EDGES
            a, m, b = IEN[ia, e], IEN[im, e], IEN[ib, e]
            base = moving(a) || moving(b) ? (X[:, a] + X[:, b]) / 2 : orig[:, m]
            X[:, m] = base + s[m] * d[:, m]
        end
    end
    unobserved = 0
    for pass in (:corners, :mids)   # mid-nodes from the midpoints of their moved edges
        for a in keys(normals)
            corner[a] == (pass == :corners) || continue
            dx = fit(a, X[:, a])
            isnothing(dx) ? (unobserved += 1) : (d[:, a] = dx)
        end
        place!()
    end

    grads = size(IEN, 1) == 10 ? _tet2_jacobian_gradients() : nothing
    jac(Y, e, g) = det(Y[:, view(IEN, :, e)] * g)
    vol(Y, e) = det(Y[:, IEN[2:4, e]] .- Y[:, IEN[1, e]])
    sign0 = [isnothing(grads) ? sign(vol(orig, e)) : sign(jac(orig, e, grads[end])) for e in axes(IEN, 2)]
    inverted(e) = isnothing(grads) ? sign(vol(X, e)) != sign0[e] : any(sign(jac(X, e, g)) != sign0[e] for g in grads)
    touched = filter(e -> any(a -> any(!iszero, view(d, :, a)), view(IEN, :, e)), collect(axes(IEN, 2)))
    while true
        bad = filter(inverted, touched)
        isempty(bad) && break
        for e in bad, a in view(IEN, :, e)
            moving(a) || continue
            s[a] = s[a] > 1 / 16 ? s[a] / 2 : 0.0
        end
        place!()
    end

    has_move = [any(!iszero, view(d, :, a)) for a in axes(X, 2)]
    moved = count(a -> has_move[a] && s[a] == 1, axes(X, 2))
    halved = count(a -> has_move[a] && 0 < s[a] < 1, axes(X, 2))
    undone = count(a -> has_move[a] && s[a] == 0, axes(X, 2))
    shift = maximum((norm(X[:, a] - orig[:, a]) for a in axes(X, 2) if has_move[a]); init=0.0)
    @info "conformed to the observations: $moved boundary nodes moved (largest $(round(shift, digits=3)) mm), " *
          "$halved halved and $undone undone (inverted elements), $unobserved without crossings in reach"
    return (; moved, halved, undone, unobserved)
end

# Closest point to `p` on the triangle (a, b, c): Ericson, Real-Time Collision Detection, §5.1.5.
function _closest_on_triangle(p, a, b, c)
    ab, ac, ap = b - a, c - a, p - a
    d1, d2 = dot(ab, ap), dot(ac, ap)
    d1 <= 0 && d2 <= 0 && return a
    bp = p - b
    d3, d4 = dot(ab, bp), dot(ac, bp)
    d3 >= 0 && d4 <= d3 && return b
    vc = d1 * d4 - d3 * d2
    vc <= 0 && d1 >= 0 && d3 <= 0 && return a + d1 / (d1 - d3) * ab
    cp = p - c
    d5, d6 = dot(ab, cp), dot(ac, cp)
    d6 >= 0 && d5 <= d6 && return c
    vb = d5 * d2 - d1 * d6
    vb <= 0 && d2 >= 0 && d6 <= 0 && return a + d2 / (d2 - d6) * ac
    va = d3 * d6 - d5 * d4
    va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0 && return b + (d4 - d3) / ((d4 - d3) + (d5 - d6)) * (c - b)
    w = 1 / (va + vb + vc)
    return a + vb * w * ab + vc * w * ac
end
