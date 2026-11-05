using LinearAlgebra: norm
using Statistics: median
using ImageMorphology: label_components, component_lengths
using MarchingCubes: MC, march

# Paper-2 initial mesh: the FE mesh at t = 0, built from perception's fused field φ_s (a truncated
# signed distance, NaN where no camera saw the voxel). The table closes the unobserved bottom; any
# other unobserved patch is an error, not a guess.

"""
    mesh_from_field(phi, grid; table_z=0.0, elem_size, basis_order=2, out_dir=mktempdir()) -> MeshgridObserved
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

# Returns
- `MeshgridObserved`: Boundary groups `IEN_bottom` (on the table) and `IEN_free`.

Throws an `ArgumentError` for `table_z` outside the grid, no material, or material that does not
reach the table, and an error when the observed surface is not closed (an unobserved patch).
"""
function mesh_from_field(phi::AbstractArray{<:Real,3}, grid::PerceptionGrid; table_z::Real=0.0,
                         elem_size::Real, basis_order::Int=2, out_dir::String=mktempdir())
    elem_size > 0 || throw(ArgumentError("elem_size must be positive, got $elem_size"))
    basis_order in (1, 2) || throw(ArgumentError("basis_order must be 1 or 2, got $basis_order"))
    field, coords = _close_field(phi, grid, table_z)
    V, T, on_cap = _field_surface(field, coords, table_z, grid.delta)
    mkpath(out_dir)
    _write_surface_msh(joinpath(out_dir, "surface.msh"), V, T, on_cap)
    mesh_path = joinpath(out_dir, "observed.msh")
    rm(mesh_path; force=true)   # _get_mesh_data meshes only when the file is missing
    template = _template_path("observed_tet.geo")
    NodeList, IEN, face_IENs, nNodes, node_sets, ne = _get_mesh_data(mesh_path;
        params=Dict{String,Any}("elem_size" => Float64(elem_size)), template_path=template,
        mesh_order=basis_order, mesh_dim=3, body_group="Volume", body_dim=3,
        face_groups=["Bottom", "Free"], node_set_groups=["Bottom", "Free"])
    return MeshgridObserved(NodeList=NodeList, IEN=IEN, IEN_bottom=face_IENs[1], IEN_free=face_IENs[2],
        ID=_dof_ids(3, nNodes), basis_order=basis_order, nNodes=nNodes, ne=ne,
        bottom_nodes=node_sets[1], free_nodes=node_sets[2], effect_elem_sze=Float64(elem_size))
end

mesh_from_field(step::PerceptionStep, grid::PerceptionGrid; kwargs...) =
    mesh_from_field(step.phi, grid; kwargs...)

"""
    _close_field(phi, grid, table_z) -> (field, coords)

φ_s made meshable: padded by one voxel on every side, the table plane as the bottom, every NaN voxel
decided inside or outside, one piece of material without enclosed pockets of outside, |value| ≥ 1e-3·Δ.
`field` is negative inside [mm];
`coords` are the padded grid's voxel centres along each axis [mm].
"""
function _close_field(phi::AbstractArray{<:Real,3}, grid::PerceptionGrid, table_z::Real)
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

    # An unobserved region reaching the border is outside; one enclosed by observed surface is the
    # material's interior, deeper than perception's distance cap.
    unobserved = isnan.(F)
    labels = label_components(unobserved)
    outside_labels = _border_labels(labels)
    enclosed = unobserved .& .!in.(labels, Ref(outside_labels))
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
          "$(count(unobserved) - n_inside) as outside"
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

# The closed surface for Gmsh as MSH 2.2 with shared nodes, so the cap (entity 1) and the free
# surface (entity 2) meet along one curve; STL repeats the vertices of every triangle.
_write_surface_msh(path::String, V::Matrix{Float64}, T::Matrix{Int}, on_cap::BitVector) =
    _write_surface_msh(path, V, T, ifelse.(on_cap, 1, 2))

function _write_surface_msh(path::String, V::Matrix{Float64}, T::Matrix{Int}, entity_of::Vector{Int})
    open(path, "w") do io
        println(io, "\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$Nodes\n", size(V, 2))
        for a in axes(V, 2)
            println(io, a, " ", V[1, a], " ", V[2, a], " ", V[3, a])
        end
        println(io, "\$EndNodes\n\$Elements\n", size(T, 2))
        for t in axes(T, 2)
            entity = entity_of[t]
            println(io, t, " 2 2 ", entity, " ", entity, " ", T[1, t], " ", T[2, t], " ", T[3, t])
        end
        println(io, "\$EndElements")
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
    observed_cylinder_meshes(phi, grid; table_z=0.0, elem_size, out_dir=mktempdir())
        -> (mesh_u, mesh_p, mesh_x)

[not decided] Squeeze-flow meshes of a specimen perception observed at t = 0 under a flat top plate
(synthetic squeeze runs such as Carreau/5; paper 2 itself has a probe, not a plate): `mesh_from_field`'s
surface with the top face on the plate's plane as its own surface, so the three groups are those of a
Gmsh cylinder (`Top`, `Bottom`, `Lateral`) and `set_boundary_cond` finds the plates. The plate's height
is the median over the grid columns of the highest upward zero crossing (the top face; the rim's lip is
a minority); the field is cut at it like at the table, so nothing stands above the plate.

Coordinates as the Stokes model expects: the table at z = 0 (x, y stay in perception's world frame),
the table nodes exactly at 0 and the plate nodes exactly at the plate's height `h`.

# Arguments
- `phi::AbstractArray{<:Real,3}`: φ_s (nx, ny, nz) [mm], NaN where unobserved.
- `grid::PerceptionGrid`: Its grid.
- `table_z::Real`: Height of the table top [mm] in perception's frame.
- `elem_size::Real`: Target element size [mm].
- `out_dir::String`: Folder for `surface.msh`, `observed_cylinder.geo` and `.msh`.

# Returns
- `mesh_u`: Tet2, 3 DOF per node (velocity).
- `mesh_p`: Tet1 on the corner nodes of the same tets, 1 DOF (pressure).
- `mesh_x`: Tet2, 1 DOF (geometry).
"""
function observed_cylinder_meshes(phi::AbstractArray{<:Real,3}, grid::PerceptionGrid;
                                  table_z::Real=0.0, elem_size::Real, out_dir::String=mktempdir())
    elem_size > 0 || throw(ArgumentError("elem_size must be positive, got $elem_size"))
    Δ = grid.delta
    field, coords = _close_field(phi, grid, table_z)
    z_top = _plate_height(field, coords[3])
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

    mkpath(out_dir)
    entity_of = [c ? 1 : t ? 3 : 2 for (c, t) in zip(on_cap, on_top)]   # 1 table, 2 lateral, 3 plate
    _write_surface_msh(joinpath(out_dir, "surface.msh"), V, T, entity_of)
    msh = joinpath(out_dir, "observed_cylinder.msh")
    rm(msh; force=true)   # _get_mesh_data meshes only when the file is missing
    NodeList, IEN, faces, nNodes, sets, ne = _get_mesh_data(msh;
        params=Dict{String,Any}("elem_size" => Float64(elem_size)),
        template_path=_template_path("observed_cylinder_tet.geo"), mesh_order=2, mesh_dim=3,
        body_group="Volume", body_dim=3, face_groups=["Top", "Bottom", "Lateral"],
        node_set_groups=["Lateral", "Bottom", "Top"])
    side, bottom, top = sets
    h = z_top - table_z
    NodeList[3, :] .-= table_z
    # Gmsh's nodes on the planes are within rounding of them; the Stokes BCs test z == 0 and z == max z
    NodeList[3, :] .= clamp.(NodeList[3, :], 0.0, h)
    NodeList[3, bottom] .= 0.0
    NodeList[3, top] .= h
    # the rim curves' Gmsh point nodes are in no surface group but on the planes, as the BCs see them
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
