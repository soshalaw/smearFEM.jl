"""
    AbstractGeometry

Supertype for the shape of the object being squeezed. A geometry is a thin wrapper carrying only
the dimensions; it exists so that `def_problem` and `set_model` dispatch on it. Adding a shape
means adding a subtype plus a `def_problem`/`set_model` method pair, not branching inside the
existing methods.

Concrete subtypes: `Cylinder`, `Cuboid`, `ObservedCylinder` (3D), `Disk`, `Square` (2D), `Segment` (1D).
"""
abstract type AbstractGeometry end

"""
    Cylinder(r=1.0, h=1.0)

3D cylinder — the default squeeze-flow geometry.

# Arguments
- `r::Number`: Radius, in mm.
- `h::Number`: Height, in mm.
"""
mutable struct Cylinder{R<:Number,H<:Number} <: AbstractGeometry
    r::R
    h::H

    Cylinder(r::R=1.0, h::H=1.0) where {R<:Number,H<:Number} = new{R,H}(r, h)
end

"""
    ObservedCylinder(phi, grid, table_z=0.0, out_dir=mktempdir(), curved_boundary=false,
                     uniform_size=false, conform=false, free=nothing)

[not decided] A specimen as perception observed it at t = 0, under a flat top plate (synthetic
squeeze runs such as Carreau/5): its fused field φ_s and grid. `set_model` meshes it with
`observed_cylinder_meshes`. There is no default field or grid: an observation has no neutral value.

# Arguments
- `phi::AbstractArray{<:Real,3}`: φ_s (nx, ny, nz) [mm], NaN where unobserved.
- `grid::PerceptionGrid`: Its grid.
- `table_z::Real`: Height of the table top [mm] in perception's frame.
- `out_dir::String`: Folder for the mesher's files.
- `curved_boundary::Bool`: [not decided] Lateral P2 mid-nodes on the observed surface
  (`observed_cylinder_meshes`).
- `uniform_size::Bool`: [not decided] Element size from the target size only (`observed_cylinder_meshes`).
- `conform::Bool`: [not decided] Every boundary node on the camera observations, sharp edges
  included (`observed_cylinder_meshes`).
- `free`: Perception's free-space counts (as `phi`), or `nothing` (`observed_cylinder_meshes`).
"""
mutable struct ObservedCylinder <: AbstractGeometry
    phi::Array{Float64,3}
    grid::PerceptionGrid
    table_z::Float64
    out_dir::String
    curved_boundary::Bool
    uniform_size::Bool
    conform::Bool
    free::Union{Nothing,Array{UInt8,3}}

    ObservedCylinder(phi::AbstractArray{<:Real,3}, grid::PerceptionGrid, table_z::Real=0.0,
                     out_dir::String=mktempdir(), curved_boundary::Bool=false, uniform_size::Bool=false,
                     conform::Bool=false, free::Union{Nothing,AbstractArray{<:Integer,3}}=nothing) =
        new(Float64.(phi), grid, Float64(table_z), out_dir, curved_boundary, uniform_size, conform,
            isnothing(free) ? nothing : UInt8.(free))
end

"""
    ObservedCylinder(field_h5; out_dir=mktempdir(), curved_boundary=false, uniform_size=false,
                     conform=false)

[not decided] The specimen at t = 0 from perception's field file (step 0 of a
`reconstruct_bag.py --save-field` file), with the file's `table_z` attribute [m] and its free-space
counts when it has them.
"""
function ObservedCylinder(field_h5::AbstractString; out_dir::String=mktempdir(),
                          curved_boundary::Bool=false, uniform_size::Bool=false, conform::Bool=false)
    data = read_perception_steps(field_h5)
    table_z = h5open(f -> 1e3 * read(attributes(f)["table_z"]), field_h5)   # m -> mm
    return ObservedCylinder(data.steps[1].phi, data.grid, table_z, out_dir, curved_boundary, uniform_size,
                            conform, data.steps[1].free)
end

"""
    Cuboid(lx=1.0, ly=1.0, lz=1.0, edge_radius=nothing)

3D box, compressed along `lz`.

# Arguments
- `lx::Number`, `ly::Number`: Cross-section dimensions, in mm.
- `lz::Number`: Height, in mm.
- `edge_radius::Union{Float64,Nothing}`: Fillet radius on the vertical edges, `nothing` for
  sharp ones. Forwarded to the mesher, which needs it at `.geo` template level.
"""
mutable struct Cuboid{X<:Number,Y<:Number,Z<:Number} <: AbstractGeometry
    lx::X
    ly::Y
    lz::Z
    edge_radius::Union{Float64,Nothing}

    Cuboid(lx::X=1.0, ly::Y=1.0, lz::Z=1.0,
           edge_radius::Union{Float64,Nothing}=nothing) where {X<:Number,Y<:Number,Z<:Number} =
        new{X,Y,Z}(lx, ly, lz, edge_radius)
end

"""
    Disk(r=1.0)

2D disk — the axisymmetric cross-section standing in for a cylinder.

# Arguments
- `r::Number`: Radius, in mm.
"""
mutable struct Disk{R<:Number} <: AbstractGeometry
    r::R

    Disk(r::R=1.0) where {R<:Number} = new{R}(r)
end

"""
    Square(lx=1.0, ly=1.0)

2D rectangle — the plane-strain cross-section standing in for a box.

# Arguments
- `lx::Number`, `ly::Number`: Dimensions, in mm.
"""
mutable struct Square{X<:Number,Y<:Number} <: AbstractGeometry
    lx::X
    ly::Y

    Square(lx::X=1.0, ly::Y=1.0) where {X<:Number,Y<:Number} = new{X,Y}(lx, ly)
end

"""
    Segment(l=1.0)

1D segment, used for the one-dimensional verification cases.

# Arguments
- `l::Number`: Length, in mm.
"""
mutable struct Segment{L<:Number} <: AbstractGeometry
    l::L

    Segment(l::L=1.0) where {L<:Number} = new{L}(l)
end

"""
    ndim(geom)

Spatial dimension of a geometry: 3 for `Cylinder` and `Cuboid`, 2 for `Disk` and `Square`, 1 for
`Segment`.

# Arguments
- `geom::AbstractGeometry`: The geometry.

# Returns
- `::Int`: Number of spatial dimensions.
"""
ndim(::Union{Cylinder,Cuboid,ObservedCylinder}) = 3
ndim(::Union{Disk,Square})     = 2
ndim(::Segment)                = 1
