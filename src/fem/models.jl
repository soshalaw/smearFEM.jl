# Abstract type for all models
abstract type AbstractModel end

"""
    LinearElasticity(; mesh=MeshgridCylinder(), λ=0.0, μ=0.0)

Isotropic linear elastic material on one isoparametric 3D mesh: small-strain increments
solved on the current geometry. With lengths in mm and forces in kg·mm/s², stresses and
the Lamé parameters are in kPa.

# Arguments
- `mesh::AbstractMeshgrid`: The mesh; its `NodeList` is the current geometry, which `simulate`
  and `volume_update!` move.
- `λ::Real`: First Lamé parameter.
- `μ::Real`: Shear modulus.
"""
mutable struct LinearElasticity <: AbstractModel
    mesh::AbstractMeshgrid
    λ::Float64
    μ::Float64

    LinearElasticity(; mesh::AbstractMeshgrid=MeshgridCylinder(), λ::Real=0.0, μ::Real=0.0) =
        new(mesh, Float64(λ), Float64(μ))
end

"""
    lame_parameters(E, ν)

Lamé parameters of an isotropic material from its Young's modulus and Poisson's ratio.

# Arguments
- `E::Real`: Young's modulus.
- `ν::Real`: Poisson's ratio, in (-1, 0.5).

# Returns
- `λ::Float64`: First Lamé parameter, in the units of `E`.
- `μ::Float64`: Shear modulus, in the units of `E`.
"""
function lame_parameters(E::Real, ν::Real)
    -1 < ν < 0.5 || throw(ArgumentError("Poisson's ratio must lie in (-1, 0.5), got $ν"))
    return E * ν / ((1 + ν) * (1 - 2ν)), E / (2 * (1 + ν))
end

"""
    update_model!(model::LinearElasticity)

Make the current geometry the model's initial state, the one `reset_model!` returns to.

# Arguments
- `model::LinearElasticity`: The model; modified in place.
"""
update_model!(model::LinearElasticity) = update_initial_state!(model.mesh, model.mesh.NodeList)

"""
    reset_model!(model::LinearElasticity)

Move the model's mesh back to its initial state.

# Arguments
- `model::LinearElasticity`: The model; modified in place.
"""
reset_model!(model::LinearElasticity) = reset_mesh!(model.mesh)

"""
    Stokes(; ndim=1, mesh_x, mesh_u, mesh_p, nDof_u=0, nDof_p=0, η, tick=0)

Mixed (Taylor-Hood-style) Stokes flow model on three meshes over the same elements: velocity
`mesh_u`, pressure `mesh_p` and geometry `mesh_x`. `η` holds one viscosity per time step for a
bulk-viscosity run (one value for a constant one); `tick` is the current step's index into it.
"""
mutable struct Stokes <: AbstractModel
    ne::Int
    ndim::Int
    mesh_x::AbstractMeshgrid
    mesh_u::AbstractMeshgrid
    nDof_u::Int
    mesh_p::AbstractMeshgrid
    nDof_p::Int
    η::Vector{Float64}
    tick::Int

    function Stokes(;
        ndim::Int=1,
        mesh_x::AbstractMeshgrid=MeshgridLine(),
        mesh_u::AbstractMeshgrid=MeshgridLine(),
        mesh_p::AbstractMeshgrid=MeshgridLine(),
        nDof_u::Int=0,
        nDof_p::Int=0,
        η::Vector{Float64}=Vector{Float64}(undef, 1),
        tick::Int=0
    )
        new(mesh_u.ne, ndim, mesh_x, mesh_u, nDof_u, mesh_p, nDof_p, η, tick)
    end
end

"""
    update_model!(model::Stokes)

Make the current geometry of all three meshes their initial state, the one `reset_model!`
returns to.
"""
function update_model!(model::Stokes)
    for mesh in (model.mesh_x, model.mesh_u, model.mesh_p)
        update_initial_state!(mesh, mesh.NodeList)
    end
end

"""
    reset_model!(model::Stokes)

Move all three meshes of the model back to their initial state.
"""
function reset_model!(model::Stokes)
    for mesh in (model.mesh_x, model.mesh_u, model.mesh_p)
        reset_mesh!(mesh)
    end
end
