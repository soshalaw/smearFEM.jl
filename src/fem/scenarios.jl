"""
    AbstractScenario

Supertype for the physical experiment a model is driven through. Concrete subtype: `SqueezeFlow`.
"""
abstract type AbstractScenario end

"""
    SqueezeFlow(β=Float64[], q=…, C_uc=…, control="force", sim_time=0.0, t_steps=0.0,
                viscosity_type="constant", cParam=Float64[], β_top=Float64[], probe=nothing)

An object compressed between two plates. The constructor takes the three prescribed-velocity
blocks as a positional vector and stores them keyed by surface, so callers index by name rather
than by position.

The top plate moves rigidly in three directions, normal (n) and the two tangential ones (t1 = x,
t2 = y), each force- or velocity-controlled on its own. `cParam` holds one row per direction and
one column per time step. A plain vector is the normal history alone, and keeps the plate fixed
tangentially (both tangential directions velocity-controlled at zero), which is the squeeze flow
every result before the shear model was produced with.

Every parameter has a default: empty or zero-sized values, except `control` and
`viscosity_type`, which default to the most common configuration. (A dead `model` field used to
sit first and, being abstractly typed, forced an exception to the "defaults for every field"
guideline. It was never read anywhere and was removed 2026-09-20, dissolving the exception.)

# Arguments
- `β::Vector{Float64}`: Boundary slip/friction parameter of the bottom plate, and of the top
  plate too while `β_top` is empty.
- `q::Vector{SparseMatrixCSC{Float64, Int64}}`: Prescribed velocities, ordered top plate, bottom
  plate, lateral surface; stored as `q_d[:top]`, `q_d[:bottom]`, `q_d[:border]`. The lateral
  entry is all-zero — the side is a free surface, and `set_boundary_cond` never marks it.
- `C_uc::AbstractMatrix`: Constraint matrix mapping unconstrained to full degrees of freedom.
- `control`: `"force"` or `"velocity"` for each of (n, t1, t2), as a 3-vector. A single string
  applies to every direction `cParam` gives; with a vector `cParam` it is the normal direction's.
- `sim_time::Float64`: Total simulated time in seconds.
- `t_steps::Float64`: Time step size in seconds.
- `viscosity_type::String`: Viscosity law, e.g. `"constant"` or `"bulk_viscosity"`.
- `cParam`: Control history, 3 × n_steps (rows n, t1, t2), or a vector for the normal direction
  alone. A force is in kg*mm/s^2, not newtons; a velocity in mm/s.
- `β_top::Vector{Float64}`: Slip parameter of the top plate when it differs from the bottom's;
  empty (the default) ties it to `β`. `simulate` then reports sensitivities to (η, β_top, β)
  instead of (η, β).
- `probe`: `nothing` (the top plate of `simulate`) or a `ProbeContact`: a rigid probe in its place,
  driven by the same `cParam` and `control` (`simulate_probe`). The fits (`fit_model`,
  `estimate_window`, `predict_window`) then run the probe model; set it after `def_problem` (and
  `indent_mesh!` for a curved probe).
"""
mutable struct SqueezeFlow <: AbstractScenario
    β::Vector{Float64}
    q_d::Dict{Symbol, Matrix{Float64}}
    C_uc::AbstractMatrix
    control::Vector{String}
    sim_time::Float64
    t_steps::Float64
    viscosity_type::String
    cParam::Matrix{Float64}
    β_top::Vector{Float64}
    probe::Any                     # nothing or a ProbeContact (solver/probe.jl, included later)

    function SqueezeFlow(
        β::Vector{Float64}=Float64[],
        q::Vector{SparseMatrixCSC{Float64, Int64}}=[spzeros(Float64, 0, 0) for _ in 1:3],
        C_uc::AbstractMatrix=spzeros(Float64, 0, 0),
        control::Union{AbstractString,AbstractVector{<:AbstractString}}="force",
        sim_time::Float64=0.0,
        t_steps::Float64=0.0,
        viscosity_type::String="constant",
        cParam::AbstractVecOrMat{<:Real}=Float64[],
        β_top::Vector{Float64}=Float64[],
        probe=nothing
    )
        q_d = Dict{Symbol, Matrix{Float64}}(:top => q[1], :bottom => q[2], :border => q[3])
        new(β, q_d, C_uc, _plate_control(control, cParam), sim_time, t_steps, viscosity_type,
            _plate_history(cParam), β_top, probe)
    end
end

const PLATE_DIRECTIONS = 3   # normal, tangential 1 (x), tangential 2 (y)
const _CONTROL_TYPES = ("force", "velocity")

# The control history as 3 × n_steps: a vector is the normal row, the tangential rows zero.
function _plate_history(c::AbstractVecOrMat{<:Real})
    c isa AbstractVector && return vcat(reshape(Vector{Float64}(c), 1, :), zeros(2, length(c)))
    size(c, 1) == PLATE_DIRECTIONS ||
        throw(DimensionMismatch("cParam must have $PLATE_DIRECTIONS rows (n, t1, t2), got $(size(c, 1))"))
    return Matrix{Float64}(c)
end

# One control type per direction. A single string with a vector history drives the normal
# direction only; the plate is then held tangentially (velocity zero), as before the shear model.
function _plate_control(control, c::AbstractVecOrMat{<:Real})
    ctrl = if control isa AbstractString
        c isa AbstractVector ? [String(control), "velocity", "velocity"] :
                               fill(String(control), PLATE_DIRECTIONS)
    else
        String.(control)
    end
    length(ctrl) == PLATE_DIRECTIONS ||
        throw(ArgumentError("control needs one entry per direction (n, t1, t2), got $(length(ctrl))"))
    all(in(_CONTROL_TYPES), ctrl) || throw(ArgumentError("Control type is unknown: $ctrl"))
    return ctrl
end

"""
    shear_active(scene::SqueezeFlow) -> Bool

Whether the top plate can move tangentially: a tangential direction is force-controlled, or
velocity-controlled with a non-zero velocity at some step. Without it `simulate` solves the
squeeze flow with the plate held tangentially, exactly as before the shear model.
"""
shear_active(scene::SqueezeFlow) =
    any(d -> scene.control[d] == "force" || any(!iszero, view(scene.cParam, d, :)), 2:PLATE_DIRECTIONS)