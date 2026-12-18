# The gripper-letters demo: a two-finger gripper (two rounded-cuboid probes, velocity control) pinches a 40 mm
# cube of Stokes material on the table into a letter seen from above. Spec:
# claud_docs/specs/2026-12-18-gripper-letters-design.md. This file: the cube model and the pinch scenario.

using smearFEM
using LinearAlgebra
include(joinpath(@__DIR__, "..", "field_models.jl"))

"""
    cube_model(; L=40.0, elem_size=3.0, η=100.0, Δ=0.5) -> Stokes

An L-mm cube of Stokes material standing on the table z = 0, centred on the z axis, meshed from its signed
distance (field spacing Δ, Tet2 elements of size `elem_size` mm) with the whole free surface as the contact
pool.
Marching cubes bevels the 12 edges by about one voxel (volume 0.55 % short at Δ 0.5).
"""
function cube_model(; L=40.0, elem_size=3.0, η=100.0, Δ=0.5)
    box(p) = max(abs(p[1]) - L / 2, abs(p[2]) - L / 2, -p[3], p[3] - L)
    return field_stokes(sd_field(box; Δ, half=L / 2 + 5.0, ztop=L + 5.0)...; elem_size, η)
end

"""
    pinch_scene(mdl, n_steps; β_b=1.0, β_c=100.0, dt=0.5) -> SqueezeFlow

The scenario of a pinch on `mdl`: `n_steps` steps of `dt` s, table slip β_b, finger slip β_c, viscosity from
the model. The finger velocities are passed to `simulate_probes`; the scene's control rows are velocity, zero.
"""
pinch_scene(mdl::Stokes, n_steps::Integer; β_b=1.0, β_c=100.0, dt=0.5) =
    probe_scene(mdl, β_b, zeros(3, n_steps), ["velocity", "velocity", "velocity"], dt; βc=β_c)
