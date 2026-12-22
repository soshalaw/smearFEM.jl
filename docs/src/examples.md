# Examples

## Squeeze between two plates

```julia
using smearFEM

mesh = meshgrid_cylinder(25.0, 40.0; mesh_type=:unstructured, element_shape=:Hex, basis_order=2,
                         elem_size=6.0, mesh_path=joinpath(pkgdir(smearFEM), "mesh_files"))
λ, μ = lame_parameters(10.0, 0.35)                  # kPa
mdl = LinearElasticity(mesh=mesh, λ=λ, μ=μ)

r = simulate(mdl, fill(-0.05, 100); control="displacement", β=1.0, sensitivities=true)
```

## Volume update

```julia
reset_model!(mdl)
X = mesh.NodeList
side = mesh.side_nodes
normals = vcat(X[1:2, side] ./ sqrt.(sum(abs2, X[1:2, side], dims=1)), zeros(1, length(side)))
u = volume_update!(mdl, side, normals, fill(0.5, length(side)); β_table=1e-3)
```

## Stokes squeeze flow (paper 1)

A force-controlled squeeze of a cylinder (r 25 mm, h 40 mm) between two plates. Forces are in
kg·mm/s² (1 N = 1000), negative = pushing down.

```julia
using smearFEM

r, h, η, β, dt = 25.0, 40.0, 100.0, 100.0, 0.1
F = fill(-9518.61, 10)                                  # one entry per time step
model, scene = def_problem(Cylinder(r, h), 6, η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, β, F, "force",
                           "constant", length(F) * dt, dt; GMESH_MESH=false)
conditions = Conditions(camera_matrix=get_camera_matrix(), obj_pose=[150.0, 0.0, 20.0],
                        viewing_angles=[0.0])
out = simulate(model, scene, conditions)
pos3D = out[4]                                          # node positions per step
```

## A rigid probe of any shape

The same cylinder pushed by a sphere of radius 50 mm. The contact set follows the probe's level
set: nodes that enter the probe join the contact.

```julia
model, scene = def_problem(Cylinder(r, h), 6, η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, β, F, "force",
                           "constant", length(F) * dt, dt; GMESH_MESH=false)
probe = SphereProbe(50.0)
x_p = [0.0, 0.0, h + 50.0 - 1.0]                        # centre: 1 mm into the top face
faces = indent_mesh!(model, probe, x_p)                 # fit the top face to the sphere
res = simulate_probe(model, scene, probe; x_p=x_p, faces=faces)
res.probe_position[:, end], length(res.contact_history[end])
```

Several probes at once (for example the two fingers of a gripper, `RoundedBoxProbe`) move under
velocity control with `simulate_probes`; `experiments/stokes/gripper/` uses it to pinch cubes into
letters.
