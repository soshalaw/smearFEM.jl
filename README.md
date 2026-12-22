# smearFEM.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://soshalaw.github.io/smearFEM.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://soshalaw.github.io/smearFEM.jl/main/)
[![Build Status](https://github.com/soshalaw/smearFEM.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/soshalaw/smearFEM.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/soshalaw/smearFEM.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/soshalaw/smearFEM.jl)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

A finite-element library for the SMEAR (Soft Matter Exploring Autonomous Robot) project: it simulates
soft, viscous objects (dough, clay) pressed by plates, probes and grippers, and recovers their
material parameters from what cameras see.

- **Squeeze flow** (`simulate` on a `Stokes` model): an object squeezed between two plates, solved
  as Stokes flow on Taylor-Hood elements (Q2/Q1 hex or P2/P1 tet) with Navier slip on the plates.
  Force, velocity or mixed control per direction (a sideways force shears the top plate), exact
  sensitivities of every node position to the viscosity η and the slips β.
- **Rigid probes of any shape** (`simulate_probe`): a flat plate, sphere, ellipsoid or rounded box
  described by a level set pushes into the object; the contact set grows as nodes enter the
  probe. `simulate_probes` moves several probes at once, for example the two fingers of a gripper.
- **Parameter estimation** (`fit_model`, `estimate_window`, `predict_window`): Gauss-Newton or
  Levenberg-Marquardt fits of θ = [η, β] (or [η, β_top, β_bottom]) to observed 2D contours or 3D
  surface points, with the analytic sensitivities above.
- **Meshes from observations** (`mesh_from_field`): a tetrahedral mesh of the object at t = 0 from
  the signed-distance field the perception package fuses from the cameras.
- **Volume update** (`volume_update!`): the mesh moved so that its surface follows new observations,
  with occluded parts filled in, interior remeshing and sliver flips to keep elements valid.
- **Linear elasticity** (`simulate` on a `LinearElasticity` model): the same squeeze for a
  compressible elastic solid, a few milliseconds per step.
- **Perception link** (`open_perception_link`, `read_perception_steps`): one record per time step
  from the Python perception package, live over a socket or from a file.

Lengths are in mm, forces in kg·mm/s² (1 N = 1000), viscosities in kg/(mm·s) and stresses in kPa.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/soshalaw/smearFEM.jl.git")
```

Or for local development:

```julia
using Pkg
Pkg.develop(path="/path/to/smearFEM.jl")
Pkg.instantiate()
```

**Requirements:** Julia 1.11 or later. All dependencies are listed in `Project.toml` and installed
automatically. Gmsh ships as an artifact via `Gmsh.jl`; a `gmsh` command on `PATH` is used instead
when present. The sparse direct solver is MKL Pardiso where MKL exists (x86-64 Linux and Windows)
and UMFPACK elsewhere (every Mac and ARM machine): same results, slower factorizations.

## Package layout

| Path | Contents |
|------|----------|
| `src/smearFEM.jl` | Module entry: the single export list and include order |
| `src/fem/` | Basis functions and quadrature, models (`Stokes`, `LinearElasticity`), geometries, scenarios, mesh types and generators (`meshes/`, including the observed-field mesher) |
| `src/solver/` | Stokes squeeze flow (`stokes_solver.jl`, `squeeze_system.jl`, `shape_sensitivity.jl`), rigid probes (`probe.jl`, `probe_system.jl`, `probe_sensitivity.jl`), linear elasticity and the volume update, the sparse solver backend |
| `src/optimization/` | Cost functions, Gauss-Newton / Levenberg-Marquardt fits, window estimation, the volume fill (matching, normals, sticking, remeshing, curved edges, sliver flips) |
| `src/io/` | CSV / JSON / HDF5 / VTK readers and writers, contact output, plotting and animation, Gmsh driver, perception link |
| `src/analysis/` | Point-cloud metrics (Hausdorff, Chamfer) |
| `experiments/stokes/` | Paper-1 squeeze runs, probe shapes and sizes, the probe stress test, the gripper letters demo (`gripper/`, with its own README) |
| `experiments/occlusion_fill/`, `mesh_init/`, `convergence_analysis/`, `elasticity/` | Volume-fill drivers, observed-mesh checks, convergence sweeps, the elasticity benchmark |
| `mesh_files/` | Gmsh `.geo` templates plus the generated-mesh cache (see [`mesh_files/USAGE.md`](mesh_files/USAGE.md)) |
| `test/` | Unit and integration tests |

## Quick start

A force-controlled squeeze of a cylinder (r 25 mm, h 40 mm), then the same cylinder pushed by a
sphere of radius 50 mm:

```julia
using smearFEM

r, h, η, β, dt = 25.0, 40.0, 100.0, 100.0, 0.1
F = fill(-9518.61, 10)                                  # plate force per step, kg·mm/s²
model, scene = def_problem(Cylinder(r, h), 6, η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, β, F, "force",
                           "constant", length(F) * dt, dt; GMESH_MESH=false)
conditions = Conditions(camera_matrix=get_camera_matrix(), obj_pose=[150.0, 0.0, 20.0],
                        viewing_angles=[0.0])
out = simulate(model, scene, conditions)
out[4]                                                  # node positions per step
out[7]                                                  # ∂x/∂η, ∂x/∂β per step

model, scene = def_problem(Cylinder(r, h), 6, η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, β, F, "force",
                           "constant", length(F) * dt, dt; GMESH_MESH=false)
probe = SphereProbe(50.0)
x_p = [0.0, 0.0, h + 50.0 - 1.0]                        # sphere centre, 1 mm into the top face
faces = indent_mesh!(model, probe, x_p)
res = simulate_probe(model, scene, probe; x_p=x_p, faces=faces)
res.probe_position, res.contact_history
```

The linear elastic squeeze and the volume update:

```julia
mesh = meshgrid_cylinder(25.0, 40.0; mesh_type=:unstructured, element_shape=:Hex, basis_order=2,
                         elem_size=6.0, mesh_path=joinpath(pkgdir(smearFEM), "mesh_files"))
λ, μ = lame_parameters(10.0, 0.35)                      # kPa
mdl = LinearElasticity(mesh=mesh, λ=λ, μ=μ)
r = simulate(mdl, fill(-0.05, 100); control="displacement", β=1.0, sensitivities=true)

reset_model!(mdl)
X = mesh.NodeList
side = mesh.side_nodes
normals = vcat(X[1:2, side] ./ sqrt.(sum(abs2, X[1:2, side], dims=1)), zeros(1, length(side)))
u = volume_update!(mdl, side, normals, fill(0.5, length(side)); β_table=1e-3)
```

The Gmsh mesh `elem_size` of cylinders and boxes is a count (layers through the height), not a
length. Write VTK output with `write_scene` / `write_vtk`; the experiment scripts write ParaView
series and GIFs to folders under the configured data directory.

## Configuration

smearFEM resolves data paths via a three-tier system (highest priority first):

1. **Environment variables**: `SMEAR_DATA_DIR`, `SMEAR_MESH_DIR`, `SMEAR_SCRATCH_DIR`
2. **Config file**: `config.toml`, searched for from the package root upwards. It lives in the
   `smear-modules` directory alongside this repo, so smearFEM.jl and smearPerception share one
   copy — start from `smear-modules/config.toml.example`:
   ```toml
   data_dir    = "../SMEAR-DataFiles/Data"
   scratch_dir = "/tmp/smear"
   ```
   Relative paths are resolved against the directory holding `config.toml`, and `${VAR}`
   references are expanded from the environment. Set `SMEAR_CONFIG_FILE` to point elsewhere.
3. **Defaults**: `~/SMEAR-Data` for data, `<data_dir>/meshes` for meshes, `/tmp/smear` for scratch
   (`~/SMEAR-Scratch` on Windows).

`get_mesh_dir()` / `SMEAR_MESH_DIR` is resolved for external tools that share `config.toml`; the
Gmsh mesh cache itself always lives in the repository's `mesh_files/`.

A tier is skipped with a warning if the directory it names does not exist.

```julia
using smearFEM
show_config()                                    # print all resolved directories
resolve_data_path("ground_truth/sim_data/...")   # → absolute path under data_dir
resolve_mesh_path("channel.msh")                 # → absolute path under mesh_dir
get_scratch_dir()                                # → scratch directory
create_output_dir("my_experiment")               # → created directory under scratch
```

## Performance

```bash
julia -O3 --threads=auto --project experiments/elasticity/benchmark.jl [Hex|Tet] [order] [elem_size]
```

The sparsity pattern, the element-to-matrix gather lists and the factorization's symbolic
analysis are built once per mesh (0.15–0.5 s, cached across calls; the first call of a session
also compiles, ~1.5 s). A squeeze step then refills the stiffness at the current geometry in
parallel (~2 ms) and solves by iterative refinement against a factorization reused across steps.
The first step of every call factorizes afresh, so results never depend on earlier calls. The
factorization uses MKL Pardiso where MKL is available (x86-64 Linux and Windows), refactorizing
(~9 ms) once the mesh has deformed enough, typically every ~10 steps, and UMFPACK elsewhere —
every Mac and ARM machine — where a factorization takes ~150 ms.

Measured on an 8-thread laptop (other applications running), on the paper-1 cylinder (Gmsh,
element size 6 mm), 100 displacement-controlled steps of 0.05 mm (12.5 % compression); force
control (10.9 %) gives the same numbers within 0.5 ms. Medians and maxima are over steps 2–100:

| Mesh, backend | Squeeze step, median (max) | With sensitivities, median (max) | First step | Volume update |
|---------------|----------------------------|----------------------------------|------------|---------------|
| Hex Q2, 1,885 nodes, Pardiso | 6.9 ms (17 ms) | 15.0 ms (28 ms) | 17–27 ms | 20 ms |
| Tet P2, 2,555 nodes, Pardiso | 6.5 ms (17 ms) | 14.4 ms (27 ms) | 18–27 ms | 20 ms |
| Hex Q2, UMFPACK | 7.7 ms (15 ms) | 22 ms (40 ms) | 130–160 ms | 130 ms |
| Tet P2, UMFPACK | 7.8 ms (20 ms) | 24 ms (42 ms) | 155–175 ms | 160 ms |

With Pardiso and without sensitivities every step after the first stays within 20 ms (≥ 50 Hz);
with sensitivities ~7 % of steps exceed it (the steps that refactorize). With UMFPACK the steps
are as fast, but sensitivities push about half of them over 20 ms, and the first step and the
volume update each cost a full factorization.

The Stokes squeeze (`simulate`) uses the same scheme: a fixed sparsity pattern refilled each step
and a reused factorization. On the paper-1 cylinder (Hex Q2, 2,197 nodes, 50 force-controlled steps)
a call averages 61 ms per step, 67 ms with the exact sensitivities, on a 4-core 2.1 GHz Xeon (setup
included). A probe step factorizes afresh (its contact set changes): about 0.2 s on the same mesh with
sensitivities; at 60,000 unknowns Pardiso's factorization alone takes about 0.65 s per step.


## Testing

```julia
using Pkg
Pkg.test("smearFEM")
```

The full suite (104,341 checks) takes about 35 minutes on a 4-core machine. Single files run directly,
except `test/qa.jl` (Aqua quality checks), which needs the test environment:

```bash
julia --project -e 'include("test/squeeze_system_test.jl")'
julia --project -e 'include("test/probe_test.jl")'
julia --project -e 'include("test/linear_elasticity_test.jl")'
```

`test/perception_link_test.jl` is not part of `Pkg.test()`; run it directly.

Known failures (13, all present before the latest merge):
- Aqua's stale-dependency check (1): `CurveFit` and `Dierckx` are used only by experiment scripts.
- `fit_model` on fused φ_s fields (8): the 3D fit with `GatedClosestPointCost` and with
  `NormalSearchCost` does not recover η and β from the synthetic fields (an open research question,
  not a code fault).
- Observed meshes, where only Gmsh's in-process API is available (4): with no `gmsh` command on
  `PATH`, two calls on the same input give different meshes, and four checks compare meshes node for
  node. They pass where the `gmsh` CLI is installed.

## Documentation

- [API reference](https://soshalaw.github.io/smearFEM.jl/dev/)
- [`mesh_files/USAGE.md`](mesh_files/USAGE.md) — mesh template usage, element-count calibration, caching
- [`CONTRIBUTING.md`](CONTRIBUTING.md) — development setup, code style, PR process
- [`docs/coding_guide.md`](docs/coding_guide.md) — internal conventions

Build the docs locally with `julia --project=docs docs/make.jl`.

## License

MIT License — see [LICENSE](LICENSE) for details.

## Support

- **GitHub Issues**: [Report a bug or request a feature](https://github.com/soshalaw/smearFEM.jl/issues)
- **Documentation**: [API Reference](https://soshalaw.github.io/smearFEM.jl/dev/)
