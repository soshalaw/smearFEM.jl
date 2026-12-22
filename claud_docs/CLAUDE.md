# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

smearFEM.jl is a Julia FEM library for the SMEAR robotics project. It simulates **squeeze flow**
of a soft object compressed between two plates with a mixed-element Stokes solver, renders the
deforming silhouette through a camera model, and inverts that pipeline to recover material
parameters `θ = [η, β]` (shear viscosity, boundary slip/friction) from observed border contours,
via Gauss-Newton / Levenberg-Marquardt using analytic sensitivities.

`README.md` has the full quick-start, core-concept walkthrough, and config system. Read it before
making non-trivial changes — this file covers commands and architecture that isn't obvious from a
single file.

This repo is pure Julia — every convention below is Julia-specific. The sibling Python package,
`../smearPerception`, has its own `CLAUDE.md` with different (sometimes opposite, e.g. `print` vs
`@debug`/`@info`) style conventions; don't carry this file's rules over there. The two packages
share one `config.toml` (`../config.toml`) and mirror each other's path-resolution scheme
(`src/config.jl` here, `src/config.py` there) — check both sides if you touch config resolution.

## Current state: the integrated line (2026-12-18) — branch `features/integration`

**2026-12-22: `features/integration_gripper` = this line + `features/gripper_letters`** (see the gripper section), the full
code so far except step-cost (owner's D3: separate follow-up). Publish pass the same day: README rewritten for the whole
package (it still described `features/linear_elasticity`), docs build again (API split into pages, exported names only;
examples verified), no `/home/...` paths left in experiments. Old divergent branches (IGA*, dev, gpu_optimization,
model_optimization, tet_mesh, ...) are not part of the integration.

One line now holds everything the per-branch sections below describe (they stay as history; where one says "branch X
only", "not merged" or "not built", this section wins):
- **Merged:** `features/level_set_contact` (probe, contact update, force-controlled shear), `occlusion-fill` (volume fill,
  sliver flips, `NormalSearchCost`, up to its f5cfd99 tip), and `probe_node_release`. `simulate_probe` has the contact
  node release in the code, **off by default** (`release=false`, bit-identical); `simulate_probe` also refuses a mesh
  whose topology a fill changed (`_assert_topology_unchanged`, squeeze_system.jl). step-cost is not merged (own plan).
- **Contact output, one writer:** `src/io/contact_output.jl` (`contact_join_steps`, `contact_surface`,
  `write_contact_series`: `contact.pvd` faces + `contact_nodes.pvd` points, one entry per step, same count as
  `contact_count.csv`; a step without contact has no `joined` field). Face and edge tables live in
  `src/fem/meshes/mesh_faces.jl` (`_TET_FACES` is gone).
- **Experiments:** `experiments/stokes/paper1_cases.jl` (`PAPER1`, `PAPER1_SLIP`, `f_ext` lookup),
  `probe_runs.jl` (`run_until_fold`, `write_probe_run`, `contact_gif`, `contact_surface_gif`), `probe_meshes.jl`
  (`setup`, `SLIP`, `with_slip`: runs with a slip and puts `DEFAULT_SLIP` back). Outputs go to
  `resolve_data_path("experiments/sim_data/probe_sizes")` and `.../probe_stress` (not `/home/user/...`).
- **ParaView views:** `contact_surface_view.py` (pvbatch; shows `probe.pvd`), `probe_view.py`, `probe_render.py` (red
  points from `contact_nodes.pvd`; run it with `/opt/ParaView/bin/pvpython`, the pip vtk 9.1 cannot read some files).
- **`move_to_trash(path)`** (src/io/io.jl): scripts never `rm` a case folder; it is moved into a `to_delete` **on the
  same disk** (`~/to_delete/<rel. to ~>`, or `<mount root>/to_delete/<rel. to root>` for the SSD behind `SMEAR-DataFiles`),
  always a rename, never a copy; it throws rather than cross disks.
- **Known test failures** (`Pkg.test()` on this tree: 103997 pass, 9 fail, 1 error): Aqua stale deps (1); `fit_model_3d`
  on φ_s fields, 4 with the gated cost and 4 with `NormalSearchCost`; the immersed-sphere drag error at probe_test.jl
  (a probe solve that does not converge on this machine; the unmerged line fails it too).

## Force-controlled shear (2026-12-14) — branch `features/force_controlled_shear`

From `features/volume_update` (merged into `features/integration`). `cParam` may be 3 × n_steps (rows n, x, y) with
`control` a string or one entry per direction ("force"/"velocity", mixed allowed); `def_problem(...; β_top)`
sets the top slip separately (empty = β). A vector `cParam` is the old model exactly (plate held
tangentially; bit-identical outputs). `simulate` returns a 10th output `plate` (3 × n_steps) and, with
β_top set, sensitivities `[η, β_top, β]`. Formulation: the owner's notes pp. 14–18 as corrected
(slip-traction plate rows, symmetric). Tests: `test/squeeze_system_test.jl` 140. The Hex2 surface
quadrature (2×2 on 9 nodes) leaves the slip mass matrices singular: see memory.md 2026-12-14.
**Shear near no-slip fixed (2026-12-17, ported from `features/probe_node_release`):** `_lagged_solve!` and the elastic
`_refined_solve!` also stop when the componentwise backward error (`_backward_error` in elastic_system.jl, Oettli-Prager,
each row's scale floored at eps × the largest) is ≤ 64 eps: at β 1e8 the residual stalls near 1e-8 ‖b‖ (K entries 2e11
next to 6e2) and the lagged solve threw. Checked only when the residual test fails, so other runs are bit-identical.
Shear runs go to β 1e12. Tests: squeeze_system 263, linear_elasticity 62. The probe's `_probe_solve!` has the same
stop (on Hex at β 1e8 it stalled at 5e-10 ‖b‖ and returned silently after 5 rounds; it now throws when neither test
is met); probe shear runs to β 1e12 (Hex, Tet), test "shear near no-slip" in probe_test.
The Tet10 surface quadrature, verified 2026-12-17
(memory.md): Tet10's 3-point rule zeroes every face-vertex row (null space = all vertex nodes); at β → ∞ the vertices keep
slipping (bottom u_t 6-20 % of the bulge velocity, ne 14-4) and the U difference to the exact rule falls only ~h^1.2
(1.4 % → 0.33 %); at β ≤ 100 it is ≤ 0.1 % and falls ~h²; Hex 2×2 ≤ 0.1 % in U. **Decided by testing (owner: "decide the
best approach by testing"): KEEP the current rule.** Against extrapolated fine-mesh limits (Tet up to ne 22 = 88k nodes,
Hex up to ne 16; 10-step squeeze h(t) and bulge profile, one-step shear U_n, U_t) it is as accurate or more accurate at
every mesh size and β tested (Tet β 1e4: 2-4× smaller error), except the Tet bulge at β 100 (exact ≤ 15 % better, both
< 1 %). The free vertex slip at β → ∞ is local; the integrated response does not suffer. memory.md 2026-12-17 (evening).
**Three-parameter fit (2026-12-15):** `fit_model`/`estimate_window`/`predict_window` take θ = [η, β] (slips tied:
`_set_params!` empties `scene.β_top`) or θ = [η, β_top, β_b] (sets `β_top`, `β`); stats add "θ", "θList", "β_top"
("β" = bottom slip). Synthetic 3D side-node fits recover θ to ~1e-8 noise-free (gn, lm; shear and squeeze). With 0.05 mm
noise, 5 seeds, 1 s: shear η ≤ 0.1 %, β_b ≤ 6 %, β_top ≤ 10 %; squeeze only η ≤ 0.4 %, β_top ≤ 15 %, β_b ≤ 55 %.
**Exact sensitivities (2026-12-14, owner's "Exact shape term"):** `simulate` now adds the geometric term ∂v/∂X·S
each step (`src/solver/shape_sensitivity.jl`: matrix-free (∂K/∂X·W)x, threaded, one extra solve per parameter on the
reused factorization), so dX/dθ equals whole-run finite differences to ~1e-7 at every step (frozen was off by up to 40 %
for β_top under shear). `simulate(...; frozen_geometry=true)` is the old approximation, bit-identical to 86d9f04.
The top plate's tangential directions are global (flat plate): the shape term does not move P_t with a tilted top face.
The 3D GIFs of `simulate` (`3D_grid`, `surface3D_grid`) draw the top plate as a translucent slab (`plate_frames`, exported; it follows `plate`, not the fluid's top nodes, which trail it under slip)
and the fixed bottom plate under the specimen (`bottom_plate_frame`, exported, same size). `animate_fields(...; plate)` takes one or a vector.

## Rigid probe of arbitrary shape (2026-12-16) — branch `features/probe`

From `features/force_controlled_shear` (0fdd4e1); owner: "start implementing … in a different branch features/probe".
Formulation: `/home/user/probe_arbitrary_surface.pdf` (multiplier form, ADT notation). `simulate_probe(mdl, scene,
probe; x_p, faces)` (src/solver/probe_system.jl) is a separate entry point; `simulate` is unchanged. Probes
(src/solver/probe.jl): `FlatProbe`, `SphereProbe(R)`, `EllipsoidProbe(a, b, c)` by level set (φ, ∇φ, H, n = -∇φ/|∇φ|).
Unknowns z = [a_0; p; λ]: all three velocity components at the contact nodes, one multiplier per contact node (n·u = n·u_p);
nodal slip S = β_c P̂ M_Γ P̂ (exact normals; equals the plate's slip on a flat probe); M0 has no u_p, so one
factorization per step, three unit responses Z, C = E'SE - G'Z, mixed control per direction by partitioning C. Scene
rows (n, t1, t2) = (z, x, y), as for the plate; β_c = `scene.β_top` or β. `indent_mesh!` fits a flat-topped mesh to
a curved probe (linear blend to the table).
**Contact set from the level set (2026-12-17, owner: "negative sdf point projected on the surface of the probe and force
applied … every iteration"):** one multiplier per CANDIDATE node (pool [IEN_top IEN_sides] nodes + side nodes with all
three velocities free; table nodes excluded) on a fixed pattern; inactive = λ row identity. Each step after the Euler
move: candidates with φ/|∇φ| < −1e-9 L join (bilateral, never released), every active node goes to its closest point
(`_closest_point`, J for the sensitivities: dX ← dx_p + J(dX − dx_p)), Pardiso/UMFPACK re-analysed when the set grows,
a non-candidate node inside throws, fold check (det J at nodes + Hex Gauss points of elements at the contact; only
points valid at the start count: the structured cylinder's Hex27 have det J < 0 on one corner edge). Contact faces =
pool faces with all nodes active (slip only there). Start set: `nodes`, else `faces`' nodes, else candidates on the probe;
`contact_update=false` = the old fixed set. `ProbeContact` carries `nodes` between windows. Sensitivities exact at a
fixed contact history (FD ≤ 4e-7 with entries). The Gmsh cylinder now stores its lateral faces in `IEN_sides` (it dropped
them); `MeshgridCylinder`'s `IEN_sides` default is 0 × 0 (was an uninitialised 4 × 1). Plan, review and numbers:
`claud_docs/plans/2026-12-17-probe-contact-update.md`.
**Level-set start on the paper-1 squeeze (2026-12-17):** `experiments/stokes/levelset_contact_squeeze.jl` runs the plate
(`simulate`) and the flat probe with its contact picked from φ at t = 0 and kept (`contact_update=false`), 5 s at TFEM's
dt: same 269 nodes, B vs A to 1e-12 in h and r(z), both 4.3e-4 (h) / 6.3e-4 (r) from TFEM at 5 s (memory.md 2026-12-17).
**Fold check = the owner's fold (2026-12-17, owner "go with a"):** the probe stops only on det J changing sign at a
quadrature point or a non-finite node; elements inverted at a node only are counted (`node_inversions`, the remesh
trigger; remeshing the forward model is a separate plan). Flat-probe ladder: step 1 fixed set = plate to 1e-12 (5 s);
step 2 paper-1 slips (`single_simulation.jl paper1_slip [T]`, dt 0.1): 20 s fixed = update = plate (no node reaches the
plate); 60 s β 500/1000: nodes join from 57/55 s, none off the set goes through the plate (the plate run's do, ≤ 0.18 mm),
node-only inversions from 42.9/41.0 s at the rim. Step 3 (observed mesh, 1e-9 mm start tolerance) and 4 (curved) next.
Probe tests 328/339 here: the 11 immersed-sphere failures are pre-existing on this machine (clean HEAD fails them too).
**Probe shapes/sizes demo (2026-12-17, for the owner's presentation):** `experiments/stokes/probe_sizes.jl` runs flat,
spheres R 50/25/12.5, ellipsoids 30x15x15, 20x20x10, 15x15x30 and an R 25 sphere 10 mm off-axis (Gmsh Tet nz 6, η = β =
100, z force −9518.61, x/y velocity 0, up to 20 s / 15 mm) and writes CSVs, ParaView series (+ `probe.pvd`, `contact.pvd`)
and `probe.gif`; `probe_render.py` (pip vtk, offscreen: needs libosmesa6) renders `paraview_view.gif`/`paraview_end.png`;
`probe_view.py` is the pvpython view. Output `resolve_data_path("experiments/sim_data/probe_sizes")` (was `/home/user/probe_size_runs/`).
All 8 run without a fold or node inversion; volume change ≤ 3.1e-4. Force control + level set checked against whole-run
FD (3 cases, ≤ 7e-7). `write_stokes_scene` wrote every velocity_i.vtu on step 1's geometry until 6dddea6.
**Probe stress test (2026-12-18):** `experiments/stokes/probe_stress.jl` (+ `probe_meshes.jl`: play-dough blobs and an
observed cylinder from analytic fields, free surface = contact pool via IEN_sides with no IEN_top; `indent_free!`
compresses columns under the probe) runs 7 meshes × 4 probes × 4 force directions (all force control) and paper 1's
slips on probe × table. 220/220 runs finish 10 s, force to 5e-12; FD ≤ 5e-7 (X). Limits: no release (low β_c sideways
on a dome drags material, volume −2.4 %), face-quantized slip on coarse Hex. Results `resolve_data_path("experiments/sim_data/probe_stress")` (was `/home/user/probe_stress/`).
Release of contact nodes: built later on `features/probe_node_release`, merged, off by default (owner, 2026-12-17: a separate branch; scenarios are designed
so it does not matter, i.e. no retraction). Raw λ_k is not a valid release test on Tet10 faces: memory.md 2026-12-17.
**Node release (2026-12-17), branch `features/probe_node_release`, merged into `features/integration`, off by default** (from `features/level_set_contact`; owner: not
the focus, scenarios are designed so it does not matter, i.e. no retraction): `simulate_probe(...; release=true,
release_tol=0.05)` (default off = bilateral, bit-identical). After each step, active nodes whose RECOVERED contact
pressure (p_h on the pool faces touching the contact, ∫p_h N_k = λ_k, λ = 0 at inactive nodes, exact face mass:
`_exact_face_mass`, `_recovered_contact_pressure`) exceeds release_tol × max|p| leave the set (lagged one step, as joins);
a released node rejoins only by entering the probe; any set change re-analyses Pardiso/UMFPACK. Raw λ_k is NOT used: on
Tet10 faces vertex λ_k are tensile under a compressive pressure (∫N_vertex = 0). release_tol 0.05 because the Tet sphere's
contact edge shows recovered tension of 1-5 % of the peak on a pure push (1e-6 releases and rejoins a node every step).
Output `released` per step; empty `nodes` allowed with release (continuation after the probe let go); force control
with no contact left throws. Not in the fits (`ProbeContact` runs bilateral). Tests "node release" 56 (probe 388, ~3.6 min).
`get_quadrature(:Tri, 6)` (Dunavant degree 4) added for the exact face mass.
Factorization every step (no lagged solves). Flat probe = `simulate` to ~1e-9 in force, velocity,
shear and mixed modes (the old solver's tolerance). Tests `test/probe_test.jl` 189 (~2.6 min; 332 with the contact update, ~2.8 min; immersed sphere, fits with a probe, UMFPACK = Pardiso, Tet P2/P1 Gmsh, convergence of C); squeeze_system 260 still
pass after `_volume_matrices!`/`_gather_all!` were factored out of `_assemble_squeeze_system!` (shared by both systems).
**Sensitivities (2026-12-16, owner: "then do the sensitivity"):** `simulate_probe(...; sensitivities=true,
frozen_geometry=false)` returns `sensitivity = (; θ, pos3D, probe_position, probe_velocity, force, moment)` over
θ = (:η, :β_c, :β_b), or (:η, :β) when `scene.β_top` is empty (columns summed, as `simulate`). Exact over the run
(src/solver/probe_sensitivity.jl): per step r = dG u_p - dM0 z by products (material + the volume/table shape kernels of
shape_sensitivity.jl, `_shape_slip!` now untyped + contact face mass and normals dn = -P H (dX - dx_p)/|∇φ|), dC u_p =
Σ g_k - Z'r without a solve, du_p = -C_ff⁻¹(dC u_p)_f, ONE solve per parameter (dz = M0⁻¹r + Z du_p). Checks: whole-run
FD ≤ 1.5e-7 (force/velocity/mixed, 3–8 steps, off-axis ellipsoid); flat probe = `simulate`'s exact gradList_3d ≤ 3e-9
in 4 modes; velocity-control homogeneity Σξ dX/dξ = 0, Σξ dF/dξ = F, Σξ dM/dξ = M to round-off. Frozen geometry is off
by 0.5–1.5 % (positions) and up to 25 % (moment) after 8 steps. Cost +20–27 % per step (ne 6: 170 → 216 ms). **Contact set is face-quantized:** `contact_faces` takes faces with ALL nodes on the probe,
so a footprint inside the top face is resolved only to whole faces and C jumps with the mesh (sphere R 50, 3 mm: contact
area 497/898/499/723/898/655 mm² for ne 4–14 vs the cap's 942). With the footprint covering the top face C converges at
order ~1.1–1.35 (rim singularity; 0.15 % at ne 6, 0.05 % at ne 16), area to 3rd order.
**Probe in the fits (2026-12-16, owner: "Both"):** `scene.probe = ProbeContact(probe; x_p, faces)` (10th field of
`SqueezeFlow`, default nothing) makes `fit_model`, `estimate_window` and `predict_window` run `simulate_probe` with its
sensitivities (3D side nodes or 2D contours, 2 or 3 parameters); `estimate_window` moves `x_p` to where the probe ended
and keeps the faces (two windows = one run to 2e-14). Set it after `def_problem` and `indent_mesh!`.
**Immersed sphere (Basset, 2026-12-16):** a slip sphere translating inside a fixed no-slip sphere (exact closed form for
any container; Basset is its large-container limit), Tet P2/P1 Gmsh shell (`test/data/probe/sphere_shell.geo`, OCC):
C/c_exact − 1 falls at order ~3.6 in the element size for ℓ_c/R = 0, 0.1, 1, ∞ (0.03 % at h 0.7 mm, R 5); no
pressure pin needed in the closed container (near-null mode; Pardiso = UMFPACK to 1e-11, same mean pressure).

## Gripper letters "X MAS" (2026-12-18) — branch `features/gripper_letters`

From `features/level_set_contact`. Owner: a two-finger gripper pinches 40 mm cubes into X, M, A, S (xy only), each pinch
chosen with the FE model, as a demo of model-based manipulation. Spec `claud_docs/specs/2026-12-18-gripper-letters-design.md`,
plan `claud_docs/plans/2026-12-18-gripper-letters.md`. Library: `RoundedBoxProbe(half, radius; yaw)` (probe.jl) and
`simulate_probes(mdl, scene, probes, x_ps; probe_velocity, table_contact=true, on_fold, stop_quality)` (N rigid probes,
velocity control; one owner per candidate, G/Z with 3N columns; N = 1 = `simulate_probe` bit-identical). With table
contact every table node with x, y free is a candidate (a finger reaches below the table and overruns inner rows).
Experiments `experiments/stokes/gripper/`: `gripper.jl` (cube from a box SDF via `field_models.jl`, `Gripper`,
`PinchAction(θ, s, d)`, `place_fingers` by bisection to first touch, `run_pinch`), `remesh.jl` (**remesh while
deforming**: on a quadrature-point fold or mean ratio < 0.15 at the contact, the run stops, the shape is re-meshed from a
narrow-band distance field of its own boundary (`body_field`, `remesh(...; conform=true)`), nodes inside a finger are
snapped onto it, the fingers re-touch, and the pinch continues; node-only inversions do not trigger), `outline.jl` (top
shadow on a 0.25 mm raster, letters as square minus polygons, IoU with ±4 mm shift; **the letter is scaled to the
shadow's area**: incompressible, pinching keeps the area, so a cube-sized letter is unreachable), `planner.jl` (greedy:
kinematic pre-score → top K = 12 on a coarse model (elem 4, Δ 1) → best executed on the plant (elem 3, Δ 0.5)),
`views.jl`, `xmas.jl` (driver), `gripper_render.py`. Output `/home/user/gripper_letters/` (README). Tests:
`test/probe_fingers_test.jl` 50, `test/gripper_letters_test.jl`. Gmsh's in-process API (no CLI in the cloud container)
gives a different field mesh on every call: tests compare shapes (IoU, volume), never node counts.
**Probe solver speed-up (2026-12-18, owner "Speed up probe solver"):** `_probe_system`'s build was dynamically
dispatched (untyped `np` from the abstract mesh field made K's type unknown): typed, position loops threaded, 8.7 →
1.9 s on 60k unknowns, the built system identical field by field. Distance checks skip nodes outside a ball round
the probe (`_far_from_probe`, rounded box and sphere only; bit-identical). `simulate_probes(...; reuse_analysis=true)`
(default false, opt-in; the gripper uses it) keeps Pardiso's symbolic analysis when nodes join, analysing K with every
candidate's multiplier row as if active (`_analysis_values`), redone on a perturbed pivot; results differ at round-off
(≤ 5e-14 mm). `analyses` in the result counts them. 8-step pinch: planner mesh 10.2 → 5.4 s, plant 28.7 → 21.7 s.
What is left per step on the plant (60k unknowns, nnz 5.2M) is Pardiso's numeric factorization, ~0.65 s on this 4-core
2.1 GHz Xeon (~53 % of a pinch): a 2 ms real-time step is not reachable with a direct solve at this size.
**Results (2026-12-18):** X 7 pinches IoU 0.596 → 0.799 (K 12, first run), M 3 → 0.824, A 9 → 0.859, S 3 → 0.800 (K 6,
one remesh per candidate, `xmas.jl out L 6 1 10`, one process per letter in parallel, ~15 min for M/S). Combined figure:
`xmas_combine.jl <out> <X> <M> <A> <S>` (reads each run's VTU series through `shadow_tris.py`). Every GIF plays once and
stops on the last frame (owner): Plots `gif(...; loop=-1)`, Pillow without `loop`; `gif_once.py` rewrites old ones.
**X-MAS v2 (2026-12-18 evening, owner "can MAS be improved? … add a -"):** `:dash` letter (40 × 16 bar);
`xmas.jl out L K remesh pinches min_gain s_step ds finger per_angle` ('-' = dash, finger box|cyl = `Gripper(thickness=10,
radius=5)`). A fine grid (s 2 mm, d 1/2/4/6) needs `per_angle` 2, else the top K are one pinch at neighbouring offsets.
Results (combined raster): dash 12 pinches 0.945, A 12 → 0.874 (was 0.859), S cylinder 12 → 0.819 (box 7 → 0.804,
old 0.800), M v2 0.804 < old 0.824 (old kept). Figure `/home/user/gripper_letters/xmas_v2/`. Motions for a robot:
`export_motions.py <letter dir>` → motions.csv (finger start/end centres, closing, 1 mm/s); committed in
`experiments/stokes/gripper/results/<letter>/` with plan.csv. Each run serializes `history.jls` before its outputs.
Overview and how to reproduce every run: `experiments/stokes/gripper/README.md`. One 3D scene of the word (owner, "connect the renderings"): `xmas_render.py <out> <letter dirs…>` puts every run side by side (placed by its final footprint, 12 mm gap), each with its own fingers, all on one clock (frame f = step f(n_L−1)/(F−1)+1); `xmas_v2/xmas_3d.{gif,png}` (+ `_small.gif`), plays once.
**Merged (2026-12-22) on `features/integration_gripper`** = `features/integration` + this branch (merge bc18127; 3 conflicts:
the one-probe `_update_contact!` keeps integration's `held`/`changed` and sets `owner[k] = 1`; probe_meshes.jl takes the
gripper side, blob helpers from field_models.jl, `blob_stokes(...; mesh_kw...)`; memory.md both). Plan and handoff
`claud_docs/plans/2026-12-19-gripper-into-integration.md`. Gripper output now `resolve_data_path("experiments/sim_data/gripper_letters")`.
**The cloud container restarts when the session sits idle: background runs die** (14:43, and likely 13:21): keep the
session busy while long runs go. Julia's log file stays empty until the process exits (buffered).

## Two documentation layers (user, 2026-10-14)

- **Global, conceptual view:** `../claude_docs/` (i.e. `smear-modules/claude_docs/`, spelled
  `claude_docs`), shared by all modules and by the claude.ai Project — ONE file, `handoff.md`
  (merged 2026-10-14): status at a glance, reference sections §0–§8 (working rules, project
  context, Paper 2 perception concept and state), session log §9 (newest entry at the top).
  Concepts, decisions, outcomes and their implications for the papers only —
  no commit hashes, CI runs or code-level detail. Its writing rules: no fabrication, label
  claims sourced/inferred/speculative, US English, SI units.
- **Local, implementation view:** this `claud_docs/` (CLAUDE.md, memory.md, plans).
- At the end of each session update both: the details here, the concepts there.

## Forward Stokes back on `features/volume_update` (2026-11-05, owner) — read this first

Owner, 2026-11-05: add the Stokes model to `features/volume_update` and do ALL development there
(`features/observed_forward` was a detour; its code is now here, and its worktree and local branch were deleted 2026-11-05 on the owner's "merge … developments should be done in volume update"; its only unique commit was e957614 `forward_observed.jl`, superseded by single_simulation.jl `observed`). Scope chosen: forward Stokes only
(no optimization, cost functions, window estimation, replicate stats), one commit per area: d8a13e8
PostProcess (trimmed), f18d28f solver, da16f87 write_sim_data/io, 9567d33 single_simulation.jl; then
104badf observed cylinder, 69bd3f0 tet 3D GIF, 60f33d4 single_simulation observed case. So the
"Stokes deleted" statements below are history for this branch; sections on the Stokes line apply again
for the forward parts. Differences from `features/realtime_solver`:
- `StokesBasisCache(mdl)` (stokes_solver.jl) wraps three one-mesh `BasisFunctionCache(mesh)`s into the
  old `bf_volume`/`bf_surface` 7-tuples; meshes must share an element shape (quadrature depends on it only).
- Helpers shared by `ElasticSystem` and `SqueezeSystem` live once, in elastic_system.jl (`_gather_lists`
  = squeeze's superset with `src_of`, `_nz_index`, `_inverse_jacobian`, `_slip_faces!`, `_extrapolate!`,
  `_push_history!`): duplicate method definitions break precompilation.
- `_solve_pair!` is back in sparse_lu.jl as two solves in a row (UMFPACK no longer pairs on a `copy(F)`).
- PostProcess.jl keeps only the contour projection chain, `fit_curve`, `get_height`, `project_to_camera_frame`,
  `_rotate_round_z` and the matrix `_set_cam_frame` (the vector one stays in plotting.jl); deps ConvexHulls2d,
  DataInterpolations back. run_example.jl keeps `simulate_single_tstep_stokes`, `stokes_single_step_force`,
  `write_sim_data`; io.jl `write_stokes_scene` + `_extract_p_from_u_nodes`.
- `geometries.jl` is included after `io/perception_link.jl` (`ObservedCylinder` holds a `PerceptionGrid`).
- `_animate_3d` on tet meshes writes `3D_grid.gif` (every node and element edge through the P2 mid-nodes,
  as paper 1's hex GIFs) and `3D_surface.gif` (faces of one tet only); edges are one NaN-separated series.
- Copied files keep realtime's long lines (not wrapped to 110, to keep them diffable against realtime).
Tests: `Pkg.test()` 4136/4136 (~1.5 min; stokes 3770, squeeze_system 75 as on realtime).
Run the observed squeeze: `julia -O3 --threads=auto --project experiments/stokes/single_simulation.jl
observed <field.h5> <elem_size mm> <sim data dir>` → `SMEAR-Data/sim_experiments/single_simulation/
FEM/Stokes/force/bulk_viscosity/observed_<file>_e<elem>/` (3D_grid.gif etc.; the 2D GIF of 536 frames is ~100 MB).
Observed mesh on the paper-1 convergence case (owner: "use the same one to verify the new mesh"):
`experiments/mesh_init/observed_convergence.jl <field.h5> [elem sizes]` (owner: it stays in mesh_init, not
single_simulation.jl). Needs `SMEAR_DATA_DIR=/home/soshala/SMEAR-PhD/SMEAR-DataFiles/Data` (no config.toml
exists, so smearFEM otherwise falls back to ~/SMEAR-Data). The TFEM reference and the full Appendix E data
come from `/media/soshala/Shared Vol/SMEAR-PhD/SMEAR-DataFiles/published_4TU_2026-10-16/SMEAR_appendices.zip`.
Volume (2026-11-08): `simulate` returns an 8th output `volume` (`mesh_volume`, Σ w|det J| over mesh_x, before
step 1 and after each step); `write_sim_data` writes `data/volume.csv`. The straight observed mesh is
−1.4 … −0.4 % short of πr²h (faceted P2 boundary); `curved_boundary=true` ([not decided], default off;
`_curve_boundary!` in mesh_observed.jl, both observed meshers) puts boundary mid-nodes on the
marching-cubes surface: −0.28 … −0.13 %. Volume plots: observed_convergence.jl `plot_volumes()`.
`--curved` runs the series into `*_observed_curved`. Details: memory.md 2026-11-08 (later).
Mesh quality (2026-11-09): `mesh_quality` (mean ratio + scaled Jacobian per element, stokes_solver.jl); `simulate`
returns a 9th output `quality` (worst/median per instant) and `write_sim_data` writes data/quality.csv. The radius
error of forward_convergence.jl is the relative RMSE (owner, 2026-11-09), and the sweep takes `element_shape`.
Optimization back (owner, 2026-11-12; c24b2b9): `src/optimization/` (cost_functions, smearOptimize = `fit_model`,
window_estimation) and test/{cost_functions,stokes_optimization,tikhonov}_test.jl copied unchanged from realtime
d19ff68, included after run_example.jl, exports as on realtime; the "Optimization" section below applies here again.
Not brought back: replicate statistics (analysis/experiment_tree.jl, statistical_analysis.jl), experiments/paper_1
(pipeline/metrics/figures, the scripts that call `fit_model`/`estimate_window`), PostProcess's noise/outlier helpers.
`Pkg.test()` 98093: all pass except Aqua stale deps (CurveFit/Dierckx, pre-existing).
2D and 3D (2026-11-12, b254f7c, bb960eb, 83e8b1b): frames are 2 × n contours, 3 × n points, or objects with `points`
and `normals` (`(; points, normals)`, a `PerceptionStep`). `fit_model` takes the 3D path when the observations are
3D: side-surface nodes (`mesh_u.side_nodes`) with outward normals from ∂V/∂x (`_side_normals`, volume elements
only, any mesh type; on branch `occlusion-fill` since 3a8706a from the boundary faces instead), no camera. Divisors unchanged, so a 2D contour at z = 0 costs the same in 3D. SignedDistanceCost
removed (owner: never used). **Paper-2 estimation cost = `GatedClosestPointCost(; patch, max_angle_deg)`** (handoff
§2.6): closest observed point inside a CUBE patch (`patch`, edge) or a BALL (`radius`) centred on the node, exactly
one (owner: try a 5×5×5 mm patch and a 5 mm radius; the handoff had radius L; radius added the same day), kept only if normals agree within max_angle_deg (owner's start: 5 mm, 5°; tune by trial and error,
both required); NaN observed normals never kept; unpaired nodes excluded (occlusions); paper-1 normalization over
kept pairs; frame with no pair skipped + @warn; `@info` kept-pair count per GN iteration. Pairs re-made at every
evaluation (owner accepted the risk that a trial step lowers the cost by losing pairs). Side nodes only for now
(owner: widen to the top surface with the indentation model). Rejected the same day: `FieldCost` (residual = φ_s at
the node): NaN in φ_s means "no information" under probe occlusion and deep inside, not "far" (owner).

## Branch `features/linear_elasticity` (2026-10-15) — read this first when on it

This `claud_docs/` is untracked and shared by every branch in the working copy. On
`features/linear_elasticity` the **Stokes model and all optimization code are deleted** (user
decision): no `Stokes`, `SqueezeFlow`, `def_problem`, `fit_model`, cost functions, replicate
statistics, geometry wrapper types, or their tests/experiments. Most sections below describe the
Stokes line (`main`/`features/realtime_solver`) and do NOT apply there. What does:
meshes, `fem.jl`, io, config, `sparse_lu.jl`, the Gmsh gotchas, units, simplex weights. (PostProcess.jl
is gone from `features/volume_update` since 2026-11-04; see the cleanup section below.)

On that branch: `LinearElasticity(; mesh, λ, μ)` (kPa), `lame_parameters(E, ν)`;
`simulate(mdl, cParam; control="force"|"displacement", β, sensitivities=false)` (squeeze between
rigid plates, per-step load increments, updated Lagrangian) and `volume_update!(mdl, nodes,
normals, d; β_table=0)` (paper-2 volume update). Core: `src/solver/elastic_system.jl`
(`ElasticSystem`, fixed pattern + reused factorization). `BasisFunctionCache(mesh)` takes ONE mesh
there. Plate/table nodes come from `IEN_top`/`IEN_bottom` — the meshes' `top_nodes`/`bottom_nodes`
omit the nodes on the side. Tests: `test/linear_elasticity_test.jl` (also the Tet quadrature-weight
guard); `Pkg.test()` 225 checks, ~1 min. Benchmark: `experiments/elasticity/benchmark.jl`
(Hex Q2 paper-1 mesh, Pardiso: 7 ms/step, 15 ms with sensitivities; volume update ~20 ms. UMFPACK,
i.e. every Mac: same per step without sensitivities, but first step and volume update ~150 ms).
Neither sparse solver refuses a singular K — `_singular` (sparse_lu.jl) makes both warn. Full
history and measurements: `memory.md`, the 2026-10-15 entries.
Committed 2026-10-15 as `cc86cbf`, on top of `d19ff68` (the ArUco-script removal it shares with
`features/realtime_solver`, so it is that branch plus one commit). Pushed 2026-10-15 (tracks
origin). CI only via `gh workflow run CI.yml --ref features/linear_elasticity`; first run
38772998784 green (225/225 on Julia 1.11, ubuntu/macOS/windows; docs + doctests). `experiments/` holds only
`elasticity/benchmark.jl`: `aruco_accuracy.jl` (user: not needed on any branch; deferred #10),
`plot_style.jl` and `ParallelExecution.jl` (no users left here; user said remove) are deleted.

## Perception link (2026-10-23) — `src/io/perception_link.jl`

Two-process link to smearPerception (Python). User decisions 2026-10-23: offline and live both; live
over a Unix-domain socket (a shared-memory ring was built first and replaced the same day after the
review measured the socket faster and simpler); one record per FE step, keyed by the global step
index n (not the paper's within-window j; windows, fixed or sliding, are maps from n on this side).
- Offline: `read_perception_steps(h5)` → `(; grid, steps, t0_ns, dt_ns)` from `reconstruct_bag.py
  --save-field` output. Files written before the record change have no `n`: clear error, rerun.
- Live: `open_perception_link(path="/tmp/smear_perception.sock"; timeout=Inf)` + `next_step!(link)`;
  perception publishes with `fe_link.StepPublisher` / `reconstruct_bag.py --link [path]`.
  `PerceptionLink(io)` reads any IO carrying the same bytes (the test feeds a recorded stream).
- Record (`PerceptionStep`): `n`, `t_ns` (= t0 + n·Δt), `n_views`, `phi`, `count`, `points`, `normals`,
  `contact` (Int8: 1 = |F| > perception's threshold, 0 = below, −1 = unknown: no threshold or no
  F/T sample), `wrench` (F/T sensor frame, raw, every step), `probe_pose` (4×4 probe → world). User
  decisions: contact by force threshold (value not decided), wrench sent in and out of contact,
  pose every step. Wrench/pose are NaN where the recording has none (no OptiTrack yet).
- Units: the wire is SI, C order; this side converts once to FE units — lengths mm, forces
  kg·mm/s² (×1e3), torques kg·mm²/s² (×1e6). Fields are permuted back on read (user, 2026-10-28):
  φ and count are (nx, ny, nz), voxel (i,j,k) 0-based at `phi[i+1, j+1, k+1]`, same as Python;
  `next_step!` reads the wire bytes into `link.phi`/`link.count` and `permutedims!` into the step
  (no per-step allocation). Points arrive (3, P); `probe_pose` is transposed back.
  Message layout: docstring of smearPerception `src/smear_perception/fe_link.py` (the spec; keep the
  two files in step).
- `next_step!` returns the link's OWN reused buffer (deepcopy to keep); ~2–3 KB allocated per step.
  Reason: allocating ~5 MB per read caused full GCs of ~240 ms every ~8 steps (measured).
- Ends: `nothing` after perception's END message (complete run); `EOFError` when perception died.
  Any start order: `open_perception_link` retries until perception listens, perception's first
  step waits for the FE; perception blocks while the FE is behind, so no step is lost.
- `sample_field(phi, grid, pts_mm)`: trilinear by Interpolations.jl (`interpolate!` = no copy,
  `extrapolate(..., NaN)`), same rule as perception's SciPy `voxels.sample_field` (FE samples φ_s at
  its nodes; the field crosses every step anyway and it avoids a round trip). Interpolations names
  are imported explicitly: Distributions also exports `scale`. User guideline (2026-10-28): use
  off-the-shelf libraries wherever one fits.
- Crossings can carry NaN normals (undefined gradient; 9 per step on Carreau/5 steps 0–1).
- Test: `test/perception_link_test.jl` on a fixture written by perception's own writer, publisher and
  sampler (`test/data/perception_link/make_fixture.py` → steps.h5, stream.bin, expected.h5; grid
  5×7×9 so an axis swap fails; wrench/pose values make a missing conversion or transpose fail).
  Socket testset Unix only. `test/perception_link_test.jl` is NOT in `runtests.jl` (never was, on any
  branch; reviewer, 2026-11-01): `Pkg.test()` does not run it, run it directly (50 checks).

## Volume fill for occlusions (2026-12-01) — branch `occlusion-fill`, merged into `features/integration` (2026-12-18)

The volume update in the owner's four steps (spec `claud_docs/specs/2026-12-01-occlusion-fill-design.md`, approved):
`volume_update!(mdl, field; gate, match, nodes, probe, contact, partial_patch=10.0, interior=:elastic,
quality_threshold=0.1, remesh_rounds=20, edges=:matched, stick=nothing)` in `src/optimization/volume_fill.jl`
(signature as of 2026-12-09; the `cap`, `guard`, `guard_rounds`, `quality_floor` and `edges=:straight` of the older
paragraphs below are gone). Revised the same day after the owner's review of the illustration: each candidate
free-surface node gets a visibility v from a search ALONG ITS NORMAL (`_corridor_visibility`: corridor x ± t n̂,
|t| ≤ `cap`, one voxel wide; the nearest same-facing crossing decides: gate passes → 1, fails → 0.5; no crossing but
surface in a 10 mm cube → 0.5; else 0). The probe is used ONLY while `contact` (step 1 and push-out): nodes inside
it → v = 1 onto it, the rest the old patch test (owner: leave as is, see how it tests). Then the displacement is
diffused into the in-between nodes, nodes pushed out of the probe (contact only), and the interior moved by the
quasi-elastic solve (default since 950ed3d; owner: the Poisson math is not worked out, "a later step"; `:poisson`
stays as an option, [not decided]). `_grow!` is gone.
The old 4-argument `volume_update!` and the estimation cost are unchanged. Worktree `.worktrees/occlusion-fill`;
details, numbers and gotchas: memory.md 2026-12-01. Contact flag from the overlap for the indentor render:
smearPerception branch `indentor-gt` (dough − indentor is NOT a ground truth, owner; behaviour only).
Node normals (3a8706a, owner's method): `src/optimization/node_normals.jl`, its own file as part of the node-to-surface
matching; each node's normal is the sum of the unit corner cross products of the boundary faces around it (faces that
only one element has; each oriented away from its element's centre; equal weights), replacing ∂V/∂x, which vanishes at
P2 corner nodes on flat faces. On the indentor render (`experiments/occlusion_fill/render_fill.jl`) with SAM 3's masks,
runs A and B go through all 121 steps on the 3322-node mesh. But another Gmsh mesh of the same field (scratch folder)
folds a surface sliver at step 29 (nothing in the fill guards against it), and after each press A and B no longer agree
(memory.md 2026-12-02 later). Cause of the folds (2026-12-02 evening): the fill matches P2 mid-nodes on their own and
bends edges; every fold seen was an edge cap (4 corners, 2 faces on the surface) folded by a mid-node. Proposed, not
built: corners only + mid-nodes at edge midpoints, a quality-floor guard, the thin-sheet filter, conform on by default,
a Gmsh time limit (memory.md 2026-12-02 evening; plan page v7). All await the owner.
**Guard and `edges=:straight` REMOVED (2026-12-09, owner; occlusion-fill, not pushed):** the guard halved or undid
SURFACE moves to save an element (and its mid-node repair had a bug, Level-2 review finding B). Now a monitor
(`src/optimization/interior_remesh.jl`) checks every element after the step (mean ratio at the 14 points; bad = inside
out, or below `quality_threshold` (0.1, [not decided]) and below its value before the step) and, when one is bad,
rearranges the INTERIOR nodes: option A, same elements and node count, smart Laplacian smoothing of the interior corners
of the bad elements, interior mid-nodes of the moved edges on their chords; every surface node (corners and mid-nodes of
the boundary faces, table included) keeps the fill's value bit for bit. A surface-made fold is reported
(`remesh.unresolved`, warning), not hidden. Option B (re-tetrahedralise the interior with Gmsh) is NOT built: only if A
cannot reach the threshold on the real runs. Returns `quality = (; worst, bad, tripped)`, `remesh = (; rounds, moved,
unresolved, worst)` (nothing unless tripped); `quality_threshold=nothing` turns it off (needed on non-Tet10 meshes).
`edges` is `:matched` or `:curved` (`:curved` still moves a straight-sided copy first, internally). The run tables have
monitor_*/remesh_* columns instead of guard_*; the cell field is still named `guard` in the series (0 fine, 1 bad after
the step, 2 unresolved after the remesh).
**Guard built (2026-12-03, REMOVED 2026-12-09 — history, owner's go; branch `occlusion-fill`, not pushed or merged):** `volume_update!(mdl, field;
guard=true, quality_floor=0.1, guard_rounds=8)` (Tet10 only; bad = inside out at the 14 points, or below the floor and
worse than before; straighten mid-nodes, halve, undo; returns `guard` stats), render_fill.jl with conform at step 0,
ParaView series (`fill_view.py`), `stl_fill.jl` (the owner's STL test). Mask erosion 0-2 px does not clear the thin
sheets for conform: P3 (3x3x3 opening + give-back in `_close_field`) awaits the owner, runs A/B wait on it. Guard
finding B (a straightened mid-node uses its corners' full moves) not fixed. memory.md 2026-12-03.
`stl_fill.jl --press-frames=N --mesh=DIR --no-still` (f70397e): N frames in and N out (default 10); `--mesh` reads a
conform mesh saved by an earlier run (`read_saved_mesh(dir, phi, grid; elem_size, conform=true)`, in render_fill.jl
since 58f1e7f: DIR/observed.msh + `_conform_to_observations!` again, a copy of `mesh_from_field`'s tail: keep in
step) so remade runs use the same mesh despite Gmsh's folder dependence. Owner's press in 4 frames (to present) and 1
frame (worst case): SSD `stl_dough_24112026/press_4/`, `press_1/`. `render_fill.jl` takes `--mesh=DIR`,
`--no-conform` (plain step-0 mesh, made or read) and `--edges=E` (58f1e7f); the render with each mode on the plain
mesh: SSD `carreau5_rigid_top_py_my/edges_plain_20261203/`, no fold (memory.md 2026-12-03, before midnight).
**`edges` (2026-12-03, owner's go; occlusion-fill cacc4f9, 4bf9e27, fdc45e6, 52a893d, not pushed, default `:matched`):**
`volume_update!(...; edges=:matched | :straight | :curved, curve_floor=0.1)` replaces `straight_edges` (5d317d2,
7781a49). `:straight`: surface corners matched, every mid-node on its chord (surface ones in steps 1-3 and the guard,
inside ones after every solve); it moves the mesh's straight-sided copy. `:curved` (`src/optimization/curved_edges.jl`):
`:straight`, then the surface mid-nodes onto the observed surface (mean corner normal, the gate, reach L/2); an
unmatched one keeps its offset from the chord in the mesh as it came (owner's D1 b); the inside ones follow by
back-substitution on step 1's factorization, every corner's offset then set back to 0 (owner's D2 b: leaving them
straight lost up to 0.49 mm on the 15 mm press); then the exact Bézier check of det J limits the curving (floor 0.1
[not decided]). STL runs (edges_20261203c): no fold, end fit 0.010 mm median, 111-126 ms a frame (`:straight` 74-81).
The 0.27 mm left at frame 1 is inside mid-nodes bending once (the step-0 mesh's inside edges are straight): left as
it is (owner's "approved both", 2026-12-03, read as option (a); memory.md 2026-12-03 night, last). D1(b) and D2(b) each
have a test since 6838dbe; the D1 fixture is the only `:curved` test mesh with pre-curved mid-nodes (on the arc at
their corners' mean radius: the rims are bevelled, so the true r 25 makes the limiter act). Every other fixture is
straight-edged, where kept offset == chord. `stl_fill.jl --trajectory=CSV` (f3e1f7a) moves the sphere through smear-rendering's indentor_trajectory.csv (`make_indentor_run.py --dough <stl> --trajectory-only`); overlap from the field at the centre, else the nearest crossing (centres can be off the STL field's 5 mm margin). The 15 mm render path (SSD `trajectory_d15_20261203/`): :curved/:straight no fold, :matched folds from frame 17; with contact the dent stays after each retract (4.74 mm, :curved), v = 0.5 nodes do not move back (memory.md 2026-12-03, after 23:20). ParaView views of a run: `fill_view.py` under pvbatch; in Claude's sandbox
run pvbatch unsandboxed with `--force-offscreen-rendering` (no X there).
**Sticking rule (2026-12-04, owner's go; occlusion-fill 51af5b8, 52ff0ca, not pushed):** "the dough sticks to the
sphere until it returns to the original state". `volume_update!(...; stick=StickState(; touch=0.25))`, one state per
run (`src/optimization/sticking.jl`): x0 = every node at the first contact step; held = candidates inside the probe or
within `touch` at the end of a contact step (corners only under :straight/:curved); a held node no camera matches and
not inside the probe moves toward x0 along the segment as far as the probe allows (fixed, v = 1, in place of the probe
match; camera > rule > probe); back at x0 it stays pinned until the contact is over (flag off and every held node home,
1e-6 mm), then x0 is emptied. Drivers `--stick` (render_fill.jl, stl_fill.jl; columns held/released/stick_moved_max,
point field `held`); fill_view.py `--range LO HI`, `--sphere X Y Z R`. Render (5 mm contacts): after each side contact
0-4 nodes stay > 0.5 mm off (27-43 without), no fold. STL path at 15 mm: dent gone after every retract where the run
gets there, but :straight folds at step 28 and :curved at 180 (owner's decision pending; :curved's touched mid-nodes
keep up to 0.91 mm, decision pending too). memory.md 2026-12-04; page #stick.
**The cost uses the fill's matching (2026-12-07, owner; occlusion-fill 5162e43, not pushed):** `NormalSearchCost(;
reach, max_angle_deg, width)` pairs each node by `_match_along_normal` (node_surface_matching.jl), the fill's search
along the node normal; residual/Jacobian as `GatedClosestPointCost`. `volume_update!` takes the same object (`match`,
required; `cap` is gone); `gate` is now only the probe's patch test. Fill bit-identical (18-case A/B). On the 3D fit on
φ_s fields it fails the same 4 checks as the gated cost (η ~83, β ~6300 vs 100/100; memory.md 2026-12-07 in the
occlusion-fill worktree).
**Mesh quality is measured by the Jacobian only (owner, 2026-12-10):** shape = the signed mean ratio 3 det(J)^(2/3) / ‖J‖²_F
(on the corner tet for flips and corner moves, at the 14 points / quadrature points for the monitor), validity of curved Tet10 =
det J (exact Bézier bound). No height or edge-length ratios as quality measures in src/ or in the run diagnostics.
**Sliver flips (2026-12-10, owner's 3a; occlusion-fill 9d5b4b7..2e90690, not pushed):** `improve_slivers!(mdl; threshold=0.2)`
(`src/optimization/sliver_flips.jl`), called after `volume_update!`: local 2-3 / 3-2 / edge-removal flips of interior faces and
edges; boundary nodes and 6-node faces never change;
observed Tet10 only. Since rev 5 (2e90690) the trigger is every element whose corner mean ratio (`_corner_quality`) < threshold.
**Interior connectivity and the node set may change during a run (owner):** after a flip use the returned
`node_map` / `added` / `elem_map` for every per-node or per-element array; solver caches keyed by the mesh are dropped; a Stokes
solve on a flipped mesh throws (`_TOPOLOGY_CHANGED`; the Stokes remap is not built). On the 15 mm STL path (rev 5): steps with an inverted element 126 -> 5; memory.md 2026-12-10 (late).
**Series files are numbered from 1: step n is `fill_{n+1}.vtu`** (write_scene; `fill.pvd` maps them). Scripts that read
the .vtu files directly must add 1; fill_view.py is safe (it picks steps by the series' time).
**The volume update does not conserve volume (owner, 2026-12-03): the material is assumed compressible.** A volume
change in the fill is no loss or cost in itself; judge the fill by its fit to the observed surface and by steps no
press caused. `volume_pct` in the run tables is a shape check only.
**The Stokes model needs P2/P1 elements, else unstable (owner, 2026-12-03):** every fill option must keep Tet10.
`:straight` and `:curved` do (10 nodes; the velocity still quadratic); Gmsh's observed meshes are straight-edged
Tet10 by default (`Mesh.SecondOrderLinear = 1`).

## Initial mesh from φ_s (2026-10-31) — `src/fem/meshes/mesh_observed.jl`

Paper-2 FE mesh at t = 0 from perception's fused field (owner-approved spec:
`claud_docs/specs/2026-10-30-mesh-from-field-design.md`; plan `claud_docs/plans/2026-10-31-mesh-from-field.md`).
`mesh_from_field(phi, grid; table_z=0.0, elem_size, basis_order=2, out_dir=mktempdir())` (or
`(step::PerceptionStep, grid; ...)`) → `MeshgridObserved` (Tet, P1/P2; `IEN_bottom` = faces on the table,
`IEN_free`, `bottom_nodes`, `free_nodes`), usable by `volume_update!`. `table_z` is 0 on the rig; synthetic
bags put the specimen on the plate top (Carreau/5: 4.685 mm, perception's `table_z` attribute).
- Pipeline: `_close_field` pads φ_s with NaN, seals z ≤ table_z with the plane distance, labels the unobserved
  regions (ImageMorphology): touching the border = outside (+Δ), enclosed = inside (deeper than perception's
  distance cap); `max` with the plane puts the cap exactly on the table; keeps the largest piece of material
  (warns "spurious"); fills outside pockets enclosed by material in 3D as inside (noise; warns); errors
  "not closed" when a horizontal slice has a ring around unobserved voxels filled as outside (a leaked
  interior: an unobserved patch of the surface, or a specimen taller than the grid); rings of observed voxels
  are noise dimples and pass (2026-11-01, review: the spec's plain ring rule refused fields with σ = 0.1Δ
  noise); warns at the grid boundary; keeps |φ| ≥ 1e-3·Δ (−0.0 → +, as in the labelling). `_field_surface`: marching cubes
  (MarchingCubes.jl), vertices within 1e-2·Δ of the table snapped onto it, cap = triangles with all three
  vertices on it. `_write_surface_msh`: MSH 2.2 with shared nodes (entity 1 cap, 2 free). Gmsh
  (`mesh_files/templates/observed_tet.geo`): `CreateTopology`/`CreateGeometry`, one volume, physical groups
  Bottom/Free/Volume, `Mesh.SecondOrderLinear = 1`.
- Prototype findings, each built in: NaN padding until after labelling (Δ padding made everything inside);
  Gmsh's `ClassifySurfaces` merges the cap into the side, so the cap is classified here; two STL solids break
  the topology, hence MSH with shared nodes; curved P2 mid-nodes on the reparametrized surface fold tets, hence
  straight edges; the API's `removeEntities` crashed Gmsh (avoided).
- **Gmsh ran out of memory on degenerate triangles (2026-11-01):** values of φ within float noise of 0 (1e-14 mm
  in a synthetic reconstruction; only exact zeros were nudged then) gave marching-cubes needles of quality
  6e-15; Gmsh's parametrization went NaN and allocated ~38 GB until the OOM killer, which took VS Code down
  twice. Hence |φ| ≥ 1e-3·Δ (worst quality now ~2e-3; Gmsh may still warn "Poor input mesh quality" at ~4e-4,
  harmless; noisy fields reach ~2e-5 and mesh fine). Since then `_run_gmsh` runs the CLI under
  `prlimit --as=<half the RAM>` on Linux, and a failed CLI run is an error: no in-process retry (it was
  uncapped, and a 2-surface input that the CLI rejects reached it). The API runs only when no CLI is on PATH,
  and has no cap. Run meshing experiments under a capped scope:
  `systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 julia ...`.
- Accuracy (analytic TSDF cylinder, Δ 1 mm, elem 3 mm, Tet2, against an Open3D r 25 GT): boundary nodes
  within 0.32 mm of the GT; GT within 0.48 mm of the mesh except at the two sharp rims (up to 1.24 mm:
  marching cubes bevels edges, the cap is ~1 voxel smaller in radius); volume −0.51 %. 26 k nodes, 23 s.
- GT comparison: `experiments/mesh_init/gt_comparison.jl <recon.h5> <out_dir> [elem_size]` writes the
  boundary OBJ; smearPerception's `tools/analysis/compare_mesh_gt.py <obj> <sim dir> --step N` scores it.
  Carreau/5 step 0 first run 2026-11-05 (lab PC; memory.md): fails "not closed" with perception's
  `--table-cut 2` (the wall's lowest 2 mm unobserved, the interior leaks out); without the cut 29 k nodes,
  19 k Tet2, boundary->GT p95 0.06 mm, volume −0.33 %, ~5 s warm (Gmsh ~4.5 s). ParaView export:
  smearPerception `output/mesh_init/mesh_to_vtu.jl` (smearFEM's Tet2 node order = VTK Lagrange tet).
- **Sharp edges (2026-11-19, [not decided], off):** `mesh_from_field(...; feature_angle=60)` splits the free surface at
  sharp edges (`_sharp_edge_patches`: spread of triangle normals within 3Δ > feature_angle/4) into surface entities 2, 3, …,
  so Gmsh puts nodes on the edges; template param `n_free`. Carreau/5 Δ 0.5, 3 mm: rim bevel 0.59 → 0.16 mm median with
  `uniform_size=true` (+2 % nodes; default sizing +10–38 %). Worst tet 0.25 → 0.03. Details: memory.md 2026-11-19.
- **Conform to the observations (2026-11-19, [not decided], off):** `conform=true` (both observed meshers,
  `ObservedCylinder`'s 7th field, driver arg `conform` → folder `_conform`) puts every boundary node on the zero crossings
  (`_conform_to_observations!`: face / edge / corner nodes by dual contouring along 1 / 2 / 3 directions; table and plate
  nodes in their plane; inverting moves halved, then undone). Sets `feature_angle=60` and `uniform_size=true` (default
  sizing's small bevel elements fold). Carreau/5 Δ 0.5, 6.667 mm: rim gap 0.61 → 0.06 mm median, rim angle 81° → 91°, no
  fold > 60° and no node through a plate over the squeeze, 11.4 ms/step median; h(t) end error +0.47 mm (2.4 %, as the
  exact cylinder; bevelled +0.16). Plate/table node sets come from the face connectivity: Gmsh's rim point nodes are in no
  surface group (they were the owner's "kink"). Details: memory.md 2026-11-19 (later).
- **surface.msh carries physical tag 0 (2026-11-20, uncommitted):** with the entity as physical tag, Gmsh's imported groups
  merged with the templates' named ones (Patch i = two surfaces; under a plate with ≥ 2 lateral patches, a side face in Top).
  Keep it 0. The fix changed the meshes (Carreau/5 2884 nodes, was 2785–2900 by folder) and ended their folder dependence.
- **Plate (2026-11-20, owner):** `observed_cylinder_meshes` raises `ArgumentError` when > 1 % of the material stands above
  the plate (the median column top) instead of cutting it off: domes, frustums, L-blocks, blobs need a free-top mesher.
- **Free-space counts (2026-11-20, owner):** `PerceptionStep.free` (file `free`, `nothing` on the live link) reaches
  `_close_field`: unobserved voxels a camera saw as empty are outside, so a cavity the cameras looked into closes; an
  unobserved region next to seen-empty space raises "not closed".
- **Camera test (2026-11-20, `SMEAR-DataFiles/camera_test_static`):** L-block, frustum, blob rendered with the v6 rig, fused,
  meshed. Perception's 100 px mask OPEN erases features < ~16 mm (the L-block's step, the blob's dome), so only the frustum
  meshes at default settings; with 30 px or raw masks all three do, no inversions; conform: rims and smooth surfaces to
  p95 ≤ 0.11 mm, volume −0.65…+0.36 %, but the L-block's vertical edges stay 0.3–1.3 mm off (open: tilted crossing normals
  near silhouette edges, inferred). Details: memory.md 2026-11-20.
- **A conform run's `observed.msh` is the mesh before conform:** `_conform_to_observations!` moves the nodes after Gmsh
  writes the file. View or export the returned mesh, not the file (2026-11-20).
- **Judge element sizes in ParaView with Crinkle clip:** a plain Clip/Slice cuts each Tet10 into linear sub-tets first
  (~5 polygons per tet, half < 1 mm² on the blob), which looks like small elements that are not there (2026-11-20).
- **`lattice` (2026-11-20, [not decided], off by default):** `mesh_from_field` embeds a BCC lattice (mean tet edge
  elem_size) at least elem_size / 2 inside the surface. It goes in `lattice.geo`, which observed_tet.geo includes and is
  empty when off. 91–100 % of the interior tets come out identical on the camera-test shapes; the rest are at the
  lattice's border. General mesher only: the owner wants no shape-specific templates. The plate/indenter, and with it
  retiring observed_cylinder_tet.geo, is the next step. Details: memory.md 2026-11-20 (later).
- **Conform fails on fields with thin sheets** (2026-12-02): sheets 1–2 voxels thick (SAM 3's mask fringe) give the
  sharp-edge patches handles and Gmsh's surface meshing is unstable (same input: 28 to 1.5 M invalid elements by folder
  and environment; one run 323 s on the surfaces, then hung). A 3×3×3
  opening with give-back removes them and nothing on clean shapes (proposed for `_close_field`, not built). The system
  Gmsh 4.12.1 has no Netgen optimiser (`Mesh.OptimizeNetgen = 1` errors, no mesh).
- **Gmsh's mesh can depend on the folder path** (2026-11-20; on the indentor render the thin sheets did it: without them
  the same mesh came out in three folders, 2026-12-02; but the clean STL field's conform mesh has 4799 nodes in
  stl_fill's three folders and 4649 in a temp folder, 2026-12-03, so not only the sheets). The conformed L-block's observed.msh differs between its
  data folder and any scratch folder (same .geo, same surface.msh bytes). Compare remade meshes with saved ones in the same
  folder, or compare against a run of the old template in the same folder.
- Tests: `test/mesh_observed_test.jl` (43, incl. noisy fields; 104 on 2026-11-19 with sharp edges and conform; 121 on
  2026-11-20 with the group, plate and free-count tests; 134 later that day with the lattice tests) + the
  Gmsh-cap testset in `test/mesh_templates_test.jl`; `Pkg.test()` 274/274 (2026-11-01; 2026-11-19: 98 220 pass + the 5
  known failures, Aqua stale deps and fit_model_3d on φ_s fields; 2026-11-20 with the lattice: 98 250 + the same 5). Not yet run on CI (branch not pushed);
  there every observed-mesh test goes through gmsh_jll 4.15 in-process: `gh workflow run CI.yml --ref
  features/volume_update` after the push.
- Known, deferred (final review 2026-11-01): a specimen wider than the grid by more than the depth cap meshes
  hollow with only the "cut flat" warning; a too-short grid errors "not closed" before the boundary warning;
  `table_z` within ~0.005Δ below a voxel plane lets the snap mark upward rim triangles as cap; the rim's Gmsh
  point node is in neither `bottom_nodes` nor `free_nodes`; the cap at half the RAM may still swap a busy desktop.

## Cleanup of `features/volume_update` (2026-11-04) — what moved

Owner-approved pass (archive dead code, fix stale docs, remove duplication, readability). Details and
findings: `memory.md`, 2026-11-04. Results bit-identical before/after (meshes of every generator, simulate,
volume_update!).
- **Archived** on the local branch `archive/dead_code` (= e01e4c0, plus `ARCHIVE.md` listing what went, not
  pushed): `src/fem/PostProcess.jl`, `src/fem/types.jl` (`Conditions`, `EnvConditions`), `Model{T}`,
  brute-force `hausdorff_distance`/`chamfer_distance`, the `_set_cam_frame` matrix method, and the deps
  ConvexHulls2d, DataInterpolations, ElasticArrays (Aqua's stale-deps check fails on an unloaded dep).
  `git checkout archive/dead_code -- <path>` restores a file.
- **Moved:** `rearrange` → `src/io/io.jl` (still exported); `_set_cam_frame` (vector method) →
  `src/io/plotting.jl`. docs/src/api.md has no PostProcess section any more.
- **New helpers** (`src/fem/meshes/mesh_types.jl`): `_dof_ids(ndof, nNodes)` (the ID matrix, DOF l of node m
  = ndof(m−1)+l) and `_template_path(name)` (`mesh_files/templates/<name>`). Use them; don't recopy the loop.
- **`_meshgrid_cuboid`** (`mesh_structured.jl`) = `_cuboid_nodes` + `_cuboid_connectivity` +
  `_cuboid_faces` over `_HEX_LOCAL_NODES` / `_HEX_BOTTOM_FACE` / `_HEX_TOP_FACE` (order 1–3). Hex only:
  `element_shape` is ignored, so a structured `:Tet` request returns hexes labelled `:Tet`.
- **`elem_size` of Gmsh cylinders and boxes is a COUNT** (the templates' `nz`), not a length: 6.0 → ~6.7 mm
  on h = 40. nz sets the WHOLE mesh's resolution (owner, 2026-11-09), not only the count along z: Tet
  templates size every point h/nz; Hex has nz layers of ~nz² elements (2D size R√(2.65π)/nz), ~nz³ total;
  the observed mesher caps the size at h/nz everywhere. Squares, disks, lines and `mesh_from_field` take a length.
  `effect_elem_sze` stores whatever was passed. The keyword keeps its name (public API).
- **`reset_mesh!` copies `initial_state`** (it used to alias it). The solver still builds a new array for
  each geometry on purpose: `simulate`'s `pos3D` and callers hold the old ones.
- Lines ≤ 110 characters in the branch's files, except `src/io/perception_link.jl` (a change there needs
  smearPerception's `tests/test_fe_link_julia.py`).
- Running the tests inside Claude Code's sandbox: `~/.julia` is read-only, so stack a scratch depot,
  `JULIA_DEPOT_PATH="$TMPDIR/depot:$HOME/.julia:" julia --project -e 'using Pkg; Pkg.test()'` (277/277,
  ~1.5 min). `test/perception_link_test.jl` gives 45/46 there: its socket testset uses `/tmp`, read-only in
  the sandbox (EROFS); it passes outside.

## Commands

```bash
# Install / update deps
julia --project -e "using Pkg; Pkg.instantiate()"

# Run an experiment / driver script (always with these flags — BLAS threading depends on --threads)
julia -O3 --threads=auto --project experiments/stokes/single_simulation.jl

# Run one test file directly (see "Pkg.test() is broken" below for why not `Pkg.test`)
julia --project -e 'include("test/stokes_test.jl")'
julia --project -e 'include("test/fem_test.jl")'
julia --project -e 'include("test/cost_functions_test.jl")'
julia --project -e 'include("test/stokes_optimization_test.jl")'
julia --project -e 'include("test/mesh_templates_test.jl")'
julia --project -e 'include("test/tikhonov_test.jl")'

# Build docs locally
julia --project=docs docs/make.jl
```

### `Pkg.test()` — FIXED 2026-09-20, use it

`julia --project -e 'using Pkg; Pkg.test()'` is now the canonical way to run the suite:
**97,987 tests, ~3.5 min** (2026-10-14, real-time solver branch; was 97,912 / ~22 min before
`test/squeeze_system_test.jl` and the faster `simulate`). Two faults had to be fixed together:

1. `test/Project.toml` listed only `smearFEM`, and when that file exists Pkg uses it *instead
   of* the root `[targets]` block. The root block was already complete, so the fix was to
   **delete `test/Project.toml` and `test/Manifest.toml`**, not to populate them. Do not
   reintroduce them.
2. `[targets]` was itself missing `Random`, which `cost_functions_test.jl` imports. Added to
   `[extras]` and `[targets]`.

Running a single file directly still works (`julia --project -e 'include("test/stokes_test.jl")'`)
for everything except `qa.jl`, which needs Aqua and therefore the test environment.

Do **not** work around it with `push!(LOAD_PATH, "@stdlib")` — it has poisoned the precompile
cache before, making a subsequent plain `julia --project=.` fail with a spurious "Package smearFEM
does not have Printf in its dependencies" error (Printf *is* a real dep). Recover with
`Pkg.precompile()`.

## Architecture

### Module structure

`src/smearFEM.jl` is a flat include list (no submodule nesting) — every file listed there shares
one namespace and one export list at the top of that file. When adding a new file, add both the
`include(...)` and the relevant `export` line there.

### The three-mesh Stokes model

A `Stokes <: AbstractModel` holds three separate meshes for a mixed (Taylor-Hood-style)
discretization, all built from the *same* geometry but with different element order:

- `mesh_u` — velocity, typically quadratic (`basis_order=2`)
- `mesh_p` — pressure, typically linear (`basis_order=1`)
- `mesh_x` — geometry / node tracking, matches the velocity mesh topology but `nDof=1`

Every mesh struct carries `volume_element_shape::Symbol` (`:Hex`/`:Tet` in 3D, `:Quad`/`:Tri` in 2D,
`:Line` in 1D) and `basis_order::Int` (1 or 2) as two independent fields — never a combined
"Q2"-style string. `BasisFunctionCache` precomputes basis-function values at all Gauss points
once per simulation and is passed into assembly — never recomputed inside a time-stepping or
optimization loop; build it once, before any control dispatch (see `simulate`).

(An earlier version of this file claimed `MeshgridCylinder` also stores precomputed quadrature
arrays `C_vol`/`C_top`/`C_btm`/`W`. **It has no such fields** — corrected 2026-09-17.)

### Geometry dispatch

The object being squeezed is a wrapper type (`Cylinder`, `Cuboid`, `Disk`, `Square`, `Segment` —
`src/fem/geometries.jl`) that dispatches `def_problem` and `set_model` (`src/solver/stokes_setup.jl`):
`def_problem` wires up physics (boundary conditions, DOF numbering) for that geometry, `set_model`
builds the three meshes and assembles them into a `Stokes` struct. Adding a new geometry means
adding a wrapper type plus a `def_problem`/`set_model` method pair, not branching inside existing
methods.

All five are `mutable struct` with a default for **every** field, and are constructed
**positionally** — `Cylinder(r, h)`, `Cuboid(lx, ly, lz, edge_radius)`. This is a deliberate,
documented exception to the guideline's "keyword-only inner constructors": Julia's strict
`function T(; r, h)` form rejects positional calls, and all 12 construction sites in the repo are
positional. Don't "fix" it to keyword-only — it breaks every caller.

`SqueezeFlow` (`src/fem/scenarios.jl`) got the same treatment, with defaults on 8 of its 9
parameters. `model` is the exception: it is typed `AbstractModel`, so no safe default value
exists. That field is also **never read anywhere** — a removal candidate that would dissolve the
exception.

### Meshing

Every geometry meshes either structurally (pure Julia, `meshgrid_*` functions in
`src/fem/meshes/`) or unstructurally via Gmsh (`mesh_type=:unstructured`, `src/io/gmsh_utils.jl`).
Gmsh meshes are generated from `.geo` templates in `mesh_files/templates/` (version-controlled)
into `mesh_files/<geometry>/<Shape>/` (git-ignored cache) — **delete the cache after editing a
`.geo` template**, it is not invalidated automatically. All Gmsh API calls must go through
`GMSH_LOCK` (the C library isn't thread-safe); never call `gmsh.*` outside that lock. Gmsh and
smearFEM use different node orderings for higher-order elements — `get_mesh_data` remaps them
(e.g. an explicit 27-entry permutation for Q2 hex); a new element type needs its own remap entry
in the `body_map` block there.

### Assembly conventions

Sparse system matrices are built in COO format (`push!` onto parallel `E`/`J`/`V` vectors during
the element loop, then a single `sparse(E, J, V)` call) rather than incremental sparse indexing.
Struct fields are pulled into local variables with `@unpack` before entering a hot loop, suffixed
`_cached` (e.g. `IEN_cached`) to mark them as snapshot locals rather than live struct fields.

### Optimization

`src/optimization/smearOptimize.jl` implements Gauss-Newton and Levenberg-Marquardt fits
(`fit_model`, dispatched by `method=:gn`/`:lm`, plus a Tikhonov-regularized `:gn_tikhonov`
variant), using the analytic `∂q/∂η`, `∂q/∂β` sensitivities the forward solve produces rather than
finite differences. Costs live in `src/optimization/cost_functions.jl` and are residual-based
(`ClosestPointCost`, `ChamferCost`, `GatedClosestPointCost`) — a scalar metric can't be used directly
as an optimization cost; adding a new one means writing a `_residuals` method, not a scalar metric.

Internal helpers there are `_`-prefixed as of 2026-09-17: `_armijo_line_search`,
`_backtrack_line_search`, `_val_check`. Two exported symbols were also renamed repo-wide —
`readData` → `read_data` and `get_cMat` → `get_c_mat` — along with `plotting.jl`'s
`_animate_2d`/`_animate_3d`/`_normalize_field`/`_truncate_colormap` and `io.jl`'s
`_extract_p_from_u_nodes`/`_read_sparse_mat`. `_normalize_field` was called `normalize`, which
shadowed `LinearAlgebra.normalize`.

### Replicate statistics — three approaches (A/B/C)

`src/analysis/statistical_analysis.jl` reports cross-replicate agreement for a
normalized-per-run quantity (e.g. `h_est/h_m`) three ways, all returned by
`normalized_replicate_stats` and all plotted. They differ only in which axis (runs or time) a
replicate's `R × T` matrix is collapsed along first:

- **A** — `replicate_stats(per_run_mean)` (the `.mean` field): collapse each replicate to a
  scalar (its own time-average) *first*, then analyze across replicates. Discards within-run
  temporal spread entirely. `bias_vs_reference` deliberately still uses this — that test needs
  one independent sample per replicate, not pooled/correlated points.
- **B** — `pointwise_pooled_stats` (the `.pointwise_pooled` field): collapse across replicates
  *first*, separately at each time step (this is the plotted ribbon's `pointwise_mean`/
  `pointwise_sd`), then pool those `T` pointwise SDs over time (`sd = √(mean_t(sd_t²))`).
  Anything identical across every replicate at a given instant — e.g. a time-varying artifact
  shared by the fitting method itself, not genuine specimen noise — cancels out of `sd_t`
  exactly, before time is ever touched.
- **C** — `pooled_stats(series)` (the `.pooled` field): collapse each replicate over time
  *first* (its own mean **and** its own temporal SD), then pool those `R` per-replicate
  statistics across replicates via the standard pooled-variance formula. `sd_i` (each
  replicate's own temporal SD) cannot distinguish a pattern shared by every replicate from
  noise unique to that one — a shared pattern inflates `C`'s SD along with genuine noise, which
  `B` does not.

**B and C only agree when there is no time-pattern shared across replicates.** On this
project's data they diverge sharply for `..._pred` quantities specifically (2–4.5× on physical
`h_pred/h_m`, `rel. error pred [%]`, contour cost pred) because of the window-restart sawtooth,
which is common to (nearly) every replicate — B correctly treats that as *not* between-replicate
disagreement; C misattributes it to noise. `..._est` quantities, with little shared time
structure, keep A/B/C close together. `approach_stats(st, :A|:B|:C)` picks the right field;
never branch on the field names directly. Full derivation (generative model, why C is biased
and B isn't, the "two-stage formula that's secretly flattening" pitfall) in
`~/approaches_abc.md` (not checked into the repo).

Plotting (`experiments/model_optimization/test_opt_stokes.jl`): `_stat_fig(...; approach=:A|:B|:C)`
draws, per group (Estimation/Prediction), the raw per-run curves, an optional pointwise ribbon
(`_band!`, `ribbon=true` by default, approach-independent), and a flat reference band from
`approach_stats(st, approach)` (`_scalar_band!`, `bands=:sd`/`:ci`/`:both`) — a direct visual
check that the reported scalar matches what the curves underneath actually show. `ribbon=false`
drops the ribbon so a bad scalar (e.g. a silent `NaN`) isn't hidden behind an unrelated
pointwise band. `_stat_fig_approaches(groups, tgrid, dir, basename; kwargs...)` is the call-site
entry point every `post_analysis_*` function uses: for each of A/B/C it writes a `<dir>/
approach_<A|B|C>/<basename>_ci.pdf` (ribbon + nested SD/CI bands) and `..._scalar_only.pdf`
(runs + SD band only) — one self-contained folder per approach. `_write_approach_reports(stats,
dir, filename)` is the CSV counterpart, writing `<dir>/approach_<A|B|C>/<filename>` (mean/sd/
ci_lo/ci_hi/... — one row per quantity, via `write_approach_stats`) alongside the plots. The
older single combined CSV (`replicate_report`/`write_replicate_stats`, all of A/B/C/rmse/maxdev
as rows of one file in `plot_path_global` directly) is kept too, unchanged, for backward
compatibility.

**`plot_results`'s driver sweep does not cover every real result tree.** It only pairs
`data_type == "synthetic"` with `viscosity_type == "bulk_viscosity"` — `("synthetic",
"constant")` is never in its loop, even though that exact key is a real, configured entry in
`PLOT_PRESETS` and a genuine 6-replicate result tree exists at
`experiments/syn_data/optimization/Stokes/force/constant/Hex2_16/cylinder`. Don't infer "which
trees exist" from `plot_results`'s hardcoded config — check the filesystem. That tree also
predates multi-view support: its contour data lives at the flat `sim_data/2D_border_points/`
(60 points/row, one `x,y` pair per row) rather than the current `sim_data/view_1/
2D_border_points_est/` (50 points, two rows: all-x then all-y) — a real algorithm change, not
just a path/format rename, so don't attempt to convert one to the other. `post_analysis_const`
now tolerates a missing contour directory (`have_borders` flag): height/rel-error stats come
only from `est_h.csv`/`gt_h.csv` and never touch border-point data, so a tree in this old format
still contributes full height stats — only the `contour_plt*` diagnostic plots are skipped.

**Constant-viscosity `est_h` is mostly prediction, not estimation.** `optimize`'s
`gt_viscosity_type == "constant"` branch fits only against the first `sim_time_exp` seconds of
observations, then re-simulates with the converged, fixed `(η, β)` out to the full
`sim_time_gt` — e.g. a 5s fit produces a 301-row `est_h.csv` (≈30s), of which only the first 51
rows are in-sample. `post_analysis_const` now splits this properly at `n_est = round(Int,
sim_time_exp/t_steps) + 1` into `norm_est_runs`/`norm_pred_runs` (mirroring
`post_analysis_bulk`'s Estimation/Prediction groups, `vlines=[sim_time_exp]` marking the
boundary) — it used to push the whole unsplit series into `norm_est_runs`, so any
`h_est/h_gt` number computed before 2026-09-16 for a constant-viscosity tree is a mix of
in-sample agreement and out-of-sample drift, not a clean estimation-quality number. `replot`'s
own single-experiment `h_plt`/`error_plt` still don't make this split (still one "Estimation"
label) — only the cross-replicate stat-plot path was fixed.

### Config / path resolution

**`get_mesh_dir()` / `SMEAR_MESH_DIR` is resolved but never consumed by mesh code** — every Gmsh
generator and `def_problem` default builds its cache path from `@__DIR__` → repo `mesh_files/`.
Decided 2026-10-12 to *document* this rather than wire it in (wiring it would orphan existing
caches). README and coding_guide.md say so; don't "fix" one side without the other.

Never hardcode absolute paths. Use `get_data_dir()`, `get_mesh_dir()`, `get_scratch_dir()`,
`resolve_data_path(...)`, `resolve_mesh_path(...)` (`src/config.jl`), which resolve through env
vars (`SMEAR_DATA_DIR`/`SMEAR_MESH_DIR`/`SMEAR_SCRATCH_DIR`) → `config.toml` (lives one level up in
`smear-modules/`, shared with the sibling `smearPerception` package) → hardcoded defaults.

### Experiment scripts

`experiments/` scripts are run directly (each has a `main()` gated on
`abspath(PROGRAM_FILE) == @__FILE__`-style script detection so they're also `include`-able from
the REPL) and may depend on packages beyond `Project.toml` (e.g. `CurveFit`, `Dierckx`). Batch
scripts use `experiments/ParallelExecution.jl`'s memory-aware scheduler
(`run_parallel_tasks(param_list, task; max_workers=-1, memory_per_task_mb=512.0)`) rather than
plain `@threads`/`pmap`.

## Review checks

- Node normals on a P2 (Tet2) surface: check corner nodes on flat faces, not only mid-nodes; ∂V/∂x vanishes there.
- Code (or a keyword option) that indexes element tables by `volume_element_shape` or Tet10 node position must
  check `size(IEN, 1)` at the public entry: the structured generators build hexes when asked for `:Tet`, and
  `straight_edges` once relied on the guard's check.
- A result on one observed mesh is checked on a second Gmsh mesh of the same field (another folder): a surface sliver
  in one and not the other decided whether the fill ran through.
- A fold on a P2 mesh is traced to the node that moved (corner or mid-node) before it is called a sliver problem: the
  folds blamed on slivers were mid-node moves, three of four on elements of quality 0.28–0.70.
- Caches keyed by a mesh or model object (WeakKeyDict) are dropped when that object's IEN/node set changes in place.
- A script that reads a run's series files by step checks its step-to-file map against a number the run recorded
  (e.g. `inside_indentor` per step): the 3 Dec residue scripts read `fill_{n}.vtu` as step n (it is n - 1), which put
  node positions one step behind the sphere and changed the touched/untouched split (2026-12-04).

## Known gotchas

- **`mesh_quality` samples det J at the quadrature points only**, so on a curved P2 mesh it misses an element folded at
  a corner (its docstring says so). The fill runs' "0 inverted" used it; with det J at the 10 nodes as well, today's
  fill folds at a node in 6 of 8 render runs (2026-12-02, `memory.md`). Check fold claims with both.

- **`mesh_from_field` deletes `observed.msh` in `out_dir` before meshing** (to make `_get_mesh_data` mesh again): never
  pass a folder whose mesh a run depends on; read an existing mesh with `_get_mesh_data(path; ...)` instead (2026-12-02).

- **Two mesh generators, chosen by the machine.** `_run_gmsh` (`src/io/gmsh_utils.jl`) uses the
  `gmsh` CLI when it is on PATH — the user's machine has `/usr/bin/gmsh` 4.12.1 — and otherwise
  the Julia API (gmsh_jll, 4.15.x on CI) in ONE persistent session. Since 2026-11-01 a failed CLI run is
  an error, not retried through the API, and the CLI is memory-capped on Linux (see "Initial mesh from φ_s"). `gmsh.clear()` keeps global
  options, so until `7c93012` (2026-10-14) `Mesh.RecombineAll` from the hex templates leaked
  into later tet/tri/line meshes: 13 mesh tests errored on every CI OS (likely why CI was red
  since May); locally invisible because the CLI path starts a fresh process per mesh. Test the
  API path with `env PATH=/nonexistent <julia> ...`. A fresh mesh can differ between machines
  (Gmsh 4.12 vs 4.15). After the fix CI is green on Ubuntu, Windows and macOS (2026-10-14).
  Since 2026-11-19 the CLI runs in the .geo's folder with a fixed environment (PATH = gmsh's folder, HOME, LANG=C): Gmsh.jl's
  initialisation appends to PATH and sets PYTHONPATH, which changed the CLI's meshes mid-session. The folder's path can still
  change a mesh (seen on a synthetic cylinder, not on Carreau/5): compare meshes built in the same kind of folder.
- **Force units are kg·mm/s², not newtons**, because the solver works in mm (1 N = 1e3 in these
  units). Several comments in the codebase (`verify_meshes.jl`, `single_simulation.jl`,
  `forward_convergence.jl`, the `optimize_real` docstring) say "N" incorrectly — the numeric
  values are correct, trust those over the unit label in comments.
- **`nNodes^ndim` is always stale, never a convention.** `nNodes` meant nodes-*per-edge* on the
  old structured grids, so total DOFs were `nDof * nNodes^ndim`. Since unstructured meshing it is
  the *total* node count, and the correct sizing is `nDof * nNodes` — as in `simulate`
  (`stokes_solver.jl`). Seven surviving `^ndim` sites in `stokes_single_step_force` allocated a
  1885³ ≈ 6.7e9 matrix and died with `OutOfMemoryError`; fixed 2026-09-17. If you meet the
  exponent anywhere else, it is a bug.
- **Simplex quadrature weights must match the master element `∇λ` defines.** `_basis_tri`/
  `_basis_tet` take `∂λ/∂ξ` from Eq. (3.39) of the 4774 FEM notes, whose master element is the
  **equilateral/regular unit-edge** simplex — so weights must sum to its measure
  (`TRI_MASTER_AREA = √3/4`, `TET_MASTER_VOLUME = 1/(6√2)`), **not** the right-simplex 1/2 and
  1/6 of most published tables. They did not until 2026-09-19, over-integrating every Tet
  element by 6√2 and every Tri by 2/√3. `∇λ` is correct — do not "fix" it to unit-simplex
  gradients. Tensor-product elements (Hex/Quad/Line) have no such ambiguity and were never wrong.
- **RAM, not core count, limits parallelism.** Wide parameter sweeps should default to serial
  execution unless you've confirmed available memory against `run_parallel_tasks`'s
  `memory_per_task_mb` — a full `:gn` fit is CPU- and memory-heavy enough that a handful of
  parallel workers can exhaust a typical dev machine.
- **The skip-list lives in ONE place: `_window_subdirs(exp_path; keep_single_window=false)`**
  (`test_opt_stokes.jl`). It used to be copy-pasted into all three call sites, where editing two
  of three silently reintroduced the bug below. **`replot` passes `keep_single_window=true`** —
  it plots that condition and has the machinery for it (`pred_is_windowed`, and its
  `window_dir == "single_window"` branches); the two `post_analysis_*` functions must never see
  it. `replot` also guards each window with `_skip_incomplete` so an empty one is skipped, not
  thrown on.
- **FIXED (2026-09-16), keep the guard**: `window_dirs = readdir(leaf.exp_path)` in
  `post_analysis_bulk`/`post_analysis_real`/`replot`'s windowed branches must skip
  `single_window` alongside `Results`/`post_analysis_window`/`post_analysis_noise`.
  `single_window` is a *different experimental condition* per replicate (one global static fit
  evaluated against the same window grid, for comparison) — not another window of the
  `multi_window` re-fit — but it shares `data_ranges.csv`/`t_windows.csv` with `multi_window`,
  so nothing before this filter distinguished them. Left unfiltered it doubles `n` (replicates ×
  2 conditions) and its differently-shaped `pred_h.csv` breaks `_align_windowed`, producing
  `h_pred/h_gt`/`MOSD_pred/MOSD_gt` `NaN` — this was previously misdiagnosed as
  `_align_windowed`'s own (correct, intentional) `NaN`-gap behavior. Physical trees never
  exercised the bug only because they never had a `single_window` folder. If a future result
  tree adds another sibling directory under `view_1/` for a different comparison condition, it
  needs the same treatment.

## Real-time solver (2026-10-13/14), branch `features/realtime_solver` — committed

Commits (pushed 2026-10-14): `07594e9` fix (contour sensitivities of rotated views), `409421a`
perf (the solver), `1e2938e` refactor (projection out of `simulate`), `7c93012` fix (Gmsh
options in the Julia-API fallback). Then `ed36680` chore and `d19ff68` (ArUco-script removal,
2026-10-15), both pushed. CI runs on this branch only via `gh workflow run CI.yml
--ref features/realtime_solver` (push triggers only main/dev/publish_ready and PRs). CI is green on
`7c93012`. **Not merged into `main` — user, 2026-10-14: leave the FE as it is for now.** The
branch sits on `features/tet_mesh` (147 unmerged commits) and merges cleanly into `main`; merge the
two together, since `tet_mesh` alone still has the Gmsh option leak.

Target: **everything ≥ 50 Hz** — one dt = 0.1 s step of `simulate` in ≤ 20 ms, force AND
velocity control, sensitivities included, no loss of accuracy. Status (2026-10-14): median
9–12 ms/step, worst steady step ~18–22 ms, step 1 ~22 ms (per call), from ~586 ms; outputs
within ~2.5e-9 of the pre-branch code. Full suite 97,987/97,987 in ~3.5 min. **Living plan,
every measurement, gotchas: `claud_docs/realtime_solver_plan.md` (Phases A–F).** Scripts and
pre-branch reference outputs: `claud_docs/realtime/`. User decisions 2026-10-14: keep MKL
Pardiso with the UMFPACK fallback; the camera projection moved out of `simulate` (Phase F).

**API since Phase F:** `simulate` is 3D-only and returns 7 outputs — `output, displacement,
surface_pts_3D, pos3D, velocity, pressure, gradList_3d` (was 10). The camera lives in
`project_contours(mdl, pos3D, conditions; grad3D=nothing)` (stokes_solver.jl, after
`simulate`), which returns `borderPts2DList, gradList, pos2D` (gradList empty without grad3D),
threads over time steps, and owns `WRITECONTOUR` and the 2D GIFs of `ANIMATE` (simulate keeps
the 3D GIFs). Every fit goes through `_simulate_contours` (smearOptimize.jl). Results are
bit-identical to the old in-loop projection, except that the first frame's contour
sensitivities are now 2×nb×2 zeros (were 3×nb×2; every consumer reads rows 1:2).

How `simulate` solves now:
- `src/solver/squeeze_system.jl` (`SqueezeSystem`, cached per model in a WeakKeyDict): the
  force-control saddle matrix, unknowns `[q_f; p; μ]` (μ = top-plate velocity), on a **fixed
  sparsity pattern** refilled each step by a threaded gather of element matrices (kernel sums
  each node pair's 3×3 block over Gauss points in registers). Velocity control = the same
  matrix with μ's row/column set to the identity (`_prescribe_plate_velocity!`).
- `src/solver/sparse_lu.jl`: the factorization backend — **MKL Pardiso** (`Pardiso` dependency;
  ~10 ms factorization, ~1–2 ms solve) when `Pardiso.mkl_is_available()`, else UMFPACK
  (~150 ms / 3.6 ms; two solves at once on a `copy(F)` workspace). Pardiso gets K's lower
  triangle with every diagonal, Int32 indices, `iparm(34)` = thread count (bit-reproducible).
- Solves the unit force/velocity response `z` and its β-sensitivity `w` together
  (`_lagged_solve!`): cubic extrapolation in time (history kept at unit viscosity), iterative
  refinement against the reused factorization to STATE_TOL 1e-9 / SENS_TOL 1e-8. ∂/∂η comes
  from ∂/∂β by homogeneity (η∂x/∂η + β∂x/∂β = −[u;0] force, [0;p;0] velocity). Sensitivities
  were the frozen-geometry approximation (exact at step 1 only) until 2026-12-14; now exact by default (see the shear section).
- Refactorization: step 1 of every call (results never depend on earlier calls); Pardiso again
  at the start of the step after one shows staleness (`_stale`, ρ > 0.05); UMFPACK only after
  > 5 rounds. `simulate(...; sensitivities=false)` for prediction only.

Invariants / gotchas:
- **K must stay symmetric**: residuals are rhs − Kᵀx (column-parallel).
- **2D contour sensitivities were wrong for every view but 0° before 2026-10-14** (positions were
  rotated by the view angle, `dxdθ` was not) — fixed in `back_project`; the pre-branch
  reference `gradList` is wrong for views 30°/60°.
- **Velocity control was broken at HEAD** (`zero_matrix_p_q`); fixed by the unification;
  `output` is v·dt per step under velocity control. `μu_btm`/`μu_side` ≠ 0 throw.
- Pardiso.jl uses Int32 indices unless Julia's BLAS is MKL — anything else is converted (2 MB)
  per call. MKL symmetric matrices need every diagonal entry stored.
- MKL_jll 2025.2 ships for **x86-64 Linux (glibc) and Windows only** — every Mac and every ARM
  machine runs the UMFPACK fallback. Artifacts on disk: MKL 539 MB + IntelOpenMP 187 MB +
  oneTBB 2.5 MB (~730 MB; an earlier note said ~300). License: Intel Simplified Software
  License (free, redistributable, binary-only — not open source; the repo is MIT).
  `using Pardiso` adds ~0.55 s to load time.
- GC: a collection with the packages loaded costs ~60–80 ms (young) / ~320 ms (full); the loop
  allocates ~0.5 MB/step, mostly the returned history, so pauses are rare but possible.
- The projection never fed back into the solve: taking it out of the loop left every 3D
  output bit-identical and made a step ~0.5 ms cheaper (10.96 → 10.46 ms, 0.55 → 0.31 MB/step,
  quiet A/B 2026-10-14). Projected afterwards, threaded over steps, it costs ~0.06 ms/step.
- `contour_cost` reads only the FIRST view of each frame (`_as_2xN`/`_as_dudθ` take x[1]); the
  paper pipeline fits one view per call (`viewing_angles=[z_angle]`, ground truth at
  0/5/15/30/45°) — so the old `back_project` bug hit every per-view fit at 5–45°.
- `BLAS.set_num_threads(Threads.nthreads())` at the top of `src/smearFEM.jl` only runs at
  precompile; README's "set at module load" is wrong. Not changed (global policy).
- Benchmark on a quiet machine only (the user's browsers moved results by 30–100 %).

## Style (from `CONTRIBUTING.md` / `docs/coding_guide.md`)

- 4-space indentation; docstrings (standard Julia `# Arguments`/`# Returns` format) required on
  every exported function, not required on `_`-prefixed internal helpers.
- `@debug`/`@info`/`@warn`/`@error` only — no `println` in library code (`ENV["JULIA_DEBUG"] =
  "smearFEM"` to see debug output). The module installs a stderr logger at load time so log
  output doesn't collide with stdout data streams.
- Comment only the *why* (non-obvious invariants, library workarounds, constraints not visible
  from types) — never restate what the next line does or reference the PR/issue that introduced it.
- Types: `PascalCase`, mutable, keyword-only inner constructors with safe defaults for every
  field. Functions: `snake_case`. Constants: `UPPER_SNAKE_CASE`. Prefer keyword args with defaults
  over positional args.

Three conventions settled during the 2026-09-16 publish-readiness pass, because the source docs
were silent or self-contradictory on them:

- **`println` exception.** The "no `println`" rule targets *debug* output. A function whose
  entire purpose is formatted console output keeps its `println`s — `show_config`
  (`src/config.jl`) and `print_replicate_table` (`src/analysis/statistical_analysis.jl`) are the
  two in `src/`. `@info` prefixes each line with a log level and module, which destroys box and
  table layout. **A third category**: `write_time_log` (`src/utils.jl`) uses `println(io, ...)`
  against an open file handle — that is file formatting, not console logging, and a naive
  repo-wide grep-and-replace would corrupt `time_log.txt`. Every other stray `println` in `src/`
  was converted to `@debug` on 2026-09-17.
- **File size.** >600 lines invites a split review, >1000 lines is a strong flag. Neither
  `CONTRIBUTING.md` nor `docs/coding_guide.md` codifies a threshold; the only precedent was a
  1521-line `Meshes.jl` judged "too large" and split.
- **Docstring template.** Follow `docs/coding_guide.md`'s form (`# Arguments` / `# Returns` /
  optional `# Example`). `CONTRIBUTING.md` shows a different one with a separate
  `# Keyword Arguments` section — the two disagree, and coding_guide.md wins.

## Publish-readiness refactor — Phases 0-3 + 5a-5d complete (Phase 4 skipped)

A staged refactor of `src/` + `experiments/` for style conformance *and* structural cleanup.
**The plan is at `/home/soshala/.claude/plans/peppy-hopping-elephant.md`**; `claud_docs/memory.md`
carries the per-phase detail and the reasoning. Status summary only here.

**Done:** Phase 0 (commit hygiene), 1 (dead code, 2,605 deletions), 2a (`println` → `@debug`),
2b (renames + `_` prefixes), 2c (32 docstrings), 2d (22 misapplied comments + `smearFem` typo),
3a (`geometries.jl`), 3b (`SqueezeFlow` defaults), 3c (`stokes_single_step_force` repair),
5a-5d (`experiments/`: gates, docstrings, `println` conversions, two typo renames).
Plus two out-of-band changes: the `SqueezeFlow` boundary-key fix, and contour-cost replicate
statistics for synthetic bulk-viscosity runs (scenario B).

**Every exported symbol in the package now has a docstring** — 39 undocumented at the start of
2c, 0 now.

**Phase 4 (file splits) was consciously SKIPPED**, not forgotten. `stokes_solver.jl` is 1045
lines and `PostProcess.jl` 1103, both over the >1000 strong flag — but `stokes_solver.jl`'s
overage is *entirely the docstrings added in 2c*, and the plan itself marks the `PostProcess.jl`
split "optional, do last, droppable". Splitting a numerically-critical solver to satisfy an
advisory line count was judged poor value.

**Phase 5 resumed 2026-09-18: 5a-5d done, 5e-5h not started.** Remaining: 5e (extract the
duplicated `def_*` colours and `PLOT_CONFIG` to `experiments/plot_style.jl` — the one Phase 5
item that touches `test_opt_stokes.jl`), 5f (`write_gt_stokes.jl`), 5g (move `verify_meshes.jl`
to `test/`), 5h (`test/` consistency). **Phases 6-9 were never started.**

**`experiments/` has no test suite.** The plan's verification — "re-run each script and compare
to a pre-change run" — is infeasible for most files: the convergence sweeps are hours, the
batch scripts are multi-hour at 8 GB/task. Verify by the cheapest thing that exercises the real code path: re-run plot
functions against existing datasets, smoke-test library functions directly, and check the
script gate holds on `include`.

**Never `include` an `experiments/` file without checking it has a script gate first.**
`write_gt_stokes.jl` and `verify_meshes.jl` still lack one, and including `write_gt_stokes.jl`
immediately starts a full parallel ground-truth batch.

### Verification protocol used throughout — keep it

Every phase: package smoke-load, then all test files, compared against this baseline
(updated 2026-09-19 by Phase 5h) — **stokes 3770, stokes_optimization 93868, mesh_templates 144,
tikhonov 41, cost_functions 34, fem 9+4, verify_meshes 33**, plus (2026-10-13)
**squeeze_system 75** (`test/squeeze_system_test.jl`, ~30 s; 2026-10-14). All exit 0.

Two entries changed in 5h and the old values are *not* regressions to chase:
- `stokes_optimization` previously reported "clean, no testset" — its 93,868 assertions were
  running uncounted because the file had no enclosing `@testset`. That is 95% of the suite,
  which was effectively unmonitored.
- `tikhonov` previously exited 1 after all 41 passed (the line-101 `round`-on-`Vector` bug). It
  is fixed and now exits 0. **The suite has no expected-failure file any more** — a red file in
  the baseline masks genuine new failures, so keep it that way.

`verify_meshes_test.jl` is **slow (~8.5 min; 3m40s since the 2026-10-13 solver rewrite)**: six squeeze-flow solves across a β sweep. It is
the only guard against the simplex quadrature weights drifting out of step with the master
element `_basis_tet`/`_basis_tri` assume; see the 2026-09-19 entries in `memory.md`. Do not drop
it, or trim its β cases, to save time — β selects which half of the quadrature is tested. Anything touching
the solver additionally got a before/after numerical diff, not just a passing suite.

### Deferred — found during the refactor, deliberately NOT acted on

**Nine still open** (was thirteen). Closed 2026-09-20: #1 (dead `SqueezeFlow.model` field —
removing it also dissolved the "defaults for every field" exception), #7 (5 of 7 dead functions;
see the meshing caveat below), #8 (181 restating comments), #9 (`μu` knobs are now keyword
arguments defaulting to 0, not dead constants), #10 (`aruco_accuracy.jl` runs again; since
deleted, see the item), #11
(`plot_results` dispatch re-enabled). Full context in `claud_docs/memory.md`:

1. **`SqueezeFlow.model` is dead** — never read anywhere. Removing it also dissolves the
   "defaults for every field" exception, since it is the only field blocking it.
2. **`q_d` round-trips through dense.** Declared `Dict{Symbol, Matrix{Float64}}`, so the
   constructor densifies each `SparseMatrixCSC`; the solver then re-annotates them as
   `SparseMatrixCSC{Bool,Int64}` (`stokes_solver.jl:712-714`). Two pointless conversions per solve.
3. FIXED on `features/volume_update` 2026-11-04. `get_c_mat`'s docstring signature is stale — shows `(type; λ, μ, Young, ν)`, actual is
   `(c1, c2; type="lame")`.
4. `smearFEM.jl`'s export comment places `plot_covariance!` in `analysis_plots.jl`; it is in
   `plotting.jl`.
5. `simulate`'s `output` is empty under `"velocity"` control — the `push!` is commented out.
6. `simulate_single_tstep_stokes` builds its mesh path from `dirname(dirname(@__DIR__))` instead
   of `get_mesh_dir()`, bypassing the `SMEAR_MESH_DIR` → `config.toml` resolver.
7. Three helpers with **zero call sites**, not exported: `_normalize_field`,
   `_truncate_colormap` (`plotting.jl`), `_read_sparse_mat` (`io.jl`).
8. ~30 comments that restate their own line but are *accurate* (`# solve the system of equations`
   on real `K\r` solves, and the `# assemble the system of equations` / `# assemble the solution`
   / `# apply the neumann boundary conditions` families). The style guide condemns them; removing
   them is a bigger, more opinionated sweep than 2d authorised.
9. The vestigial `μu_btm`/`μu_side` knobs — correctly labelled since the boundary-key fix, but
   still hardcoded `0` at every site.
10. `aruco_accuracy.jl` could not run (fixed 2026-09-20). **User, 2026-10-15: the script is not
    needed on any branch.** Deleted from all three branches that had it (pushed 2026-10-15):
    `features/tet_mesh` `fdf2989`, `features/realtime_solver` `d19ff68`, and
    `features/linear_elasticity` (sits on `d19ff68`). No other branch tip, local or remote, has it.
    The tet_mesh and realtime_solver commits delete the same file separately; they merge cleanly.
11. **`plot_results` calls no `post_analysis_*` function** — the dispatch at the end of its
    `opt_method` loop is commented out, so the driver regenerates only `replot`'s per-experiment
    figures and no cross-replicate statistics at all. Re-enabling changes what every run writes.
12. `const_vel` (`single_simulation.jl`) is a stale name — both methods set `control = "force"`,
    neither is velocity-controlled.
13. Six "Incomplete run, skipping" warnings during `post_analysis_bulk`. They cost no replicates
    (`n` is 6) but were never traced.

### `src/fem/meshes/` is off-limits for dead-code removal

Unused functions there are **held for 1D/2D/3D dimensional support**, not deletable.
`_meshgrid_ring` was deleted in the 2026-09-20 dead-code pass and had to be restored on the
user's instruction; `_second_derivative_pairs` (`fem.jl`, branches on `ndim == 1,2,3`) was
restored under the same rule. A zero-call-site scan tells you what is *unused*, not what is
*deletable* — ask before removing anything under `meshes/` or any `ndim`-dispatching helper.

### One pre-existing bug, still unfixed on purpose

(`test/tikhonov_test.jl`'s line-101 `round`-on-`Vector` crash was **fixed in Phase 5h**, together
with registering the file in `runtests.jl` — it had never been included, which is exactly why the
crash went unnoticed.)

- **`_get_F_ext` in `experiments/stokes/write_gt_stokes.jl`** tests `β_gt <= 5e3` before
  `β_gt <= 2e3`, making the 2e3 branch unreachable, so β in (1e3, 2e3] gets ×1.01 instead of
  ×0.995. Reordering changes the force that generated existing ground-truth data — check whether
  any synthetic tree used β in that range first.
