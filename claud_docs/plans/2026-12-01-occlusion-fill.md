# Occlusion fill at the volume update — implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** The volume update in the owner's four steps (v per node, move/hold, diffusion fill with probe push-out, Poisson interior), plus the ground truth to test it on the indentor render.

**Architecture:** Julia: a new `volume_update!(mdl, field; ...)` method in `src/optimization/volume_fill.jl` builds v and the target displacements from `_gated_pairs`' patch test (cameras, then the probe while in contact), diffuses the displacement over the candidate nodes with one sparse solve, pushes nodes out of the probe, and extends the surface displacement into the interior by a scalar Laplace solve (`_laplace_extend`, next to the elastic solve in `src/solver/volume_update.jl`). Python: `GroundTruth` learns indentor runs (pose, penetration, contact flag, dough − indentor surface); a tool writes the contact flag and probe samples for the Julia side.

**Tech Stack:** Julia (SparseArrays, NearestNeighbors, existing smearFEM helpers); Python 3.12 in `smear_ros` (Open3D, NumPy, pytest).

**Spec:** `claud_docs/specs/2026-12-01-occlusion-fill-design.md` (approved 2026-12-01, 02c80ff).

**Setup (owner away, Claude's call 2026-12-01):** Julia in worktree `smearFEM.jl/.worktrees/occlusion-fill`, branch `occlusion-fill` off `features/volume_update`; Python in worktree `smearPerception/.worktrees/indentor-gt`, branch `indentor-gt` off `versions/paper_2`. No pushes, no merges; Level-1 review per task (opencode first).

## Global Constraints

- Shape-general: no node sets by shape; candidate nodes default to `unique(vec(mesh.IEN_free))` when the mesh has `IEN_free`, else the caller passes them.
- Patch and gate shared with the cost: `GatedClosestPointCost` (cube `patch` or ball `radius`, `max_angle_deg`); the estimation cost is unchanged.
- Growth cap default 10.0 mm (μ); `cap = 0` disables growth.
- Contact threshold for the GT flag: penetration > 0.1 mm.
- Push-out: at most 5 rounds, then a warning naming how many nodes are still inside.
- Units: smearFEM mm; `GroundTruth` m (as its other methods), the CSVs for smearFEM in mm.
- The old `volume_update!(mdl, nodes, normals, d)` stays unchanged.
- Never edit factory stereo files; no new Julia package dependencies.

## Review Focus

- Probe pose with NaN (untracked): the probe is ignored entirely (no matching, no push-out), no error — test in Task 4.
- An in-between group with no fixed neighbour: held at the prediction with a warning naming its size — test in Task 3.
- A rim node (free surface and table): its final u_z is 0 — test in Task 4.
- A candidate list with duplicates: treated as unique — test in Task 4.
- Empty field (no crossings at all): every candidate v = 0, u = 0, no error — test in Task 2.

---

### Task 1: Ground truth of indentor runs (smearPerception)

**Files:**
- Modify: `src/smear_perception/reconstruction/ground_truth.py`
- Create: `tools/analysis/indentor_gt.py`
- Test: `tests/test_ground_truth_indentor.py`; helper in `tests/helpers.py` (`write_indentor_run`)

**Interfaces:**
- Produces: `GroundTruth.indentor` (None or the sim_params `indentor` block), `GroundTruth.indentor_pose(step) -> (4,4)` indentor mesh frame → world [m], `GroundTruth.indentor_scene()` (`load_mesh` of the run's indentor mesh, m), `GroundTruth.penetration(step) -> float` [mm], `GroundTruth.contact(step, threshold_mm=0.1) -> int` (1/0), `GroundTruth.samples(step, density)` = surface of dough minus indentor when the run has one (unchanged otherwise).
- Produces: `indentor_gt.write_indentor_gt(sim_dir, out_dir, threshold_mm=0.1)` writing `contact.csv` (`frame, penetration_mm, contact`) and `indentor_samples.csv` (`x_mm, y_mm, z_mm, nx, ny, nz`, indentor frame, merged vertices + outward vertex normals).

- [ ] **Step 1: Failing tests.** Synthetic run (`write_indentor_run`): GT cylinder r 25, h 40 copied for 3 frames, Open3D UV sphere r 15 as `indentor.obj`, trajectory centres z = 40 + 15 + 5, 40 + 15 − 0.05, 40 + 15 − 2 at x = y = 0. Tests:
  - `test_penetration_and_contact`: penetration ≈ (0, 0.05, 2.0) within 1e-3 mm (the pole vertex sits on the axis); contact = (0, 0, 1).
  - `test_pose`: translation = (trajectory + cyl_T) · 1e-3, rotation identity.
  - `test_samples_exclude_indentor`: at frame 2, no sample has φ_indentor < −1e-6 m and some samples lie on the indentor (|φ_indentor| < 1e-5 m); a run without an indentor gives the same samples as before (seeded).
  - `test_write_indentor_gt`: 3 rows, contact column (0, 0, 1); samples file has one row per merged vertex, unit normals pointing away from the centre.
- [ ] **Step 2:** Run `PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest tests/test_ground_truth_indentor.py` in `smear_ros`; expect failures (no attribute / no module).
- [ ] **Step 3: Implement.** Penetration = max(0, max over indentor vertices of −φ_dough, max over dough vertices of −φ_indentor) in mm (no convexity assumed). Samples: area-uniform on both meshes, kept where outside the other solid (dough points with φ_ind ≥ 0, indentor points with φ_dough ≤ 0), the count split by area. Tool CLI: `python tools/analysis/indentor_gt.py <sim_dir> [--out <dir>] [--threshold 0.1]`, default out = sim_dir.
- [ ] **Step 4:** Tests pass; run the GT suite (`tests/test_compare_mesh_gt.py`) for no regressions.
- [ ] **Step 5:** Commit on `indentor-gt`.

### Task 2: v and targets from the cameras and the probe (smearFEM.jl)

**Files:**
- Create: `src/optimization/volume_fill.jl` (included in `src/smearFEM.jl` after `volume_correspondences.jl`)
- Modify: `src/optimization/cost_functions.jl` (`_gated_pairs` built on `_patch_matches`)
- Test: `test/volume_fill_test.jl` (added to `test/runtests.jl`)

**Interfaces:**
- Produces: `_patch_matches(cost, sim_t, sim_n, obs_t, obs_n) -> (; matched::Vector{Int}, seen::BitVector)`: per node, the gated match's index (0 if none) and whether the patch holds any point. `_gated_pairs` returns `hcat(s, matched[s])`, `s = findall(>(0), matched)`.
- Produces: `_patch_matches` also returns `nearest::Vector{Int}` (the Euclidean-nearest point, from the same `nn` query).
- Produces: `_grow!(m, cost, sim_t, sim_n, obs_t, obs_n, grow::AbstractVector{Bool}, cap)`: for nodes with `grow[i] && !m.seen[i]`, the Euclidean-nearest point, accepted when its L∞ (cube, compared as a half-edge) or Euclidean (ball) distance is within `cap`; accepted → seen, gate → matched. (Not the L∞-nearest point: on a curved surface that one sits off to the side, ~10° on the r 31 test cylinder, and fails the gate; 2026-12-01.)
- Produces: `_visibility(cost, X, nodes, n̂, field, probe_world, contact, cap) -> (v::Vector{Float64}, u_obs::Matrix{Float64})`, v ∈ {0, 0.5, 1}, u_obs 3 × length(nodes) (zero unless v = 1), `u_obs = (n_c·(c − x)) n_c` with n_c normalized. `probe_world` is `nothing` or `(; points, normals)` in the world frame [mm].

- [ ] **Step 1: Failing tests** (cylinder `meshgrid_cylinder(25.0, 40.0; element_shape=:Hex, basis_order=2, ne=3)`, fields by `test_field`, gate cube 5 mm, 5°):
  - `regression`: candidates `side_of(X)`, field r = 25.5: the v = 1 nodes are exactly the nodes `volume_correspondences` returns (rim nodes fail the gate), and `u_obs[:, k] == d .* normals` for each (match by node index); the existing cost tests still pass.
  - `hidden → 0`: field r = 25.5 hidden where z > 30 and x > 0: side nodes there farther than the patch from seen surface have v = 0, u_obs = 0.
  - `growth`: field r = 31, μ = 10: cap 10 → side nodes off the rims (0 < z < 40) v = 1, radial u ≈ 6 ± 0.05; cap 0 → all v = 0.
  - `NaN blocks growth`: field r = 31, μ = 10, hidden where z > 30 and x > 0: nodes inside the hidden region stay v = 0.
  - `probe contact`: closed-cylinder field `max(hypot(x,y) − 25, z − 40)` hidden where hypot(x, y) < 12; sphere samples (Fibonacci, 2000 points, r 15) centred (0, 0, 56): contact on → the top-centre node v = 1, u_obs ≈ (0, 0, 1) within 0.05; contact off → v = 0.
  - `empty field`: an all-NaN field gives v = 0 everywhere, no error. (Duplicates: Task 4, where the public method takes `nodes`.)
- [ ] **Step 2:** Run the file; expect `UndefVarError`.
- [ ] **Step 3:** Implement `_patch_matches`, `_grow!`, `_visibility`. Growth only where `sample_field` at the node is defined; the probe stage only for nodes with v < 1 after the cameras, with reversed probe normals, no growth.
- [ ] **Step 4:** `volume_fill_test.jl`, `cost_functions_test.jl`, `volume_correspondences_test.jl` pass (cost tests: the 4 known failures unchanged).
- [ ] **Step 5:** Commit.

### Task 3: Diffusion and push-out

**Files:** Modify `src/optimization/volume_fill.jl`; test `test/volume_fill_test.jl`.

**Interfaces:**
- Produces: `_surface_neighbours(mesh, nodes) -> Vector{Vector{Int}}`: per candidate, the other candidates sharing a free-surface face (local indices), the surface graph, so the fill does not cross a rim through a volume element's interior. Fallback `_element_neighbours(IEN, nodes)` (the old volume-element graph) for meshes without free faces and for a caller's node on no free face. A body one element thick no longer links opposite free faces.
- Produces: `_diffuse(nbrs, v, u_fixed) -> (u::Matrix{Float64}, v)`: v = 1 and v = 0 rows fixed (u_fixed, 0), each v = 0.5 node the mean of its neighbours (one sparse system, 3 right-hand sides). Connected in-between groups touching no fixed node are set to v = 0, u = 0, with `@warn` naming their size.
- Produces: `_inside_probe(probe_world, pts) -> (inside::BitVector, push::Matrix{Float64})`: inside by the closest probe sample's plane, `push` the displacement onto that plane.

- [ ] **Step 1: Failing tests:**
  - `seam`: the `hidden → 0` field with all free-surface candidates: every in-between node's u equals the mean of its neighbours' u (1e-10), and |u| ≤ max |u| of the fixed nodes.
  - `isolated group`: candidates = top nodes only, field `40.5 − z` (normals flipped): `@test_logs (:warn, r"held")`, all u = 0, all v = 0.
  - `push-out`: sphere centred (0, 0, 52) (3 mm into the top), contact off: after the loop no candidate is inside, the top-centre node lies on the sphere (| |x′ − c| − 15 | < 0.05).
- [ ] **Step 2:** Run; expect failures.
- [ ] **Step 3:** Implement; push-out in the main loop of Task 4 is a call of `_inside_probe` + `_diffuse`, at most 5 rounds.
- [ ] **Step 4:** Pass.
- [ ] **Step 5:** Commit.

### Task 4: Interior solve and the public method

**Files:** Modify `src/solver/volume_update.jl` (`_laplace_extend`), `src/optimization/volume_fill.jl` (`volume_update!` method), `src/smearFEM.jl` (include); test `test/volume_fill_test.jl`.

**Interfaces:**
- Produces: `_laplace_extend(mesh, X, u, fixed::BitMatrix) -> u`: per component, the unfixed entries solve the P1/P2 Laplacian (assembled from `BasisFunctionCache`, `_inverse_jacobian`) with the fixed entries as Dirichlet values; natural (zero-flux) elsewhere.
- Produces: `volume_update!(mdl::LinearElasticity, field; gate::GatedClosestPointCost, nodes=<IEN_free nodes>, probe=nothing, contact::Bool=false, cap::Real=10.0, interior::Symbol=:poisson, β_table::Real=0.0) -> (; u, nodes, v)`. `probe = (; points, normals, pose)`: samples in the probe frame [mm], `pose` 4×4 probe → world [mm]; any NaN in `pose` → probe ignored. Table nodes (`IEN_bottom`) get u_z = 0 (rim nodes too). `:poisson`: candidates fixed in x, y, z, table nodes in z, then `_laplace_extend`; `:elastic`: the existing method with e_x, e_y, e_z constraints per candidate (e_x, e_y only on table nodes). Sets `mesh.NodeList = X + u`.

- [ ] **Step 1: Failing tests:**
  - `Laplace reproduces linear fields`: all boundary nodes of the cylinder fixed at u = (0.1x + 0.05y + 1, −0.02x + 0.03y, 0.04z), bottom fixed in z only: interior matches to 1e-8.
  - `end to end`: growth case (r 31) with all free-surface candidates (side + top): both `:poisson` and `:elastic` give identical candidate displacements, no inverted element (`mesh_quality(...).mean_ratio .> 0`), rim nodes u_z = 0; print the volume change and min mean ratio of both, and the time of a second call.
  - `NaN pose`: probe with NaN pose and contact on gives the same result as no probe.
  - `default nodes`: a mesh without `IEN_free` and no `nodes` → `ArgumentError`; duplicate `nodes` give the same result as unique ones.
- [ ] **Step 2:** Run; expect failures.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Full `Pkg.test()`; known failures unchanged.
- [ ] **Step 5:** Commit; Level-1 review of the branch so far.

### After the tasks

- Notes: `claud_docs/CLAUDE.md` and `memory.md` in both repos (smearPerception's memory.md append-only), handoff §2.4–2.6.
- Needs the SSD: the owner's new render, the synthetic wrench in the bag (b), and the experiment (reconstruct with `--save-field`, perturbed window-start prediction, score against dough − indentor).
- Level 2 before any merge.
