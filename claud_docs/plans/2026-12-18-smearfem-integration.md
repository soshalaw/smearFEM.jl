# smearFEM Integration Implementation Plan (rev 2, for the owner's approval)

Rev 2 (2026-12-18): the Level 1 review's 11 findings, each checked against the code, fixed in place.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** One smearFEM line that holds all current work (level-set probe contact, occlusion fill, and whichever of
step-cost and contact release the owner picks), with the code duplicated between those branches merged into single
helpers, all tests passing, and the old branches kept as tags.

**Architecture:** Merge branch by branch into a new integration branch, each merge gated by the test suite and by
reference runs that must stay bit-identical where the merged branch should not change results. Then remove the
duplication the sweep found, one helper at a time, each again bit-identical. Last, fast-forward
`features/volume_update` (the owner's development branch since 2026-11-05) to the result.

**Tech Stack:** Julia 1.11 (smearFEM, WriteVTK, Pardiso/UMFPACK), git 2.43 (`merge-tree --write-tree` for trial
merges), ParaView 5.13 `pvbatch` (/opt/ParaView) for the contact views, Python 3 + vtk for `probe_render.py`.

**Spec:** the owner's request of 2026-12-18 ("integrate smearFEM, sweep the whole code, make a plan") and the
branch sweep below (section "What the sweep found"). Owner decisions that bind this plan are quoted from
`claud_docs/CLAUDE.md` where they are used.

## Global Constraints

- Owner's fold definition (2026-12-17, "go with a"): a run stops only on det J changing sign at a quadrature point
  or a non-finite node; elements inverted at a node only are counted (`node_inversions`). Keep it in every merge.
- Contact release: merged with probe_node_release (owner, 2026-12-18) but off by default; nothing turns it on.
- Every fill option keeps Tet10 (owner, 2026-12-03: the Stokes model needs P2/P1).
- step-cost: "nothing lands on features/volume_update before approval" (owner).
- No file deletion: anything leaving the repo is moved to `~/to_delete/<original path>` and the move committed.
- No attribution lines in commit messages. `claud_docs/` is tracked here: commit and push note updates.
- Never delete a branch without the owner's explicit go; tags keep every tip reachable.
- Tests in Claude's sandbox: `JULIA_DEPOT_PATH="$TMPDIR/depot:$HOME/.julia:" julia --project -e 'using Pkg; Pkg.test()'`.

## What the sweep found (2026-12-18, `features/level_set_contact` = 598b060)

Trial merges with `git merge-tree --write-tree` (nothing touched) and a content check (file versions that never
appear in level_set_contact's history; the 2026-05-04 squash merge `0ab31f9` hides commit-level matches).

| Branch | State vs level_set_contact (LSC) | Conflicts | Class |
|---|---|---|---|
| features/probe, force_controlled_shear, volume_update, realtime_solver, indentor_contact, slip_conditions, publish_ready, tet_mesh, paper_2 | contained (paper_2: all patches equivalent) | – | done |
| **occlusion-fill** (local 20082ca, 5 ahead of origin; worktree has uncommitted WIP) | 57 commits, 50 files, +2261 src lines | memory.md, smearOptimize.jl (7 lines, docstring), squeeze_system.jl (17 lines), fit_model_3d_test.jl (51) | **active** |
| **origin/features/probe_node_release** (00e5cbd) | 9 commits: release under tension, Hex side faces (a2e4751), c6185d5 = LSC's b4bc9cf | memory.md, probe_system.jl (3 hunks: docstring, `node_inversions` vs `released`) | **active** |
| **step-cost** (6388be2, awaits owner review) | 11 commits incl. 3 `fixup!`, built on the 2026-11-20 solver | CLAUDE.md, memory.md, squeeze_system.jl (2 hunks), squeeze_system_test.jl (416 lines) | **active** |
| main (v1.0.0), dependabot/* | 3 files (CI, .gitignore, docs/make.jl) | – | owner (Oct: "leave the FE as it is") |
| gpu_optimization | GPU assembly/solver files never in LSC (`gpu_solver.jl`, `gpu_assembly.jl`, `assembly_router.jl`, …) | 22 | pre-squash, unmerged direction |
| IGA, IGA_2, IGA_Clemens, model_optimization, dev, init_optimization | `GradDescent.jl`, `NewtonOptimizer.jl`; the rest moved/renamed (`src/visualization` → `src/io`) | 13–19 | pre-squash |
| gmsh_intergration, bep-mink, stokes_model, force_measurements, vectorFEM*, *isoparam*, fem_higher_basis_func | superseded (renamed files, older versions) | many | pre-squash |
| linear_elasticity, backup-before-reword, archive/dead_code | stripped branch / backup of occlusion-fill / archive by design | – | keep as tags |

Duplication across the active branches (what one integrated code base should hold once):

| Concern | Copies today | One home after integration |
|---|---|---|
| Boundary faces | `_boundary_faces` (occlusion-fill node_normals.jl, Tet/Hex P1/P2), `_tet_boundary_paths` (plotting.jl, Tet), `_boundary_tri6` (local, Tet10), `_contact_pool` (solver: IEN_top + IEN_sides) | `_boundary_faces` + `_contact_pool` |
| Face/edge tables | `_TET_FACES6` (occlusion-fill), `_TET_FACES` + `_TET_EDGES` (plotting.jl) | one set next to `_HEX_LOCAL_NODES` |
| Contact output | `contact_vtk` (levelset script, local: faces) vs `write_case` (probe_sizes: points); `joined_after` written twice | `contact_join_steps`, `contact_surface`, `write_contact_series` in src/io |
| Probe model | analytic level sets (`AbstractProbe`: φ, ∇φ, closest point) vs the fill's sampled cloud (`probe.points`, `probe.normals`, KD-tree) | one interface (design task, owner decision D5) |
| Fold checks | `_check_folds` (probe, quadrature points), fill guard (14 points), Bézier limiter, sliver-flip trigger | the owner's fold rule in one function (D5, with the pending `safe_move!` plan) |
| Experiment glue | `PS` = `PM`; `PAPER1_SLIP` = `PAPER1_BETA` + `f_ext`; fold-retry loop in `run_case` and `one_run`; `contact_gif` vs `case_gif`; `csv` vs `write_csv` | `paper1_cases.jl`, `probe_runs.jl` |

## Decisions for the owner (defaults in **bold**, used below unless the owner says otherwise)

- **D1 Target:** **new branch `features/integration` (worktree `.worktrees/integration`) from LSC, then fast-forward
  `features/volume_update` to it** | merge straight into volume_update | into main.
- **D2 occlusion-fill:** **merge now; its open choices stay options with today's defaults** | wait for its decisions.
  Its worktree WIP (staged edits to elastic_system.jl, volume_update.jl and runtests.jl, the stiffening test deleted,
  unstaged volume_fill.jl and 2 experiment edits, untracked `plans/2026-12-15-safe-move.md` and inversion_effect.jl): **owner commits or
  parks it first; integration takes the committed tip** | integration commits it as is.
- **D3 step-cost:** include in this round (re-validated) | **separate follow-up: rebase it onto the integrated line
  and review it on its own** (it predates exact sensitivities, shear and the round-off stop).
- **D4 probe_node_release: decided (owner, 2026-12-18): merge all, release off by default.**
- **D5 Probe model + fold check unification:** target approved (owner, 2026-12-18: "the state after D5 looks
  good": one `AbstractProbe` interface incl. `SampledProbe(points, normals)` for solver and fill; the owner's fold
  rule in one function, within `safe_move!`). Timing: **separate plan after the merge** | inside this plan.
- **D6 Old branches:** **tag `archive/<name>` and leave them** | tag and delete (needs an explicit go).
  GPU solver and the two optimizers: **archive only** | port.
- **D7 main:** **leave** (2026-10-14) | PR the integrated line into main.

## Review Focus

1. A Stokes model whose mesh `improve_slivers!` changed, run with `simulate_probe`: must throw as `simulate` does
   (occlusion-fill guards only `_cached_squeeze_system`). Test in Task 2.
2. Hex meshes (structured, `IEN_sides` empty without a2e4751, filled with it) in the contact writer: 9-node faces in
   VTK order, only pool faces written. Test in Task 4.
3. Tet10 faces from `_boundary_faces`: `.nodes` is NOT VTK order on faces (1,2,4), (1,3,4), (2,3,4) (edge nodes
   come out 12, 14, 24); the writer must order mid-nodes by edge. Test in Task 4.
4. Run folders on disk written before the writer change (levelset 20/60/80 s runs) must be rerun, not misread:
   `_complete_levelset` keys on `vtkFiles/contact_nodes.pvd`, which only the new writer writes; plate folders keep
   `_complete` (written by `write_sim_data`). Test in Task 5 (smoke run on an old folder).
5. Python viewers' step-to-file map after the contact series has n entries (was n + 1 for levelset runs): the
   frame count and the contact count in the title must match `contact_count.csv`. Check in Task 6.

---

### Task 0: Safety net and reference runs

**Files:**
- Create: `experiments/integration/reference_runs.jl`, `experiments/integration/compare_reference.jl`

**Interfaces:**
- Produces: `reference_runs(out::String; cases=REF_CASES) -> String` writes one JLD2 per case (positions every step,
  force/probe outputs, fill displacements); `compare_reference(a::String, b::String) -> Bool` prints the largest
  difference per case and output, true when all are exactly 0.
- `REF_CASES`: plate squeeze Tet nz 6, 20 steps; shear (force_controlled_shear) 20 steps; `simulate_probe`
  SphereProbe(25) z_xy10 on `:cyl_tet`, `:box_hex` and `:cyl_hex`, 10 steps, sensitivities on; `simulate_probe` FlatProbe on
  `:blob_dome`, 5 steps; (after Task 2) `volume_update!` on occlusion-fill's smallest fill test fixture.

- [ ] **Step 1:** Commit the owner's uncommitted work on LSC (only with the owner's OK): `src/io/plotting.jl`
  (`_GIF_DPI`, moved below the `_TET_EDGES` comment it splits) as one commit; `levelset_contact_squeeze.jl` +
  `contact_surface_view.py` as a second. Push.
- [ ] **Step 2:** Tag every branch tip locally: `git tag pre-integration-2026-12-18/<branch> <tip>` for all local
  and origin branches.
- [ ] **Step 3:** Baseline on this machine: `Pkg.test()` on LSC and on the committed occlusion-fill tip (its 4
  `NormalSearchCost` checks in fit_model_3d_test are recorded as failing there); record pass/fail per file in memory.md (known:
  Aqua stale deps, fit_model_3d on φ_s fields ×4; the 11 immersed-sphere and 4 mesh_observed failures were seen on
  the other machine only).
- [ ] **Step 4:** Give `blob_stokes` (probe_meshes.jl) an `out_dir` keyword passed to `mesh_from_field` (default
  `mktempdir()` as today); reference and A/B runs pin it to `$REF/meshes/<name>` (Gmsh meshes depend on the folder).
  Write the two scripts; run `reference_runs` on LSC → `$REF/lsc` and on the occlusion-fill tip → `$REF/of`; run it twice and
  `compare_reference` the two (must be exact: Pardiso with `iparm(34)` is bit-reproducible).
- [ ] **Step 5:** Commit the scripts and the keyword.

### Task 1: Integration branch

- [ ] `git worktree add .worktrees/integration -b features/integration features/level_set_contact`; run
  `Pkg.test()` there once (same counts as Task 0 Step 3).

### Task 2: Merge occlusion-fill

**Files:** conflicts in `claud_docs/memory.md`, `src/optimization/smearOptimize.jl`, `src/solver/squeeze_system.jl`,
`test/fit_model_3d_test.jl`; modify `src/solver/probe_system.jl` (guard). Test: `test/probe_test.jl`.

- [ ] **Step 1:** If the owner committed the worktree WIP (staged elastic_system.jl, volume_update.jl, volume_fill.jl,
  runtests.jl, the deleted interior_stiffening_test.jl, untracked files), redo the trial merge and the Task 0
  occlusion-fill baseline on the new tip first. Then `git merge --no-ff occlusion-fill`.
- [ ] **Step 2:** Resolve: memory.md = both sides, entries in date order; smearOptimize docstring = both costs and
  both θ forms (`[η, β]` or `[η, β_top, β_b]`, `GatedClosestPointCost` or `NormalSearchCost`);
  `_cached_squeeze_system` = occlusion-fill's `_TOPOLOGY_CHANGED` check first, then LSC's per-`nplate` dictionary;
  fit_model_3d_test = both sides' testsets.
- [ ] **Step 3: failing test** in `test/sliver_flips_test.jl`, next to its squeeze-cache check (lines 255-264, the
  template: a Stokes model on the mesh a `LinearElasticity` model's `improve_slivers!` changed):
  `@test_throws ArgumentError simulate_probe(model, scene, FlatProbe())`.
- [ ] **Step 4:** Factor occlusion-fill's check into `_assert_topology_unchanged(mdl::Stokes)` (squeeze_system.jl)
  and call it at the top of `simulate_probe`; test passes.
- [ ] **Step 5:** `Pkg.test()`: no failure beyond the union of the two baselines (Task 0 Step 3).
  `compare_reference($REF/lsc, $REF/int)`: exact for every LSC case; fill case exact against `$REF/of`.
- [ ] **Step 6:** Commit the merge (message lists the four resolutions).

### Task 3: Merge probe_node_release, release off (D4, owner 2026-12-18)

**Files:** conflicts in `claud_docs/memory.md`, `src/solver/probe_system.jl` (3 hunks); merged as is:
`src/fem/fem.jl` (6-point triangle rule, used only by the release's pressure recovery),
`src/fem/meshes/mesh_structured.jl` (a2e4751, structured cylinder side faces), `test/probe_test.jl` (+145, release
tests). Its `probe_sensitivity.jl` round-off stop (c6185d5) is LSC's b4bc9cf: take LSC's side if git asks.

- [ ] **Step 1:** `git merge --no-ff origin/features/probe_node_release`.
- [ ] **Step 2:** Resolve `simulate_probe`'s docstring: LSC's fold rule ("a fold (det J changing sign at a quadrature
  point, or a non-finite node) is an error, an element inverted at a node only is counted") plus the branch's
  release paragraph; the result returns BOTH `node_inversions` and `released`; `release=false` stays the default.
  Check that the fold check code is LSC's (`_check_folds` at quadrature points), not the branch's node rule.
- [ ] **Step 3: test** (probe_test.jl, "structured cylinder side faces"): the Hex2 structured cylinder of
  `def_problem(Cylinder(25.0, 40.0), 6, …, :Hex, …; GMESH_MESH=false)` (the default is Gmsh) has
  `size(mesh_u.IEN_sides, 1) == 9`, `size(mesh_u.IEN_sides, 2) > 0`, every node of every side face at
  `hypot(x, y) ≈ 25` (rtol 1e-9) at t = 0, and every face's corner normal pointing away from the axis.
- [ ] **Step 4: test** ("release off is the line's probe"): a `:cyl_tet` sphere_R25 run with `release=false`
  returns `released == [Int[] for _ in 1:n]` and the same `node_inversions` as the reference run.
- [ ] **Step 5:** `Pkg.test()` (the branch's release tests included); reference runs: every Tet and `:box_hex` case
  exact (`meshgrid_cuboid` drops its side faces, so a2e4751 does not reach boxes); the `:cyl_hex` case may change
  (slip now on side faces): record the change in memory.md.
- [ ] **Step 6:** Commit the merge.

### Task 4: Contact output in src/io (one writer for plate and probe runs)

**Files:** Create `src/io/contact_output.jl` (included after `src/solver/probe_system.jl`; exports in
`src/smearFEM.jl`); move `_TET_FACES6`, `_HEX_FACE_CORNERS`, `_element_faces`, `_boundary_faces` from
`src/optimization/node_normals.jl` to `src/fem/meshes/mesh_faces.jl` (included before io and solver files); make
`_tet_boundary_paths` (plotting.jl) use `_boundary_faces`. `_TET_FACES` stays until Task 5 removes its last user
(`_boundary_tri6`). Test: new testset in
`test/probe_stress_test.jl` (reuses `_stress_run`).

**Interfaces (Produces):**
- `contact_join_steps(res, nnodes::Int) -> Vector{Int}`: per node, the step after which it is in contact (0 from the
  start, -1 never), from `res.contact_history` and `res.contact_nodes`.
- `contact_surface(mdl::Stokes, in_contact::AbstractVector{Bool}) -> Matrix{Int}`: the columns of
  `_contact_pool(mdl)[1]` whose nodes are all in contact (= the solver's slip faces), in VTK node order.
- `write_contact_series(dir::String, mdl::Stokes, pos3D, join_steps::Vector{Int}; dt::Real) -> String`: writes
  `dir/vtkFiles/contact.pvd` (faces; cell data `joined`) and `contact_nodes.pvd` (points; point data `joined`),
  entry i = 1..length(pos3D) on `pos3D[i]`, in contact iff `0 <= join_steps[k] < i`, field data `t_s = (i - 1) dt`,
  collection time i - 1 (= `write_stokes_scene`'s axis). Returns the contact.pvd path. VTK cells by face size: 3
  triangle, 6 quadratic triangle, 4 quad, 9 biquadratic quad.

- [ ] **Step 1: failing tests** ("contact output"):
  - `contact_join_steps((; contact_history=[[1, 2], [1, 2, 5], [1, 2, 5, 7]], contact_nodes=[1, 2, 5, 7, 9]), 10)
    == [0, 0, -1, -1, 1, -1, 2, -1, 3, -1]`.
  - For `:cyl_tet`, `:cyl_hex`, `:blob_dome` (sphere_R25, z_xy10, 3 steps): the top-face columns of
    `contact_surface(model, in_end)` equal `model.mesh_u.IEN_top[:, res.faces]`, with
    `in_end = falses(model.mesh_u.nNodes); in_end[res.contact_nodes] .= true`.
  - VTK order at t = 0, every pool face: each mid-node is nearer the midpoint of its own edge (VTK: 6-node
    (1,2),(2,3),(3,1); 9-node (1,2),(2,3),(3,4),(4,1), node 9 the face centre) than the midpoint of any other edge.
  - `write_contact_series` into `mktempdir()` for the `:cyl_tet` run with `res.pos3D[1:end-1]`: files
    `contact_1.vtu … contact_3.vtu`; the `NumberOfCells` in `contact_3.vtu`'s XML header equals
    `size(contact_surface(model, in_3), 2)`; `NumberOfPoints` of `contact_nodes_1.vtu` equals
    `count(==(0), join_steps)`.
- [ ] **Step 2:** Run them: fail (functions not defined).
- [ ] **Step 3:** Implement. VTK order from the reference geometry (`mesh_x.initial_state`): corners stay first,
  mid-nodes sorted by the edge whose midpoint is nearest; one permutation per face, computed once per call.
- [ ] **Step 4:** Tests pass; `Pkg.test()`; reference runs exact (no solver change).
- [ ] **Step 5:** Commit.

### Task 5: Experiment glue on the shared writer

**Files:** Create `experiments/stokes/paper1_cases.jl` (`PAPER1 = (r=25.0, h=40.0, η=100.0, β=100.0, F=9518.61,
dt=0.1, a0=10.0)`, `PAPER1_SLIP` moved from single_simulation.jl, `f_ext(β)` = lookup in it) and
`experiments/stokes/probe_runs.jl`; modify `probe_sizes.jl`, `probe_meshes.jl` (includes `paper1_cases.jl`), `probe_stress.jl`,
`levelset_contact_squeeze.jl`, `single_simulation.jl`, `test/probe_stress_test.jl` and
`experiments/integration/reference_runs.jl` (`PM`/`PS` → `PAPER1`).

**Interfaces (Produces, in probe_runs.jl):**
- `run_until_fold(build::Function, probe, n::Int) -> (; model, scene, res, x_p, d0, t, n_fold)`: `build(n) ->
  (model, scene, x_p, d0)`, `t` the `simulate_probe` time; on "folded at step k" with k > 2 it rebuilds with k - 1 steps and runs once more (`n_fold = k`), else
  rethrows; `n_fold = nothing` when no fold. Replaces `run_case` (probe_sizes) and the loop in `one_run`.
- `write_probe_run(dir, model, res; dt, probe, R) -> String`: probe_sizes' CSVs (time column) +
  `contact_joined_after.csv` (name and (node, step) format kept, so `compare_runs` and the GIF read it unchanged) + `write_stokes_scene` + `write_contact_series` + `probe.pvd` (flat probe = square).
- `contact_gif(file, model, pos3D, join_steps; dt, probe_position, R=nothing, title="", inversions=nothing,
  views=(:oblique, :section), duration=10.0, fps=20) -> String`: merges `contact_gif` and `case_gif`; Tet only
  (`ArgumentError` otherwise); `views` ⊆ (:oblique, :above, :section); levelset runs pass `(:oblique, :above)`.
- `contact_surface_gif(run_dir, out_gif; duration=10.0, pvbatch="/opt/ParaView/bin/pvbatch") -> String` (moved).
- `setup(mesh, probe, R, n, frac; control=_CTL3, centre=nothing)` in probe_meshes.jl replaces `build_case`
  (probe_sizes passes `control=["force", "velocity", "velocity"]`, `centre=offset`, so its runs stay identical).

- [ ] **Step 1:** Before: run on the Task 4 commit `probe_sizes.main(; out=$A/sizes, sim_time=1.0, gifs=false,
  only=["flat", "sphere_R25", "sphere_R25_offcentre_x10"])` and `stress_main(; out=$A/stress, steps=3, fd=false,
  meshes=[:cyl_tet, :box_hex, :blob_dome], parts=(:matrix, :slip))`.
- [ ] **Step 2:** Implement the files above; delete nothing: replaced functions go away inside the edited files
  (git keeps them), no file leaves the repo. `levelset_contact_squeeze.jl` keeps its `write_sim_data`-layout
  extras (h.csv, node_points, …) on top of `write_probe_run`; its readers take column 2 of the time-column CSVs;
  new `_complete_levelset(dir, steps)` = `_complete` and `vtkFiles/contact_nodes.pvd` exists, used only by
  `run_levelset` (`run_case` keeps `_complete` for the plate folder). Removed from the script: `_boundary_tri6`,
  `contact_vtk` (`contact_vtks` now calls `write_contact_series` on each run's node_points), `contact_gif` (shared
  one); then `_TET_FACES` goes from plotting.jl. Default output roots via `resolve_data_path`
  (`experiments/sim_data/probe_sizes`, `…/probe_stress`).
- [ ] **Step 3:** After: same runs into `$B` (blob meshes pinned as in Task 0); every CSV identical except the
  `run_s` timing column of summary/stress/slip and the `vtkFiles/contact*` files (compare with the column dropped). `julia test/probe_stress_test.jl`: passes.
- [ ] **Step 4:** Levelset smoke run (Review Focus 4): `paper1_slip(; sim_time=1.0)` then `main(; sim_time=1.0)`
  under a scratch `SMEAR_DATA_DIR` with the TFEM ground truth linked in, once into a folder holding an old-format
  run: it reruns (log line "Level-set run complete … reusing" absent) and `compare_runs` writes its figures;
  then `contact_gifs(; sim_time=1.0)` and `contact_vtks(; sim_time=1.0)` run through.
- [ ] **Step 5:** Commit.

### Task 6: One set of ParaView views

**Files:** modify `contact_surface_view.py` (show `probe.pvd`, drop the plate-outline guess at the contact nodes'
height), `probe_view.py` and `probe_render.py` (red points from `contact_nodes.pvd`, no `in_contact` threshold).

- [ ] **Step 1:** Render one probe case and one levelset case with `pvbatch --force-offscreen-rendering
  contact_surface_view.py …` (unsandboxed) and `python3 probe_render.py <case> --frames 10`.
- [ ] **Step 2 (Review Focus 5):** frame count = entries in contact.pvd = rows of `contact_count.csv`; the title's
  contact count at the last frame = the last row. Look at the last PNG of each.
- [ ] **Step 3:** Commit.

### Task 7: Land

- [ ] **Step 1:** Update `claud_docs/CLAUDE.md`: one "current state" section replacing the per-branch sections the
  merge made true; memory.md: the integration entry (reference-run results, test counts). Commit + push.
- [ ] **Step 2:** `Pkg.test()` full; `gh workflow run CI.yml --ref features/integration` (push first); green on
  ubuntu/macOS/windows (macOS = the UMFPACK path).
- [ ] **Step 3:** Level 2 review (`code-milestone-reviewer`) of `features/level_set_contact..features/integration`
  with this plan; at most 3 fix rounds.
- [ ] **Step 4:** With the owner's go: `git push origin features/integration:features/volume_update` (a
  fast-forward; refuse if not) and point the local branch there.
- [ ] **Step 5:** D6: `git tag archive/<name> <tip>` for the pre-squash and merged branches; push the tags with
  the owner's go. No branch deleted.

### Follow-ups (own plans, after this one)

- step-cost rebased onto the integrated line (D3): squash its `fixup!` commits, resolve the `SqueezeSystem` field
  list (keep `nplate`), re-run its accuracy and timing scripts, including UMFPACK.
- Probe model and fold-check unification (D5): `SampledProbe(points, normals) <: AbstractProbe` so `volume_update!`
  and `simulate_probe` take the same probes; the owner's fold rule as one function, together with the pending
  `safe_move!` plan.
- Turning contact release on: owner's call after the merge (it is in the code, off by default).
