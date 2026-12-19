# Plan and handoff: merge `features/gripper_letters` into `features/integration` (2026-12-19)

Owner, 2026-12-19: "All the code was merged at features/integration branch check how the letter simulations merge
with it. The planner is not important." Then: "Make a plan and handoff doc and push".

Status: **checked by a trial merge, not merged.** Nothing has been pushed to `features/integration`. This document is
on `features/gripper_letters`. The trial ran in a temporary worktree on `origin/features/integration` 605a0e7;
the merge was aborted and the worktree removed.

## 1. Where the two lines stand

- `features/integration` (605a0e7) holds `level_set_contact`, `occlusion-fill`, `probe_node_release` (release off by
  default) and the review clean-ups (`contact_output.jl`, `mesh_faces.jl`, `paper1_cases.jl`, `probe_runs.jl`,
  `move_to_trash`). Its notes: `claud_docs/CLAUDE.md` "Current state: the integrated line"; its plan:
  `claud_docs/plans/2026-12-18-smearfem-integration.md`.
- `features/gripper_letters` (29c2b5a) branched from 598b060 (the stress-test commit on `level_set_contact`): 35
  commits ahead of that base, integration is 101 ahead. **None of the gripper code is in integration**:
  `RoundedBoxProbe`, `simulate_probes`, `reuse_analysis`, `_far_from_probe`, table contact are all missing there.

What the gripper branch adds:

| area | files | content |
|---|---|---|
| library | `src/solver/probe.jl` (+51) | `RoundedBoxProbe(half, radius; yaw)` (finger), `_far_from_probe` |
| library | `src/solver/probe_system.jl` (+349/−33) | `ProbeSystem` with N probes (`owner` per candidate, G/Z with 3N columns; N = 1 bit-identical), `simulate_probes(...; probe_velocity, table_contact, on_fold, stop_quality, reuse_analysis)`, typed system build (threaded), `_analysis_values` |
| library | `src/solver/sparse_lu.jl` (+17) | Pardiso analysis reuse (`fresh` flag) |
| library | `src/smearFEM.jl` | exports `RoundedBoxProbe`, `simulate_probes` |
| tests | `test/probe_fingers_test.jl` (50), `test/gripper_letters_test.jl`, `runtests.jl` | N probes, rounded box, pinch + remesh |
| experiments | `experiments/stokes/field_models.jl` (new), `probe_meshes.jl` | blob/field Stokes models moved into `field_models.jl` (`sd_field`, `field_stokes`, `probe_scene`) |
| experiments | `experiments/stokes/gripper/` | the letters demo (README there): `gripper.jl`, `remesh.jl`, `outline.jl`, `planner.jl`, `views.jl`, `xmas.jl`, renders, `results/` |

## 2. Trial merge result (`git merge --no-commit features/gripper_letters` on 605a0e7)

Everything else merges cleanly (src/smearFEM.jl, runtests.jl, CLAUDE.md auto-merge). Three conflicts:

1. **`src/solver/probe_system.jl`, one hunk in the one-probe `_update_contact!`.** Integration renamed `grew` →
   `changed` (the release rule can shrink the set); the gripper added `sys.owner[k] = 1`. Resolution: keep
   integration's body and add the owner line:
   ```julia
   if !sys.active[k] && !held[k] && _probe_distance(probe, X, node, x_p) < -tolL
       sys.active[k] = true
       sys.owner[k] = 1
       changed = true
   end
   ```
   The N-probe `_update_contact!` (gripper) has no release and keeps `grew`: fine, it is a separate method.
2. **`experiments/stokes/probe_meshes.jl`.** Integration still defines `_blob_field`, `blob_stokes` and
   `probe_scene` in the file; the gripper moved them to `field_models.jl` and left
   `blob_stokes(name, elem_size, η; Δ) = field_stokes(sd_field(BLOBS[name]; Δ)...; elem_size, η)`. Resolution: take
   the gripper side (one definition of `probe_scene`, in `field_models.jl`), check that `probe_meshes.jl` includes
   `field_models.jl`, and that integration's newer callers (`setup`, `with_slip`, `PAPER1` from `paper1_cases.jl`)
   still work (`probe_meshes.jl` already includes `field_models.jl` on the gripper side). Check `blob_stokes(...; out_dir)`: integration's version takes `out_dir` (pins Gmsh's folder); the
   gripper's one-liner does not, so pass `mesh_kw...` through or add `out_dir` back.
3. **`claud_docs/memory.md`.** Both appended entries: keep both, integration's first, then the gripper's 2026-12-18
   entries.

## 3. Risks to check after the merge (not visible as conflicts)

- **Release × N probes.** Integration's release path (`_update_contact!(...; release)`,
  `_recovered_contact_pressure`, `simulate_probe(...; release=true)`) was written for the one-probe system before the
  `owner` field existed. With N = 1 `owner` is always 1, so `simulate_probe` should stay bit-identical; check it with
  `release=false` and `release=true` against integration's own tests. `simulate_probes` has no release (owner: release
  is not the focus; the gripper scenarios never retract).
- **Typed system build.** The gripper typed `_probe_system`'s build (8.7 → 1.9 s); integration may have touched the
  same functions (topology assertion `_assert_topology_unchanged`). The auto-merge put both in; check
  `simulate_probe` on a filled mesh still refuses as before.
- **`reuse_analysis` and release.** Analysis reuse assumes the set only grows (`_analysis_values` treats inactive
  candidates as active). It is opt-in and only `simulate_probes` uses it; do not combine it with release.
- **Experiment refactors.** Integration moved probe runs into `probe_runs.jl` (`run_until_fold`, `write_probe_run`)
  and contact output into `src/io/contact_output.jl`. The gripper scripts use neither (they write their own series in
  `views.jl`), so they should run unchanged; the gripper's `views.jl` may later move to `write_contact_series`.
- **Output paths.** Integration writes to `resolve_data_path(...)`, never `/home/user/...`; `xmas.jl`'s default `out`
  is `/home/user/gripper_letters`: change it to `resolve_data_path("experiments/sim_data/gripper_letters")`.
  Integration's scripts never `rm` a case folder (`move_to_trash`); the gripper scripts delete nothing (checked).

## 4. Plan (the planner itself is not needed: test the pinch simulation)

1. Branch `features/integration_gripper` from `origin/features/integration`; merge `features/gripper_letters`;
   resolve the three conflicts as in §2; commit the merge.
2. Library checks:
   - `include("test/probe_test.jl")` (integration's count, with its known immersed-sphere failure) and the release
     tests: unchanged counts.
   - `include("test/probe_fingers_test.jl")` (50) and `include("test/gripper_letters_test.jl")`.
   - `simulate_probe` = `simulate_probes` with N = 1 bit-identical (a test in probe_fingers_test.jl does this).
3. Letter simulations without the planner: one pinch on the plant mesh with remesh while deforming
   (`experiments/stokes/gripper/spike.jl`, case (a) centred θ = 0, d = 6), and replay of a committed motion
   (`results/M/motions.csv`, 3 pinches, `run_pinch` with the plan's θ, s, d) to compare the final IoU with the
   recorded 0.825 (Gmsh's in-process API gives a different mesh each call: expect agreement to ~1e-2, not exact).
4. `experiments/stokes/probe_stress.jl --steps=4` smoke run (uses `probe_meshes.jl` / `field_models.jl` after the
   conflict-2 resolution) and `levelset_contact_squeeze.jl` (uses `PAPER1`).
5. Full `Pkg.test()`; compare with integration's 103997 pass / 9 fail / 1 error (the same known failures).
6. Notes: merge the gripper section of `claud_docs/CLAUDE.md` into "Current state" (one line: gripper merged), change
   `xmas.jl`'s default output path, push `features/integration_gripper`, and ask the owner before fast-forwarding
   `features/integration`.

## 5. Handoff

- Run long jobs with `setsid nohup` and keep the session busy: the cloud container restarts when idle and kills
  background runs. Julia's log file is empty until the process exits.
- Rendering needs `pip install vtk` + libosmesa (offscreen); integration's notes prefer `/opt/ParaView/bin/pvpython`
  on the lab machine.
- Results of the letters (for comparison after the merge): X 7 pinches 0.797, dash 12 → 0.945, M 3 → 0.825,
  A 12 → 0.874, S (cylinder) 12 → 0.819; motions and plans in `experiments/stokes/gripper/results/`.
- Per pinch on the plant: ~0.65 s Pardiso factorization per step at 60k unknowns; one pinch 20–30 s plus remeshes.
