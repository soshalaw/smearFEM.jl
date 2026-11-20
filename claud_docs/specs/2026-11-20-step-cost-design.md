# Faster squeeze steps without losing accuracy — design

2026-11-20. Status: for the owner's approval (builder check done; its one question answered). Measurements: `claud_docs/memory.md` "2026-11-20 (evening)";
scripts and logs: `claud_docs/realtime/step_cost_2026-11-20/`.

## Intent

The forward Stokes simulation (`simulate`, force control, **with sensitivities**) has to run at 30–50 Hz: the
typical step under 20 ms, every step under 33 ms (owner's choice "(a)"). A later project sets the mesh's node
count per shape from that budget; this one makes each step cheaper first, so the budget does not have to come from
coarser meshes.

Owner's conditions:
- **Accuracy is not affected.** A change that only reorganises arithmetic gives the same results; a change in how
  the linear system is solved still meets today's tolerances (`STATE_TOL` 1e-9, `SENS_TOL` 1e-8, relative
  residuals). These tolerances bound each step's residual, not how far results drift over hundreds of steps,
  so agreement with today's results is judged as the October real-time work judged it
  (`realtime_solver_plan.md`, acceptance): **state outputs within 1e-8 relative, sensitivity outputs within 1e-6**
  (October measured 3.7e-9 / 2.7e-9 on a 40-step benchmark; the "UMFPACK backend" test, which also corrects against
  another factorization, holds sensitivities to 1e-6). Owner, 2026-11-20: this bar ("go ahead with what you
  picked"). No change to the discretisation.
- **The owner must be able to read and understand the code** (see "Readability").

## Where a step's time goes today

Carreau/5 step-0 observed mesh, conformed, 6.667 mm: 2900 P2 nodes, 8579 unknowns. 535 steps, sensitivities on,
16 threads, i7-11800H. Median step 17.1 ms:

| part | median | share | notes |
|---|---|---|---|
| solve (`_lagged_solve!`) | 9.0 ms | 53 % | 1 refinement round per step; two Pardiso solves (state, sensitivity) |
| assembly (`_assemble_squeeze_system!`) | 4.1 ms | 22 % | |
| `mesh_volume` + `mesh_quality` | 3.6 ms | 23 % | 2.95 MB allocated per step: `det` of a 3×3 `Matrix` factorises and allocates |

- Every ~25 steps the factorization goes stale (`_stale`, ρ > 0.05) and the next step refactorizes before solving:
  21 times per run, those steps 33–35 ms.
- Garbage collection: ~12 pauses per run, up to 75–80 ms, driven by the 3.4 MB allocated per step (2.95 MB of it the
  two diagnostics).
- Of the 17–23 steps over 33 ms: 10–17 are refactorizations, 5–7 GC.
- In isolation the parts run twice as fast (assembly 1.8 ms, solve pair 4.0 ms): the element matrices (13 MB), K
  (11 MB) and the Pardiso factor (20 MB) do not fit the 24 MB cache together. Thread count (8 vs 16) and MKL's spin
  time (`KMP_BLOCKTIME=0`) made no difference.

## Goals

1. Diagnostics (`mesh_volume`, `mesh_quality`) stay on every step but stop costing ~3.6 ms and ~3 MB per step.
2. The state and sensitivity solves of a refinement round go to Pardiso as one call with two right-hand sides.
3. A stale factorization is replaced in the background, so no steady step waits ~15 ms for a refactorization.
4. Expected (estimates from the measurements, to be checked): median step ~17 → ~12–13 ms on the case above, and
   most of the steps over 33 ms gone.

## Non-goals

- The node-count rule per shape (next project).
- Adding element matrices straight into K (memory −13 MB; gain uncertain) and single-precision factorization
  (approach C): later prototypes, measured against this project's result.
- Any change to the discretisation: element type, model reduction, coarser meshes.
- Step 1's factorization (the setup of each `simulate` call), GC tuning beyond removing the allocations, the UMFPACK
  path (stays as it is: its lock makes factorization and solves exclusive).

## Anti-goals

- Results that depend on timing (which thread finished first). Two runs must stay bit-identical, as
  `"repeatable and prediction-only"` tests today.
- Concurrency the owner cannot follow: no lock-free tricks, no hidden global state.

## Approaches considered

- **A. Same-arithmetic changes only** (goals 1, 2). Results the same; the refactorization spikes stay.
- **B. A plus the background refactorization** (goal 3). Results within tolerance of today's, not identical: the
  factorization the refinement corrects against changes. **Picked by the owner** ("I say B as well"): it removes
  most steps over 33 ms, which A cannot.
- **C. B plus a single-precision factorization** with the existing double-precision refinement: halves the factor,
  but extra rounds may eat the gain; prototype first. Not now.

## The three changes

### 1. Diagnostics without allocation (`src/solver/stokes_solver.jl`)

Replace `det(Jac)` in `mesh_volume` and `mesh_quality` with a written-out 3×3 determinant (a small helper with a
one-line reason). Measured on the 2900-node mesh: `mesh_volume` 1.6 → 0.42 ms, 1.4 MB → 0 allocated, value
bit-identical. `mesh_quality` uses the same determinant; expect the same. Nothing else changes: same functions, same
outputs, every step.

### 2. Both solves in one Pardiso call (`src/solver/sparse_lu.jl`)

`_solve_pair!(x, y, f::_Pardiso, b, c)` makes one `pardiso` call with an n×2 right-hand side instead of two calls.
Measured in isolation: 4.0 → 2.8 ms. Like the single solve, it goes through fixed buffers in `_Pardiso` (an n×2
pair), because MKL's results depend on the alignment of its arguments. The UMFPACK method stays as it is.
The two columns need not be bit-identical to two separate solves (MKL may block the work differently); the
refinement loop's residual check is what guarantees the tolerance, as now.

### 3. Background refactorization (`src/solver/squeeze_system.jl`, `sparse_lu.jl`)

Today (Pardiso): when a refinement round shows the factorization is stale, `sys.stale` is set and the **next** step
refactorizes K before solving (~15 ms on that step).

New: two Pardiso factorizations per `SqueezeSystem` — the one the solves use (`lu`) and a spare. When the next step
finds `sys.stale`:

1. Copy K's values into the spare's matrix, on the main thread (K is overwritten by the next assembly).
2. Start the spare's numeric factorization as a task (`Threads.@spawn`); remember the step at which it will be
   swapped in: the current step + L, and the viscosity K was assembled at.
3. Solve this step and the next L − 1 steps with the old factorization (refinement may need a round or two more).
4. At the start of step current + L: wait for the task (blocks only if it is not done), swap the two
   factorizations, set `η_factor` and the age counter for the new one.

```
step  k        k+1      k+2      k+3 = k+L
      stale -> copy K_k, start factorizing in the background
      solve with old F  solve with old F  wait, swap: solve with F(K_k)
```

Rules that keep it simple and deterministic:
- When the swap happens depends only on step counts and the data-driven staleness test — never on when the task
  finishes. If the task is late, the swap step waits for it.
- The emergency path stays synchronous: `_refactor_now` (ρ > 0.5, or `max_rounds`) refactorizes `lu` in place, as
  today. If a background factorization is pending then, wait for it and discard it.
- Each `simulate` call starts clean: step 1 refactorizes synchronously, as today, after waiting for and discarding
  anything pending from an earlier call (results never depend on earlier calls).
- UMFPACK: no spare; the synchronous path as today.
- L is `[not decided]`, start at 3 (a factorization takes ~15 ms alone, longer next to the running steps); the
  timing check decides.

Memory: a second factor (+~20 MB on the 2900-node mesh).

## Readability (owner's condition)

- Plain functions with descriptive names, each doing one thing: e.g. `_start_background_refactor!(sys)`,
  `_swap_in_background_factor!(sys)`; the step loop reads as the timeline above.
- The timeline sketch goes in the docstring of the function that starts it.
- New `SqueezeSystem` fields get a short comment each, like the existing ones.
- Comments say why, briefly. No macros beyond `Threads.@spawn` / `fetch` (or `wait`), no metaprogramming.
- The owner reviews the diff before it is committed.

## Accuracy and determinism checks

- Diagnostics and two-RHS solve: values against today's (diagnostics ≤ 1e-14 relative; solves: residuals ≤ 1e-12
  relative and equal to two single solves within 1e-12).
- Whole runs: Carreau/5 (535 steps, sensitivities on) against today's code: h(t) and node positions within 1e-8
  relative, their sensitivities within 1e-6; h(end) − GT unchanged (+0.473 mm on the conformed mesh). Two runs
  bit-identical. "Relative" is norm-wise per output and time step, as the existing `≈` tests (builder's call: early
  sensitivities are near zero, so element by element would be far stricter).
- Test suite: `squeeze system`, `testing the stokes model`, `stokes optimization sensitivities` and the rest stay
  green (98 250 + the 5 known failures).
- Timing (script, not a test): the phase breakdown above, before and after; median, p95, steps over 20 / 33 ms.

## Tests (to be proposed in detail and approved before they are written)

- Diagnostics: same values as the `LinearAlgebra.det` version; allocation per call below a small bound (fails today:
  1.4–1.5 MB).
- Two-RHS solve: residuals, agreement with two single solves, repeatable.
- Background refactorization: a run long enough to go stale (the existing squeeze test model runs 10 steps; a longer
  one or a forced stale flag — builder's call) agrees with the synchronous path (positions 1e-8, sensitivities
  1e-6) and is bit-identical
  between two runs; no synchronous refactorization after step 1 on that run unless the emergency path fires.
  Comparing with the synchronous path needs a way to run it: a `SqueezeSystem` field that turns the background
  path off, with a comment.

## Constraints

- The pending work is committed first (owner, 2026-11-20): edae255 (9 Nov, mesh quality), a033559 (13 Nov, field
  work), 3242529 (19–20 Nov, observed meshers), so this project's diff stands alone. Not pushed.
- Plan first; tests proposed before they are written; new tunables marked `[not decided]`; nothing pushed without
  asking; no attribution lines in commits.

## Left to the builder

- Names, the exact new fields, where the swap check sits in `_lagged_solve!` (or just before it in `simulate`).
- How the test forces staleness.
- Whether the spare uses the same MKL thread count as `lu` (bit-reproducibility needs it fixed per factorization).
- Verifying that two Pardiso handles may factorize and solve concurrently from two threads (oneMKL documentation,
  plus a test: a factorization made in the background gives bit-identical solves to one made in the foreground).
