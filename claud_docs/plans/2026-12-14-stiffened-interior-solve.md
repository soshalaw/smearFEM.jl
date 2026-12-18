# Stiffened interior solve + Gmsh trigger, limiter off (owner, 2026-12-14) — plan, awaiting approval

Owner (2026-12-14): the quality stack (curving limiter, monitor + Laplacian smoothing, sliver flips) is too many
minor fixes; wanted: fill -> quality-aware interior solve -> if any element's Jacobian quality < threshold, remesh
the interior (surface kept). Evidence: `smear-modules/reports/Quality aware mesh motion Tet10.md`.

Scope: stage A only (build the stiffening, switch the limiter off, replay). Stages B-D are decisions after the
replay and get their own plan. No code is deleted: the limiter, monitor and flips stay, unused on this path, until
the owner decides from the replay.

## Stage A — what changes

### A1. Jacobian-based stiffening of the interior solve
- `_assemble!(sys, X, IEN, λ, μ, β; sensitivities=false, elem_scale=nothing)` (src/solver/elastic_system.jl):
  new optional `elem_scale::Union{Nothing,Vector{Float64}}`; when given, element e's matrix `sys.Ke[:, e]`
  (and `Ke_L`) is multiplied by `elem_scale[e]` before the gather. `nothing` = today's code path, unchanged.
  The squeeze solver never passes it, so the physical model is untouched.
- `_stiffening_scale(X, IEN, G14, χ; cap=1e4) -> Vector{Float64}` (new, src/optimization/volume_fill.jl):
  per element `r_e` = a size-free measure from det J at the 14 points (reuses `_jacobian_det_norm`; Jacobian is the
  only quality measure), factor `clamp(r_e^(-χ), 1, cap)`; `r_e <= 0` or not finite (already inverted) -> `cap`.
  Never softens an element below its plain stiffness, never NaN. One scalar per element, no extra solve.
  **Decision S (owner): which `r_e`** (review round 1: raw det J against a global median ranks elements by SIZE,
  stiffens small healthy elements and softens large crushed ones, and the Gmsh remesh changes sizes):
  - (a) literature form: `Jmin_e / median_e Jmin` at the current nodes (Stein 2004). Size-dependent.
  - (b) REJECTED (owner, 2026-12-14): volume kept, det J now / det J at step 0. The material is assumed
    compressible, so a real compression lowers it too; it cannot tell physical volume change from distortion.
  - (c) **recommended**: shape, the signed 14-point mean ratio 3 det J^(2/3) / ‖J‖²_F, worst point of the element
    (the trigger's measure). Invariant to uniform scaling, so neither element size nor a uniform volume change
    moves it; it drops only when the element distorts (a thinning tet). Cost: elements poor from the start are
    stiffened a little (mesh_a's worst at step 0 is 0.347: at most ~8x at χ = 2).
  The replay runs (c) at every χ and (a) at the best χ as the literature baseline.
  Why the element's minimum and not a per-quadrature-point weight: one factor per element fits the existing
  threaded element loop without touching `_element_matrices!`; the minimum over the 14 points sees mid-edge
  thinning that a corner volume would miss.
- `_prescribed_system(mdl, fixed; β_table, χ=0.0)` and `_interior_solver(...; χ=0.0)` pass it through; scale
  computed at the step-start nodes (the same nodes the system is assembled at today).
- `volume_update!(...; stiffen::Real=0.0, stiffen_measure=:shape)` -> `χ` and the measure ((c) `:shape`, (a)
  `:global`). `[not decided]` default 0.0 (today's behaviour) until the replay picks a value.
  Applies to `interior=:elastic` only (`:poisson` throws if `stiffen > 0`); `stiffen > 0` needs a Tet10 mesh
  (`size(IEN, 1) == 10` checked at the entry, as the monitor does), `χ >= 0`.
- After the interior solve: `all(isfinite, u)` asserted (review: `_refined_solve!` reads a NaN residual as converged,
  elastic_system.jl:331-345).
- Pseudo-material stays ν = 0.3 (drivers' `lame_parameters(1.0, 0.3)`), inside the 0.3-0.45 the literature advises.

### A2. Limiter switch
- `volume_update!(...; curve_floor=nothing)` under `edges=:curved` skips `_limit_curving` (`curve.acted` empty,
  `curve.scale` all 1). Today `curve_floor` must be in (0, 1); `nothing` is the one new allowed value.
  Default stays 0.1 (limiter on) until the owner decides.
- Monitor: already off under `remesh=:gmsh`. Flips: not called (driver flag absent).

### A3. Driver
- `experiments/occlusion_fill/trace_fold.jl` (`replay_all`) and `classify_inversions.jl` (`classify_replay`,
  `classify_main`'s flag filter): flags `--stiffen=χ`, `--measure=shape|global`, `--no-limit`, `--nu=ν`
  (today ν is hard-coded 0.3 at trace_fold.jl:25, 166); new columns `scale_max`, `n_capped`, `fill_ms` (= `ms` minus
  `topology_seconds`, so remesh frequency does not hide in the fill's time). Existing columns kept.

## Stage A — tests (proposed; written only after approval)
New file `test/interior_stiffening_test.jl`, registered in `test/runtests.jl` (an explicit include list):
- S1 `elem_scale=nothing` and `elem_scale=ones` give the same K as today (≤ 1e-12 rel.), on mesh_a's step-0 Tet10;
  and `elem_scale=fill(2, ne)` gives exactly 2 K at β = 0 (so the scale provably reaches K).
- S2 `_stiffening_scale` (:shape): an element with worst mean ratio q gets q^(-χ); a uniformly scaled mesh (×2)
  and a uniformly compressed one (×0.8, a volume change without distortion) give the same factors; χ = 0 gives all
  ones; a fixture whose 14-point values differ within one element (so worst -> best changes the factor); a
  regular tet gets exactly 1. For :global: halving one element's det J gives 2^χ relative to the median.
- S3 an already inverted element gets `cap`; a mesh with MOST elements inverted (:global's median ≤ 0) still gives
  finite factors; the solve stays finite (no NaN/Inf); a Tet4 mesh with `stiffen > 0` throws `ArgumentError` at the
  entry.
- S4 behaviour: a hand-built two-layer Tet10 block, top face pressed down by most of the thin layer's height:
  the thin element's worst 14-point mean ratio after the solve is higher with χ = 2 than with χ = 0, and no
  element inverts at χ = 2.
- S5 interior displacement unchanged by a global scale of λ, μ with χ = 2 (only ratios matter).
Added to test/volume_fill_test.jl:
- S6 `edges=:curved, curve_floor=nothing`: limiter not called (`curve.acted` empty); `curve_floor=0.1` result
  identical to today's.
Mutation checks after: exponent sign flipped, cap removed, scale applied to the squeeze path, min -> max of the
14 points; each must make a test fail.

## Stage A — replay (the decision data)
STL path 15 mm, `:curved`, `remesh=:gmsh` (threshold 0.2 on the 14-point mean ratio), limiter off, no flips:
- doughs: 24 Nov (mesh_a, 196 steps) and dough_20112026 (mesh_a, 199 frames; a different trajectory);
- measure (c) `:shape`, χ ∈ {0, 1, 2, 3}: 8 runs; then at the best χ: measure (a) `:global` (2 runs) and
  ν = 0.45 (2 runs);
- report per run: steps with an inverted element (14 points), steps with a Bézier-invalid element after the
  remesh, number of remeshes, class of what is left (A/B/C/D via classify_inversions.jl, now with the χ flags),
  `fill_ms` and remesh ms separately, median / p95 (best χ repeated 3x for spread). Compare with today's 126 / 5 / 29 and 185 / 0 / 39 (stated which fixes each
  had on).
- One extra run: the best χ with the limiter on, so the limiter's own share is visible.
Outputs: SSD `stl_dough_*/stiffen_20261214/`, CSVs + a short summary in memory.md and on the page.

## After stage A (each its own decision, not in this plan)
- B: substeps (2-4 solves per step, factors updated each) if inverted steps stay high.
- C: a local barrier pass on the flagged blob if B is not enough.
- D: class B (curved face over a thin tet): narrow mid-node rule / curve interior mid-nodes / accept and report.
  Note: the Stokes guard refuses a mesh after any topology change, not an inverted element; how Stokes behaves on
  an inverted element is unchecked.
- Removing the limiter, monitor and flips code: only once the owner picks from the replay.

## Risks
- No guarantee: stiffening delays inversion, it does not prevent it (report). The replay measures how much.
- Factors up to `cap` = 1e4 raise the condition number; `_refined_solve!` already refines; watch its warnings.
- `J0` = median makes factors depend on the mesh's element size spread; a graded mesh would stiffen its small
  elements (the graded mesh was dropped 2026-12-11).
- Builds on daacc83 (Gmsh remesh, WIP, not yet Level-1 reviewed): the stage-A review covers both as one change.

## Review
Level 1 on this plan (opencode, Spike best-live), round 1: 7 issues (NaN median, no Tet10 check, size-dependent
det J, test file not registered, classify driver without χ/ν flags, two weak tests, ms mixing remesh time); all
taken in above, the size issue as decision S. Level 1 on the finished stage-A change as a whole.
