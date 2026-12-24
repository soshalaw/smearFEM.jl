# memory.md

Running log of what was built, decisions made and why, and non-obvious findings/gotchas hit
along the way. See `CLAUDE.md` for the current-state architecture summary; this file is the
history/reasoning behind it.

## 2026-09-14 — 2026-09-15: replicate-statistics review, verification plots, pooled stats

Started from a review of `src/analysis/statistical_analysis.jl`'s handling of physical vs.
synthetic post-analysis (`post_analysis_real`/`post_analysis_bulk`/`post_analysis_const` in
`experiments/model_optimization/test_opt_stokes.jl`), which surfaced an uncommitted fix already
in progress: `bias_vs_reference` and `normalized_replicate_stats` now degrade to `NaN`/zero at
`n=1` replicate instead of crashing on `TDist(0)`.

**Discussion → build arc:**
1. Walked through exactly what `replicate_stats(per_run_mean)` computes (mean/SD/CI of each
   replicate's own time-average) and confirmed it discards within-run temporal spread by
   construction — a replicate that oscillates and one that's flat report the same
   `per_run_mean`.
2. Built `_scalar_band!` + wired it into `_stat_fig` (test_opt_stokes.jl): overlays the reported
   scalar as a flat band on top of the existing runs + pointwise ribbon, so the collapsed number
   can be checked against the curves it came from. Iterated on it live against the physical
   (5 replicates) and synthetic/simulated (6 replicates each: constant-viscosity `sim_data`,
   bulk-viscosity `syn_data/Stokes`, bulk-viscosity `syn_data/Carreau`) result trees.
3. Added nested SD/CI bands (`bands=:sd`/`:ci`/`:both` on `_scalar_band!`), then a `ribbon=false`
   mode on `_stat_fig` producing a `*_scalar_only.pdf` companion next to every `*_ci.pdf` — runs
   + scalar band only, no pointwise ribbon, so a bad scalar can't hide behind an unrelated
   time-varying band.
4. **That companion plot caught a real bug**: `h_pred/h_gt` and `rel. error pred [%]` are `NaN`
   across the board for both bulk-viscosity trees (Carreau and Stokes), `n` inflated to
   `2×n_runs` in the CSV. Root cause: `_align_windowed` intentionally leaves ungapped time steps
   as `NaN`; `mean()`/`std()` on a series containing any `NaN` returns `NaN` for the whole
   cross-replicate summary. The pointwise ribbon never showed this — it's computed fresh
   per-window from raw columns, unaffected. Not fixed yet (see `CLAUDE.md` gotchas); physical
   data doesn't hit it, reason not chased down.
5. User pushed further: the per-run collapse itself was flagged as lossy ("I see the time
   averaging resulting in a lot of info being lost"). Added `pooled_stats` to
   `statistical_analysis.jl` — grand mean/SD/CI over every pooled `(time, replicate)` value
   directly, no per-run collapse. Confirmed concretely on physical data: `h_pred/h_m` pooled SD
   (0.0252) came out ~2.75× the old per-run-collapsed SD (0.0092), because the sawtooth dips
   right after each window restart were being smoothed away by time-averaging each run first.
   `h_est/h_m`, a steadier series, barely moved (0.0090 vs 0.0089). `_scalar_band!` now plots
   `st.pooled` instead of `st.mean`; `.mean`/`per_run_mean` kept untouched since
   `bias_vs_reference` genuinely needs one independent sample per replicate, not pooled
   autocorrelated points.
6. Wrote up the pooled-vs-per-run derivation as a standalone LaTeX note
   (`pooled_stats.tex`, compiled and verified — not checked into the repo, lives in the
   session's scratch dir) for potential reuse in the paper.

**Non-obvious findings:**
- CI half-width (`t_{n-1,0.975}·sd/√n`) is *wider* than ±1 SD at small `n` (e.g. `n=5`:
  `t₄/√5 ≈ 1.24`), not narrower — small-sample `t` correction outgrows the `√n` benefit. Only
  once `n ≳ 7` does CI become the tighter of the two. `_scalar_band!`'s nested-band ordering
  handles both regimes by comparing actual half-widths rather than assuming.
- Pooling recovers `Var_total = Var_within + Var_between` (law of total variance) in a balanced
  design, but the *CI* on the pooled mean still must divide by `√n_runs`, not `√n_obs` — time
  steps within a run are autocorrelated, not independent draws, so using the full pooled count
  would understate the CI by roughly `√n_steps`.

**Process note:** this session did a lot of implementation before checking whether `memory.md`
existed — it didn't. Retroactively backfilled from conversation history on 2026-09-15. Going
forward: update this file and `CLAUDE.md` after each meaningful change, not just at session end.
Set up a global Stop-hook (`~/.claude/hooks/memory-reminder.sh`, registered in
`~/.claude/settings.json`) that nudges via `systemMessage` when a project's source files are
newer than its `memory.md`/`CLAUDE.md` — non-blocking, applies to every project, not just this
one. Caught two real bugs while building it: (1) `stat -f`/`stat -c` portability — GNU `stat -f`
doesn't error on the wrong flag, it silently switches to filesystem-info mode and "succeeds"
with garbage, so a BSD-first fallback chain never reaches the correct GNU form; fixed by trying
GNU (`-c %Y`) first. (2) `CLAUDE.md` is itself gitignored in this repo (confirmed intentional by
the user) — `git status` has no tracked baseline to diff an ignored+untracked file against, so a
git-diff-based detector would never see a CLAUDE.md-only edit; the hook uses file mtime instead,
which works regardless of git-tracking state.

## 2026-09-16: `pooled_stats` corrected to a two-stage (per-run-then-pooled) computation

User feedback: the original `pooled_stats` (`std(vcat(series...))`, flattening every raw
`(time, replicate)` value into one sample) still quietly treated autocorrelated time steps
within a run as independent contributions to that sum-of-squares — the CI already accounted for
this (dividing by `√n_runs` not `√n_obs`), but the `sd` point estimate itself didn't.

Fixed by computing each replicate's own mean *and* SD first (`per_run_mean[i]`,
`per_run_sd[i]` — purely descriptive of one trajectory, no independence assumption needed for
that), then combining across the `R` replicates with the standard pooled-variance formula:
within-run variance = `Σ(Tᵢ-1)·per_run_sd[i]² / Σ(Tᵢ-1)` (properly weighted by each replicate's
own degrees of freedom), between-run variance = `var(per_run_mean)` (the same quantity
`replicate_stats(per_run_mean).sd²` already reports), `sd = √(within + between)`. Verified
against hand-computed toy data (two 3-point series, known within/between variance) — exact
match. `_scalar_band!`/`_stat_fig` needed no changes since `st.pooled`'s field names are
unchanged, only the internal computation.

Practical impact on this repo's data was small (physical `h_pred/h_m` pooled SD: 0.02517 → 0.02553,
`h_est/h_m`: 0.00902 → 0.00987) — the flattened approach was already a decent numerical
approximation at ~300 steps/run, but the two-stage version is the methodologically correct
decomposition rather than an approximation to it, and matters more for shorter series. All
three post-analysis trees (physical, constant-viscosity, both bulk-viscosity) re-ran clean with
no errors after the change.

## 2026-09-16: third approach (B) added; full A/B/C plot + CSV output, per-approach folders

Follow-on from the pooled-stats correction above. User pointed out `pooled_stats` (approach C)
still has a real conceptual gap: it collapses each replicate over *time* first, so it cannot
tell a pattern shared by every replicate (e.g. the window-restart sawtooth — a property of the
fitting method, identical across replicates) from genuine idiosyncratic noise. Added approach
B, `pointwise_pooled_stats`: collapse across *replicates* first, at each fixed time step (this
is exactly the ribbon's `pointwise_mean`/`pointwise_sd`), then pool those `T` estimates over
time. Anything identical across replicates at a given instant cancels out of the per-timestep
SD before time is ever touched, so B is unbiased for genuine cross-replicate disagreement
regardless of shared time-structure, where C is biased upward by exactly the variance of that
shared structure. Verified the derivation with a formal generative model
(`v_{i,t} = μ + f(t) + b_i + e_{i,t}`) — full writeup in `~/approaches_abc.md` (LaTeX source
also produced, not kept).

**Concrete result (physical data)**: C is 2.2–4.5× larger than B specifically on `..._pred`
quantities (`h_pred/h_m`, `rel. error pred [%]`, contour cost pred) — matches the sawtooth being
shared across replicates. `..._est` quantities keep A/B/C within ~10% of each other, consistent
with little shared time-structure there. This means the previous C-only headline number for
`h_pred/h_m` reproducibility (0.0255) was overstating irreproducibility by roughly 2× relative
to B (0.0119) — B is the number to use when the claim is about genuine run-to-run
reproducibility, not about single-run wander.

**Also cross-checked and corrected a colleague's draft formula** that looked like a genuine
"per-timestep-first" two-stage derivation but was algebraically identical (via the standard
one-way ANOVA sum-of-squares identity, Total SS = Within SS + Between SS) to flattening every
raw value and computing `std` with `RT-1` "degrees of freedom" — silently reintroducing the
autocorrelation problem the whole A/B/C exercise was meant to fix, if that `RT-1` were ever used
for an actual CI rather than just a descriptive point estimate.

**Implementation**: `approach_stats(st, :A|:B|:C)` is the one dispatch point for picking a field
off a `normalized_replicate_stats` result — nothing else should branch on field names directly.
`_scalar_band!` now takes the already-selected stat NamedTuple directly (was `st.pooled`
hardcoded). `_stat_fig` gained an `approach` kwarg. New call-site helpers
`_stat_fig_approaches`/`_write_approach_reports` write one self-contained `approach_<A|B|C>/`
folder per approach (plots + a CSV with mean/sd/ci_lo/ci_hi per quantity) under every existing
`plot_path_global`, for all four trees (physical, sim-constant, synthetic-bulk-Stokes,
synthetic-bulk-Carreau) — replacing the manually-duplicated `_ci`/`_scalar_only` call pairs at
every quantity across all three `post_analysis_*` functions. The older single combined CSV
(all approaches as rows of one file) is kept unchanged alongside the new per-approach ones.
Verified: toy-data exact match for B same as was done for C earlier; all four trees re-ran with
zero errors; spot-checked CSVs and rendered plots for physical data match the hand-computed
comparison table from the design discussion exactly.

## 2026-09-16: found and fixed a 5th tree silently skipped — `syn_data/.../constant`

User asked why `experiments/syn_data/optimization/Stokes/force/constant/Hex2_16/cylinder` (6
replicates, real data) wasn't among the four trees processed above. Root cause: `plot_results`'s
driver only ever pairs `data_type == "synthetic"` with `viscosity_type == "bulk_viscosity"` —
`("synthetic", "constant")` is never in its sweep, even though that exact key already exists in
`PLOT_PRESETS` (confirms it's a real, intended configuration, not something that was never meant
to exist). My `run_post_analysis_synthetic.jl` driver script inherited the same blind spot by
copying `plot_results`'s path logic instead of checking the filesystem directly.

Running `post_analysis_const` against it directly hit `@warn "No simulated contours, skipping"`
for all 6 replicates — `sim_data/<view>/2D_border_points_est/` doesn't exist there. Investigated
by diffing against the working `sim_data/.../constant` tree before touching anything:
- **Not a simple rename.** The old tree's contour data lives at the flat, unqualified
  `sim_data/2D_border_points/` (no `view_1/` nesting, no `_est` suffix) — a genuinely older,
  pre-multi-view directory layout, not just a differently-named copy of the same thing.
- **Not even a reshape.** Old format: one `x,y` pair per row, 60 rows. New format
  (`view_1/2D_border_points_est/`): two rows (all-x, all-y), 50 values each. The point *count*
  differs — the border-extraction algorithm itself changed, not just the serialization. A
  from-scratch conversion script would have to guess how to resample 60→50 points, i.e.
  fabricate data, not convert it. Declined to write that; flagged it and asked the user first
  rather than guessing.
- **The actual fix, once the user pushed on "what do we actually need":** the height/rel-error
  stats that feed A/B/C come *only* from `est_h.csv`/`gt_h.csv` (`push!(norm_est_runs, ...)`
  at test_opt_stokes.jl, `post_analysis_const`) — both present and correctly formatted in the
  old tree. `_get_borders`'s output (needing the missing/incompatible contour directory) is used
  *only* for the `contour_plt`/`contour_plt_zoom*` diagnostic plots, never for height stats.
  The early `continue`-on-missing-borders gate was strictly more conservative than necessary.
  Fixed by making border availability a `have_borders` flag rather than a hard skip: when false,
  the six border variables are set to `nothing` and every `contour_plt*` line that reads them is
  individually guarded (`have_borders && Plots.plot!(...)`); everything else (height stats, η/β
  plots, cost plots) proceeds unchanged. No data touched, no resampling guessed at.

Re-ran clean, zero errors. The tree now has full `approach_A/B/C` output — and a genuinely
useful result: `h_est/h_gt`'s C-SD (0.00775) is ~3.8× A's (0.00204), because every one of the 6
runs shows the same steady downward drift over the fit window (visible directly in the raw
curves) — another real instance of the shared-time-pattern effect the whole A/B/C framework
exists to separate out, on top of the sawtooth case found in the bulk-viscosity trees earlier.

## 2026-09-16: `post_analysis_const` was mislabeling ~83% of its data as "Estimation"

Investigated at user's request: does `replot`/`post_analysis_const` correctly separate
in-sample fit agreement from out-of-sample forward prediction for constant-viscosity trees, the
way `post_analysis_bulk`/`post_analysis_real` already do for windowed fits? Answer: no — traced
`optimize`'s `gt_viscosity_type == "constant"` branch (lines ~1226-1289) and confirmed
`fit_model` only ever sees observations from the first `sim_time_exp` seconds (`ObsDataList`
sliced to `_range`, line 1229-1232), but the final `est_h` is produced by re-simulating with the
*converged, fixed* `(η, β)` over the *full* ground-truth duration `sim_time_gt` (line 1236,
1280). Confirmed on disk: `est_h.csv` has 301 rows (≈30s at dt=0.1) while the fit only used the
first 51 (5s) — **~83% of every constant-viscosity `est_h` series is forward prediction, not
estimation**, but `post_analysis_const` pushed the whole thing into `norm_est_runs` unsplit.
(The plotting code already half-knew this — `h_norm_plot_5`/`rel_height_error_glob_plot_5` drew
a vline and "Prediction" arrow annotation at a hardcoded `x=5` — but the underlying replicate
stats never acted on it.)

**Fix**: added `norm_pred_runs`/`rel_err_pred_runs` (plain vectors, for
`normalized_replicate_stats`) and `norm_pred_segs`/`rel_err_pred_segs` (the `(range, values)`
segment format `_stat_fig` already supports for windowed prediction, reused here for a single
segment) to `post_analysis_const`. Split point computed properly (`n_est = round(Int, sim_time
/ t_steps) + 1`) rather than the pre-existing hardcoded `51` littered through the plotting code.
`height_stats`/`_stat_fig_approaches` calls extended to carry both groups, exactly mirroring
`post_analysis_bulk`'s Estimation/Prediction pattern, with `vlines=[sim_time_exp]` marking the
boundary. Scope: only the `noise_level == 0.0` branch pushes into these arrays at all (checked);
the noise-repeatability branch is a separate feature, untouched.

**Numbers moved substantially** — this was not cosmetic. Syn-constant `h_est/h_gt`: mean/SD
went from 0.9855±0.0078 (C, mixed) to a *tight* 0.9970±0.0018 once genuinely restricted to the
in-sample region; the previously-reported spread was almost entirely prediction-region drift.
`h_pred/h_gt` (now separated): 0.9832±0.0063. Sim-constant same pattern, smaller magnitude
(no rendering noise there). Re-ran both affected trees (sim-constant, syn-constant — the only
two using `post_analysis_const`) clean, zero errors; visually confirmed both plots now show a
narrow flat orange Estimation band up to the vline at 5s and a widening blue Prediction band
after it, matching the underlying per-run curves exactly.

Did not also fix `replot`'s single-experiment `h_plt`/`error_plt` (still one unsplit
"Estimation" label) — out of scope for this pass, which targeted the cross-replicate stat
plots specifically; worth the same split later if those per-experiment diagnostics matter.

## 2026-09-16: CLOSED — the long-standing `h_pred/h_gt` NaN bug in bulk-viscosity trees

Root cause found and fixed, resolving the bug flagged repeatedly since 2026-09-15
([[project_replicate_stats_verification]]). It was never about `_align_windowed`'s NaN gap
(that was a red herring — a real, separate, correct behavior). The actual cause:
`post_analysis_bulk`/`post_analysis_real`/`replot`'s windowed branches all do
`window_dirs = readdir(leaf.exp_path); for window_dir in window_dirs`, expecting only genuine
per-window result directories. At some point a `single_window` sibling directory appeared next
to `multi_window` under each replicate's `view_1/` — **a different experimental condition (one
global static fit evaluated against the same window grid, for comparison), not another window
of the multi-window re-fit.** It shares `data_ranges.csv`/`t_windows.csv` with `multi_window`
(same window grid, different fit) but has a differently-shaped `pred_h.csv` (301 rows vs.
`multi_window`'s 306). The three occurrences of the `window_dir == "Results" || ...` skip-list
(lines ~2848, ~4069, ~4466) had no entry for `single_window`, so it silently got processed
alongside `multi_window`: doubled `n` (6 replicates × 2 conditions = 12, matching the exact
symptom reported) and its shape mismatch broke `_align_windowed`, producing the `h_pred/h_gt`/
`MOSD_pred/MOSD_gt` `NaN`. Physical data never showed the bug simply because its result trees
never had a `single_window` folder to begin with — the bug was latent there too, just
unexercised.

**Fix**: added `single_window` to all three skip-lists. Re-ran the synthetic bulk-viscosity
trees (Stokes and Carreau) clean, zero errors. Stokes bulk-viscosity now reports exactly `n=6`
with no `NaN` anywhere — and its numbers **exactly reproduce the existing paper table's Group B
entry** (`h_est/h_gt` 0.9960±0.0008, `h_pred/h_gt` 0.9949±0.0008, `MOSD_est/MOSD_gt`
1.0029±0.0005, `MOSD_pred/MOSD_gt` 1.0036±0.0005 — all match to 4 decimal places), confirming
the underlying data was correct all along and only the post-processing code had regressed
(`single_window` was presumably added by a later ablation-study run, after the table was
originally generated). Carreau now reports `n=5`, not 6 — also correct, not a new bug: replicate
5's `multi_window` folder is genuinely incomplete (`_skip_incomplete` correctly excludes it; a
data-completeness gap, not a code issue).

## 2026-09-16: Publish-readiness refactor — STARTED, Phase 1 done (uncommitted)

Full plan lives at `/home/soshala/.claude/plans/peppy-hopping-elephant.md` — read it first when
picking this up. It covers `src/` + `experiments/` for both style conformance and structural
cleanup, in 9 phases. What follows is status, not a restatement of the plan.

**Scope decisions already made (do not re-litigate):**
- `experiments/model_optimization/test_opt_stokes.jl` (5,247 lines): **dedup + style only, no
  file split.** It had just been verified against the paper's numbers; splitting it was judged
  not worth the risk. The 6-way split seams are documented in the plan if that ever changes.
- Latent bugs: delete the dead one, fix the live one.
- `experiments/stokes/stokes_model.jl`: legacy, delete.
- Commits: one per batch, diff reviewed before committing. User runs the git commands.

**Policies adopted** (now also in `CLAUDE.md`'s Style section): file-size flag at >600 lines /
strong flag >1000; `println` allowed in functions whose whole purpose is formatted console
output (`show_config`, `print_replicate_table`); docstring template follows
`docs/coding_guide.md` (Arguments/Returns/optional Example), not `CONTRIBUTING.md`'s variant.

**Phase 0 — done, committed** (`364118e`, `2677cc6`, `a6d7a0a`, `05bc5dd`). The previous
session's uncommitted work was split by concern so refactor diffs stay uncontaminated. Scratch
edits to `single_simulation.jl` (`t_steps` 2.5e-3→5.0, `ne` 16→6, swapped `const_vel` call)
were reverted, not committed.

**Baseline test counts** (captured before Phase 1, logs in that session's scratchpad): stokes
3770, mesh_templates 144, tikhonov 41, cost_functions 34, fem 9+4, stokes_optimization clean
(no testset, bare `@test`). Phase 1 re-run reproduced all of these exactly.

**Phase 1 — done, committed as `866677d`.** 2,605 deletions, zero insertions:
`stokes_solver.jl.bak` (1394), `src/fem/mesh_structured.jl` (662, byte-identical duplicate of
the `meshes/` copy), `assemble_system_A_dense`+`assemble_system_B_dense`+2 dead `println`s
(337), `stokes_model.jl` (87), `init_cylinder` (88), the dead 4-arg `plot_covariance!` (20),
`write_gt_stokes.jl`'s commented calibration table (17). Package loads clean; all 5 test files
pass identically to baseline.

Side effect worth knowing: `stokes_solver.jl` dropped 1347→1010 and `smearOptimize.jl` 936→848,
so **the planned Phase 4.1 file split is no longer warranted** — both are under the threshold.

**Plan corrections found by grepping rather than trusting the survey:**
- `apply_boundary_conditions_dense` is **not** dead — called at `run_example.jl:58`. Kept. Only
  the two `assemble_system_*_dense` functions were dead.
- The dead 4-arg `plot_covariance!` was confirmed genuinely unreachable: both call sites in
  `test_opt_stokes.jl` pass 3 positional args, which dispatch to the keyword method.

**Two pre-existing bugs found, neither fixed, both needing a decision:**
1. `test/tikhonov_test.jl` **fails at HEAD.** All 41 tests pass, then line 101's trailing
   `println` calls `round(v["η"], sigdigits=6)` on a `Vector{Float64}` and throws `MethodError`.
   Needs `round.(...)`. It goes unnoticed because `tikhonov_test.jl` is the one test file
   missing from `runtests.jl`'s include list — fix both together in Phase 5h.
2. `experiments/stokes/write_gt_stokes.jl`'s `_get_F_ext` ladder tests `β_gt <= 5e3` *before*
   `β_gt <= 2e3`, so the 2e3 branch is unreachable and β in (1e3, 2e3] silently gets the ×1.01
   multiplier instead of the intended ×0.995. Reordering changes the force used to generate
   ground-truth data, so it must not be fixed silently — check whether any existing synthetic
   tree used β in that range first.

**Next step**: Phase 2a (three stray `println` → `@info`/`@debug`), then 2b (the `readData` /
`get_cMat` renames and the internal-helper `_` prefixes). Open questions still unanswered are
listed at the end of the plan file.

## 2026-09-16: Claude docs moved to `claud_docs/`, and commit-history conventions

All Claude-facing documentation now lives in `claud_docs/` (gitignored): `CLAUDE.md`,
`memory.md` (this file) and `project_geometry_dispatch_refactor.md`. The repo root keeps a
one-line `CLAUDE.md` containing `@claud_docs/CLAUDE.md` — **that stub is load-bearing**, because
Claude Code only auto-loads `CLAUDE.md` from the project root; the `@` import pulls the real
file in. Both the stub and the folder are in `.gitignore`. Genuine project documentation
(`README.md`, `CONTRIBUTING.md`, `docs/`, `mesh_files/*.md`) deliberately stayed put — the
folder is only for material written for Claude rather than for the project's readers. The
global `~/.claude/CLAUDE.md` and the Stop hook `~/.claude/hooks/memory-reminder.sh` were both
updated to match; the hook checks `claud_docs/` paths first and falls back to the old root names
for projects not yet migrated.

Two git conventions settled at the same time, both now in the plan file:
- **Refactor commits get a bare conventional-commit subject line, no body.** The diffs are
  mechanical and self-explanatory. Behaviour-changing commits still explain why.
- **Never stage anything under `claud_docs/`.** Keep updating those files after every meaningful
  change as the global guideline requires — just never commit them, and never offer to.

Housekeeping done while applying this: the six unpushed commits had their message bodies
stripped via `git filter-branch --msg-filter 'head -n 1'`, and `memory.md` was purged from all
of them with an `--index-filter`, since it had been wrongly committed earlier in the session.
`memory/project_geometry_dispatch_refactor.md` was **not** purged — it entered history back in
the already-pushed `73c6f36`, so removing it would mean rewriting published commits; it is
simply deleted going forward. Commit hashes therefore changed twice; any hash written down
before 2026-09-16 is stale.

## 2026-09-17: Phase 2a — stray `println` → `@debug`

Three sites converted, all to `@debug` rather than `@info`: `run_example.jl:41` (mesh-load path,
fires inside a per-timestep helper that can be called in a loop), `io/io.jl:174` (node-count
summary sitting directly under an `@info`/`@warn` sanity-check branch that already reports the
meaningful result), `io/analysis_plots.jl:110` (dumps a whole `h_Vector` — a leftover debug
dump). In `analysis_plots.jl` the `@debug` was moved *above* the `# define a reference height`
comment, which describes the `h_ref = ...` line, not the print.

**`src/utils.jl`'s six `println`s are not in scope and must stay** — they are `println(io, ...)`
writing into an open `time_log.txt` handle inside `write_time_log`, i.e. file formatting, not
console logging. The "no `println`" rule is about stdout. This is a third exemption category
alongside `show_config`/`print_replicate_table`, and a naive repo-wide grep-and-replace would
break the time log.

Commented-out `println` lines remain in `stokes_solver.jl` (4), `run_example.jl` (4) and
`PostProcess.jl` (1) — dead debug scaffolding, deliberately left for the Phase 2d comment sweep
rather than widening 2a.

Verification: package loads clean; all six test files reproduce the baseline counts exactly
(stokes 3770, fem 9+4, cost_functions 34, mesh_templates 144, tikhonov 41-then-crash,
stokes_optimization clean). `tikhonov`'s `exit=1` is the known unfixed line-101 bug, unchanged.

Noted in passing, **not** changed (out of scope): `simulate_single_tstep_stokes` builds
`filepath_mesh` from `dirname(dirname(@__DIR__))` instead of `get_mesh_dir()`, bypassing the
`SMEAR_MESH_DIR` → `config.toml` resolver. Source-relative, so not an absolute-path violation,
but inconsistent with the rest of the codebase.

## 2026-09-17: Phase 2b — naming

Two exported renames (`readData` → `read_data`, `get_cMat` → `get_c_mat`) and nine internal
helpers given `_` prefixes. **Every call site was inside `src/`** — the pre-rename grep across
`src/`, `experiments/`, `test/` and `docs/` found nothing external, so no experiment script or
result-generating code was touched. Post-rename grep for the old names returns empty, and the
new-name hit counts match the old-name counts file-for-file.

| old | new | note |
|---|---|---|
| `readData` | `read_data` | exported; export list updated |
| `get_cMat` | `get_c_mat` | exported; export list updated |
| `animate2D` / `animate3D` | `_animate_2d` / `_animate_3d` | see judgement call below |
| `normalize` | `_normalize_field` | also stops shadowing `LinearAlgebra.normalize` |
| `truncate_colormap` | `_truncate_colormap` | |
| `extract_p_from_u_nodes` | `_extract_p_from_u_nodes` | |
| `read_sparse_mat` | `_read_sparse_mat` | |
| `armijo_line_search` | `_armijo_line_search` | |
| `backtrack_line_search` | `_backtrack_line_search` | |
| `val_check` | `_val_check` | |

**Judgement call:** the plan said only "add `_` prefixes", which for `animate2D` would give
`_animate2D` — still not `snake_case`. Since 2b *is* the naming phase and the guideline mandates
`snake_case` for functions, they became `_animate_2d`/`_animate_3d` instead. Zero call sites
outside `plotting.jl`, so this is trivially revertible if the literal plan wording is preferred.

**Plan correction:** `get_cMat` had only one call site (`stokes_solver.jl:42`), not the two the
plan lists — Phase 1 deleted the `:168` one along with the dense assembly functions. Don't trust
the plan's line numbers; re-grep.

**Three renamed helpers have zero call sites** and are not exported, i.e. unreachable dead code
that Phase 1's sweep missed: `_normalize_field` (`plotting.jl:400`), `_truncate_colormap`
(`plotting.jl:427`), `_read_sparse_mat` (`io.jl:404`). Renamed rather than deleted — deletion is
a decision, still open.

Verification: package loads clean, `read_data`/`get_c_mat` both resolve in the module, all six
test files reproduce baseline counts exactly (stokes 3770, fem 9+4, cost_functions 34,
mesh_templates 144, tikhonov 41-then-the-known-crash, stokes_optimization clean).

## 2026-09-17: Phase 2c — docstrings for undocumented exported symbols

32 docstrings across 10 files. Undocumented exported bindings went **39 -> 7**, the remaining 7
being exactly `geometries.jl`'s (`AbstractGeometry`, `Cylinder`, `Cuboid`, `Disk`, `Square`,
`Segment`, `ndim`), deferred to Phase 3a so that file is touched once.

**How to enumerate them** (the plan's per-file counts were close but not right — it missed
`run_example.jl` entirely, plus `Model` and `AbstractMeshgrid`):

```julia
for n in sort(names(smearFEM))
    d = string(Docs.doc(Docs.Binding(smearFEM, n)))
    occursin("No documentation found", d) && println(n)
end
```

**`@doc(getfield(smearFEM, n))` does NOT work** — `@doc` is a macro operating on the
*expression*, so it documents `getfield` itself and reports zero undocumented symbols. Use
`Docs.doc(Docs.Binding(mod, name))`.

**`write_gt_data` was not actually undocumented** — it had a docstring that Julia never attached:
indented onto a stray continuation line, naming `write_data` instead of `write_gt_data`, and
separated from the `function` line by a blank line. Repaired in place rather than adding a
second one. Worth grepping for the same shape elsewhere.

**Docstring style choices made here:**
- For the 5 `set_model` / 2 `def_problem` methods, the `Cylinder` method carries the full
  `# Arguments` block and the others say "see the `Cylinder` method for the shared arguments"
  plus what differs. Repeating all ~12 arguments five times would have added ~125 lines of
  duplication to a 167-line file.
- The 5 `Meshgrid*` structs share one paragraph naming the common `AbstractMeshgrid` fields, then
  list only the geometry-specific ones.
- Documented actual behaviour, not intent, where they differ: `plot_data`'s `n` kwarg is
  immediately overwritten by `n = 10` internally, and `arrow0!`'s `color_u`/`color_v`/`color` are
  unused (the colour-mapped plot calls are commented out).

**FINDING — `SqueezeFlow`'s boundary-condition keys are swapped (NOT fixed, deliberately).**
`set_boundary_cond` returns `(q_upper, q_side, q_lower, C_uc)`; `def_problem` passes them on as
`[q_tp, q_side, q_btm]`; the `SqueezeFlow` constructor maps position 2 -> `:bottom` and position
3 -> `:border`. So `q_d[:bottom]` holds the **side** nodes and `q_d[:border]` the **bottom** ones,
and the solver's `q_d .= (μu_btm*q_d_cached_btm + μu_side*q_d_cached_brdr)` applies the
bottom-plate multiplier to side nodes and vice versa. **No current number changes**, because both
`μu_btm` and `μu_side` are hardcoded `0` (`stokes_solver.jl:703-704`, `run_example.jl:180-181`),
making the whole expression zero either way. It only bites if the bottom plate or side wall is
ever driven. The `SqueezeFlow` docstring documents the real mapping, not the intended one.

**Also noticed, not acted on** (deferred to the end-of-refactor sweep by the user's instruction):
- `get_c_mat`'s pre-existing docstring signature line is stale — it shows
  `get_c_mat(type; λ=..., μ=..., Young=..., ν=...)` but the function is `(c1, c2; type="lame")`.
- `smearFEM.jl`'s export comment puts `plot_covariance!` in `analysis_plots.jl`; it is in
  `plotting.jl`.
- `CLAUDE.md` claims `MeshgridCylinder` precomputes and stores `C_vol`/`C_top`/`C_btm`/`W`. It has
  no such fields — the claim is stale.
- `simulate`'s `output` vector is only populated under `"force"` control; the `push!` is commented
  out in the `"velocity"` branch, so it returns empty there.

Verification: package loads clean; all six test files reproduce baseline counts exactly.

## 2026-09-17: SqueezeFlow boundary-key mismatch — FIXED (relabel only)

**What was wrong.** `set_boundary_cond` (`stokes_solver.jl`) returns `q_upper, q_side, q_lower,
C_uc`, but `def_problem` passed them to `SqueezeFlow` as `[q_tp, q_side, q_btm]` while the
constructor maps position 1/2/3 to `:top`/`:bottom`/`:border`. So `q_d[:bottom]` held the *side*
vector and `q_d[:border]` the *bottom-plate* one.

**The sharper detail:** `q_side` is allocated in `set_boundary_cond` and **never written to** —
it is always all-zero. Only `q_upper` (nodes at `z == z1Bound`) and `q_lower` (nodes at `z == 0`)
are ever marked. So `μu_btm * q_d[:bottom]` multiplied a zero vector and could never do anything,
while `μu_side * q_d[:border]` was the term that would have driven the bottom plate.

**Why no result was ever affected.** Both multipliers are hardcoded `0` (`stokes_solver.jl:738-739`,
`run_example.jl:202-203`), and every call site of `simulate_single_tstep_stokes` — the only
function taking them as arguments — passes `0` for both. `q_d` is therefore identically zero in
the force branch and exactly `cParam[iter]*q_top` in the velocity branch. The bottom plate is
pinned correctly regardless, because its z-DOFs enter `rCol` and are eliminated from the free set
by `C_uc = C[:, setdiff(1:size(C,2), rCol)]` — the constraint comes from the elimination, not
from these terms.

Note the direct path was always wired correctly: `run_example.jl`'s
`q_d = (μu_btm*q_btm + μu_tp*q_tp + μu_side*q_side)` uses the raw tuple with matching names. Only
the `SqueezeFlow` dict route shifted.

**Fix chosen: relabel at the call sites, not in the constructor.** The constructor's contract
(`:top`, `:bottom`, `:border` = top plate, bottom plate, lateral surface) is coherent as written;
the two callers simply passed the middle two in the wrong order. Both `def_problem` methods now
pass `[q_tp, q_btm, q_side]`. Two lines, one file. The wider options (deleting the dead side slot,
or removing the vestigial `μu_btm`/`μu_side` knobs) were considered and deliberately not taken.

**Numerical verification** (scratch script `bc_check.jl`, not kept): 20-step force-controlled
`Cylinder(10, 20)`, `Hex2/Hex1`, `ne=6`, `η=β=100`. Ran with the new order and the old, wrote
`output`, final `pos3D`, `velocity`, `pressure` and `gradList_3d[:,:,1]`, and diffed — all five
**byte-identical**. Full test suite reproduces baseline.

## 2026-09-17: Phase 2d — misapplied comments and the `smearFem` typo

22 comments removed, not the plan's estimated ~8. Two families, both matching the plan's
"misapplied to unrelated calls" criterion:

- **6 x `assemble_system_B(...)  # assemble the stiffness matrix`** — flatly wrong. That
  function's own docstring says it returns a "sparse coupling matrix relating velocity and
  pressure degrees of freedom". The 6 sitting on `assemble_system_A` are accurate but pure
  restatement, so the whole named family went.
- **10 x `drdη/drdβ = [...]  # solve the system of equations`** — those lines assemble
  right-hand-side derivative vectors; they solve nothing. Careful when grepping for these: a
  pattern like `drd[ηβ].*# solve` also matches the 10 **legitimate** `dsoldη = K\(drdη + ...)`
  lines, which genuinely do solve and were correctly left alone.

Also fixed `smearFEM.jl:94`'s `end # module smearFem` -> `smearFEM`.

**Deliberately left:** roughly 30 comments that are redundant but *accurate* — `# solve the
system of equations` on the real `K\r` solves, plus the `# assemble the system of equations`,
`# assemble the solution` and `# apply the neumann boundary conditions` families. The style
guide's "never restate what the next line does" would condemn all of them, but that is a much
larger and more opinionated sweep than Phase 2d authorises. Added to the end-of-refactor list.

**Verification:** a diff check confirmed comments-only — for all 23 changed line pairs the text
before the `#` is byte-identical. Package loads; all six test files reproduce baseline.

**Process note / mistake to avoid repeating:** Phase 2d was started before the Phase 2c batch had
been committed, and both touch `run_example.jl`, `stokes_solver.jl` and `smearFEM.jl`. The two
phases are now intermixed in those files and **cannot be separated by `git add <path>`**. Commit
each batch before starting the next one when the file sets overlap.

## 2026-09-17: Phase 3a — geometries.jl, and the keyword-only question RESOLVED

`src/fem/geometries.jl` rewritten (30 -> 108 lines): the five geometry wrappers are now
`mutable struct` with a default for every field, and all 7 exported symbols
(`AbstractGeometry`, the 5 types, `ndim`) have docstrings. **Undocumented exported bindings are
now 0**, down from 39 at the start of Phase 2c.

**RESOLVED: defaulted-positional, NOT keyword-only.** `docs/coding_guide.md` mandates
"keyword-only inner constructors with safe defaults for every field", but Julia's strict
`function T(; r, h)` form **rejects positional calls**, and the call-site grep found **12
construction sites, every one positional** (`Cylinder(r, h)`, `Cuboid(lx, ly, lz, edge_radius)`
in `run_example.jl`, `single_simulation.jl`, `test_opt_stokes.jl`, `tikhonov_test.jl`,
`stokes_optimization_test.jl`) and **zero** keyword-style. Keyword-only would have broken all
twelve for no gain. So `geometries.jl` satisfies "mutable" and "defaults on every field" but
deliberately **not** "keyword-only" — the one documented exception to that rule.

`Disk`, `Square` and `Segment` have **no construction sites anywhere** and could have been
keyword-only for free, but splitting the convention across five sibling types is worse than one
documented exception.

**Silent semantic change, checked first:** these were immutable `struct`s, so `==` compared
field-wise; `mutable struct` switches `==` to identity. Verified inert — no `==` comparison, no
`Dict`/`Set` keying and no `hash` of a geometry anywhere in `src/`, `experiments/` or `test/`.

Parametric typing is preserved: `Cylinder(10, 20.0)` still infers `Cylinder{Int64, Float64}`.
Verified by construction that both caller forms work, all five types construct bare from
defaults, and fields mutate. Full suite reproduces baseline.

## 2026-09-17: Phase 3b — SqueezeFlow defaults

`SqueezeFlow`'s inner constructor now defaults **8 of its 9 parameters**. Defaults are empty or
zero-sized (`Float64[]`, `spzeros(Float64, 0, 0)`, three empty sparse blocks for `q`) except
`control="force"` and `viscosity_type="constant"`, which take the most common configuration.
A bare `SqueezeFlow(mdl)` still cannot run a simulation — `sim_time=0.0, t_steps=0.0` makes the
time range degenerate — so no default can silently produce a meaningless run.

**`model` deliberately has no default.** It is typed `AbstractModel`, an abstract type, so there
is no value to put there. Widening the field to `Union{AbstractModel,Nothing}` or deleting it are
both more than "add defaults". This is the second documented exception to the guideline's
"defaults for every field", after 3a's keyword-only one.

**Blast radius was narrower than the plan predicted, not wider:** only **2 construction sites**,
both in `stokes_setup.jl`. Everything else referencing `SqueezeFlow` is a type annotation, a
docstring, or a `scene.β = [...]` mutation in `smearOptimize.jl` (fine — the struct is mutable).

**FINDINGS for the end-of-refactor list:**
- **The `model` field is dead.** Never read anywhere: both consumers' `@unpack` lists omit it
  (`run_example.jl:172`, `stokes_solver.jl:708`), there is no `scene.model` access in `src/`,
  `experiments/` or `test/`, and every function needing the model takes `mdl::Stokes` separately.
  Removing it is the honest fix and would make "defaults for every field" fully satisfiable — the
  exception documented above exists *only* because of a field nothing uses.
- **`q_d` round-trips through a dense representation.** The field is declared
  `Dict{Symbol, Matrix{Float64}}`, so the constructor silently converts each
  `SparseMatrixCSC{Float64,Int64}` to a dense `Matrix{Float64}`; the solver then annotates them
  straight back to `SparseMatrixCSC{Bool,Int64}` on read (`stokes_solver.jl:712-714`) — a
  re-sparsification plus a `Float64`->`Bool` conversion. Harmless in cost (these are n x 1
  columns) but two pointless conversions per solve; declaring the field as what it actually holds
  would remove both.

Verification: package loads; minimal (`SqueezeFlow(mdl)`), partial and full-positional
construction all work; full suite reproduces baseline.

## 2026-09-17: Phase 3c — stokes_single_step_force was broken FOUR ways, now ported

The plan framed 3c as "pass an explicit cache at the call sites". It was far deeper.
`stokes_single_step_force` has **zero callers** (exported, never invoked in `src/`,
`experiments/` or `test/`) and had never run: four independent defects, each masking the next.

| # | Defect | Fix |
|---|---|---|
| 1 | `@unpack ... SIDES = conditions` — no such field on `Conditions`, never used after unpacking | dropped from the unpack |
| 2 | 6 x 1-arg `assemble_system_A/B` / `apply_boundary_conditions` — the plan's target | `cache = BasisFunctionCache(mdl)` before the control dispatch, passed at all six |
| 3 | calls single-view `extract_borders` but indexes `[1]` at 14 sites as if per-view | all 3 sites -> `_get_2D_data(..., angles=rot_angle_cached)` |
| 4 | `nDof * nNodes^ndim` sizing -> 1885^3 ~ 6.7e9 -> `OutOfMemoryError` | exponent dropped at 7 sites |

**Defect 4 is the dateable one.** `nNodes^ndim` is only correct when `nNodes` means
nodes-*per-edge*, as on a structured grid. It has been the total node count since unstructured
meshing landed, and `simulate` has no exponent at its equivalent lines (`stokes_solver.jl:764-767`).
**If you meet `(nNodes_*)^ndim` anywhere else, it is stale — not a convention.**

Defect 3 got simpler than feared: `_get_2D_data` already computes `obs_border_pts =
vcat(pi', qi')` internally, which is exactly what the function was doing by hand, so the manual
`fit_curve` calls were deleted rather than rewritten.

**Correctness cross-validation** (scratch `3c_xval.jl`, not kept): since nothing calls this
function, "no longer errors" proves nothing. Ran it against `simulate` on an identical one-step
force-controlled `Cylinder(10,20)`, `Hex2/Hex1`, `ne=6`, `sim_time == t_steps == 2.5e-3`:
`output` agrees to **1.2e-15 relative** (round-off, different summation order) and the border
contours are **bit-identical** (`max|Δ| = 0.0`, both `(2, 86)`). The ported path reproduces the
maintained path's physics.

**Two plan premises were wrong**, both now corrected in the plan file:
- The 1-arg bug is **not** confined to the `"velocity"` branch — the primary `"force"` branch has
  it too (was `run_example.jl:255`).
- There is **no** "cache-construction pattern used elsewhere in the same function" to mirror. One
  had to be introduced, copying `simulate`'s placement (build once, before the control dispatch —
  consistent with `BasisFunctionCache` never being rebuilt inside a loop).

Full suite reproduces baseline.

## 2026-09-17: Refactor PAUSED after Phase 3 — status snapshot

Stopping point by request. Phases 0, 1, 2a-2d, 3a-3c are complete, plus the out-of-band
`SqueezeFlow` boundary-key fix. **Phases 5-9 never started.**

**Phase 4 (file splits) was consciously SKIPPED, not forgotten.** Re-measured on 2026-09-17:
`stokes_solver.jl` 1045 lines, `PostProcess.jl` 1103 — both over the >1000 strong flag. But
`stokes_solver.jl` had been brought *under* the threshold by Phase 1 (1010) and was pushed back
over **purely by the `simulate` docstring added in Phase 2c**. Splitting a numerically-critical
solver to satisfy an advisory line count, when the overage is good content, was judged poor
value; 4.2 the plan itself already marked "optional, do last, droppable"; 4.3 was always
"no split". Note the earlier claim in this log that "Phase 4.1 is no longer warranted" is
**stale** — it was true at 1010 lines and is not now.

**Headline outcome: every exported symbol in the package has a docstring.** 39 undocumented
when Phase 2c began, 0 now.

**The verification baseline, unchanged through every phase** — stokes 3770, mesh_templates 144,
tikhonov 41, cost_functions 34, fem 9+4, stokes_optimization clean. `tikhonov` exits 1 *after*
all 41 pass; that is the known line-101 bug, not a regression. Anything touching the solver also
got a before/after numerical diff rather than just a passing suite — that is what caught nothing
and proved two changes inert (the boundary-key relabel: byte-identical; the 3c port:
bit-identical contours vs `simulate`).

**Nine deferred items** are listed in `claud_docs/CLAUDE.md` under the refactor section, each
with its reasoning in the per-phase entries above. Two pre-existing bugs (`tikhonov_test.jl:101`,
`_get_F_ext`'s branch order) remain deliberately unfixed — both need a decision, the second
because it changes ground-truth-generating force.

**Process lesson worth keeping:** commit each phase before starting the next when the file sets
overlap. Phase 2d was started while 2c was uncommitted and both touched `run_example.jl`,
`stokes_solver.jl` and `smearFEM.jl`, briefly making them unsplittable by `git add <path>`.

## 2026-09-17: Contour-cost replicate statistics for scenario B (synthetic bulk-viscosity)

**The question:** why does the results section report est/pred for height and MOSD but not for
contour matching, on scenario B?

**Answer — two independent layers, both omissions, neither a data limitation.**

**Layer 1: `post_analysis_bulk` never computed the contour cost.** Those stats (`cpd_runs`,
`cpd_pred_runs`) existed *only* in `post_analysis_real`. The giveaway that it was an omission
rather than a decision: `post_analysis_bulk` already read `sim_border_pt_lst` and
`obs_border_pt_lst` and truncated both to the aligned window length — then **never referenced
them again**. It did exactly the loading the contour cost needs and dropped the result.

The data was never the blocker. Scenario B has strictly *more* contour data than the physical
tree that does report the metric:

| tree | `_est` | `_pred` | `_gt` | `cost_windows.csv` |
|---|---|---|---|---|
| syn bulk-viscosity (B) | 301 | 306 | **301** | present |
| physical | 301 | 308 | **0** | present |

The probable original rationale is that for synthetic runs MOSD (3D surface distance vs the GT
mesh) is a stronger accuracy measure, so the 2D contour distance read as redundant — the comment
at `post_analysis_bulk`'s head documents exactly that asymmetry in the other direction ("the
physical data has no ground-truth mesh ... `post_analysis_real` does not compute this"). Contour
cost was the physical path's *substitute* for MOSD. Defensible, but it left B without the metric
the paper reports for A.

**Layer 2 — bigger: `plot_results` does not call ANY `post_analysis_*` function.** The
`if viscosity_type == "constant" / elseif ... bulk_viscosity / elseif ... physical` dispatch at
the end of its `opt_method` loop is **commented out**. The driver currently regenerates only
`replot`'s per-experiment figures — no cross-replicate statistics for any scenario or quantity,
height and MOSD included. Left commented (re-enabling changes what every run writes); regenerate
by calling `post_analysis_bulk(gt, res, ["post_analysis_global"]; method="gn")` directly.

**What was added** (mirrors `post_analysis_real` exactly, reusing `_windowed_contour_cost`):
accumulators `cpd_runs`/`cpd_pred_runs`/`cpd_pred_segs`; the two reads it was missing
(`cost_init` from `window_data/cost_windows.csv`, and `2D_border_points_pred` guarded by `isdir`
like `pred_h`); and a third reporting block alongside height and MOSD, writing
`contour_cost_statistics.csv` plus the A/B/C folders and a `closest_point_distance_error` figure
with the same `ylims=(0,3)` clamp `replot` uses.

**Verified:** `n = 6` on both new quantities (no `single_window` leak), and existing numbers
unchanged — height still reproduces the paper's Group B entry exactly (`h_est/h_gt`
0.9960±0.0008, `h_pred/h_gt` 0.9949±0.0008). Purely additive.

**New numbers** (approach B, the one to quote): contour cost est/initial **0.386, 95% CI
[0.257, 0.515]**; contour cost pred/initial **0.473, 95% CI [0.325, 0.621]**. A/B/C diverge
exactly as predicted for `..._pred`: C's SD is 1.74x B's (0.245 vs 0.141), the window-restart
sawtooth again; on `..._est` the ratio is only 1.10x.

**Watch when writing up:** at `n = 6` the 95% CI half-width is *wider* than ±1 SD
(`t₅/√6 ≈ 1.05`), visible in every row. Only at `n ≳ 7` does CI become the tighter of the two.

**Still open:** six "Incomplete run, skipping" warnings appear during the run. They cost no
replicates (`n` is 6 everywhere) but were not traced — check before quoting these numbers.

## 2026-09-18: Refactor resumed — Phase 5a-5d done (experiments/)

Phase 4 stays skipped. Resumed at Phase 5. **There is no test suite for `experiments/`** — the
plan's verification is "re-run each script and compare to a pre-change run", which turned out to
be infeasible for most files (see each item).

**5a — `visualization_example.jl` + `single_simulation.jl`.** Removed the dead `ndim = 3`
(`initialize_mesh` has no such parameter); 4 docstrings; script gates on both. Nothing in the
repo `include`s either file, so no side effect was lost. Verified both: gate suppresses `main()`
on `include` and fires as a script; `single_simulation.jl` ran end-to-end (~10.6 min, exit 0).

**5b — `aruco_accuracy.jl`.** Fixed `Plots.Plots.xlims!` at 2 sites and added the gate. The
qualifier fix is **provably inert** — `Plots.Plots === Plots` and `Plots.Plots.xlims! ===
Plots.xlims!`, since a module binds its own name.

> **`aruco_accuracy.jl` cannot run to completion, and could not before this change either.**
> Two pre-existing path defects: (1) it reads
> `ground_truth/physical_data/aruco_calibration/aruco_calibration.hdf5`, but the file is at
> `ground_truth/aruco_calibration/...` — the `physical_data/` segment is spurious; (2) `savepath`
> is `experiments/physical_data/aruco_calibration/plots`, which does not exist, and unlike
> sibling scripts this one never calls `set_file(savepath)` before `Plots.savefig`. The real
> output dir in the data tree is `experiments/aruco_calibration/plots` — no `physical_data`. Both
> paths carry the same spurious segment, so the data layout was likely reorganised without
> updating this script. Left unfixed (behaviour-changing, outside 5b).

**5c — `forward_convergence.jl`.** 7 docstrings (file now has zero undocumented functions);
renamed `time_intergration_convergence_analysis` → `time_integration_...` (only 2 occurrences,
both in-file, no external callers); 6 `println` → 2 `@info` (per-sweep progress) + 4 `@debug`
(per-iteration error dumps), matching the file's own 9 existing logging calls. Verified by
re-running **both** plot functions against the existing convergence datasets — all 8 PDFs
regenerated. The two sweep functions were not run: `main()` is an 8-step time sweep plus a 4-size
mesh sweep, each step a full simulation, i.e. hours.

**5d — `inverse_convergence.jl` (2 docstrings), `ParallelExecution.jl` (4), `slice_and_plot.jl`
(3 + 12 `println` + `run_test` → `main`).** All three now have zero undocumented public
functions.
- `ParallelExecution.jl` really is **4**, as the plan said — an initial scan said 5 because
  `my_task` appears inside the *module docstring's usage example*, not as a real function.
  Smoke-tested live rather than by re-running consumers: 8/8 trivial tasks across 2 workers, with
  the spinner and per-worker timings rendering, which exercises all of `get_available_memory_mb`,
  `allocate_workers`, `print_progress_spinner`, `display_batch_info`, `run_parallel_tasks`;
  `format_task_info` tested separately including its path truncation. Re-running the real
  consumers is not feasible (multi-hour batches at 8 GB/task) and the changes are docstrings only.
- `slice_and_plot.jl`'s 11 diagnostics became `@debug`; the final "done" marker became `@info`,
  being genuinely user-facing when run as a script.
- **Plan correction:** 5d says "add script gate" for `slice_and_plot.jl` — it already had one.
  Only its call site needed updating to `main(plotflag)`.

**MISTAKE, worth not repeating:** I ran `include("experiments/stokes/write_gt_stokes.jl")` to
check it still loaded. That file **has no script gate**, so including it immediately started a
full parallel ground-truth batch. Killed it; it had written **zero files**, only three empty dirs
(`ground_truth/sim_data/Stokes/force/bulk_viscosity/Hex2_16.0/cube/4`), which were removed. The
pre-existing `Hex2_16` tree was untouched (35,586 files intact). This empirically confirms the
warning in Phase 5f — never `include` an `experiments/` file before checking it has a gate. Files
still lacking one: `write_gt_stokes.jl`, `verify_meshes.jl`.

## 2026-09-18: Phase 5e — shared plot style, and why PLOT_CONFIG was NOT extracted

`experiments/plot_style.jl` now holds the four `def_orange`/`def_blue`/`def_red`/`def_green`
colours; `aruco_accuracy.jl` and `test_opt_stokes.jl` include it instead of defining them.
`paper_1.jl` inherits them through its `paper_1 -> test_opt_stokes -> plot_style` chain.

**`PLOT_CONFIG` was deliberately left duplicated in all four files.** The plan called the four
dicts "near-identical" and told me to verify before extracting. They are **not** identical —
three distinct variants:

| file | font | h x w | margins l/r/t |
|---|---|---|---|
| `inverse_convergence.jl` | 11 | 320 x 480 | 1pt / 1pt / -3pt |
| `aruco_accuracy.jl` | 11 | 320 x 480 | 1pt / 1pt / -3pt |
| `forward_convergence.jl` | **12** | **360 x 330** | 1pt / 1pt / -3pt |
| `test_opt_stokes.jl` | **12** | 320 x 480 | 1pt / **5pt** / **1pt** |

A shared dict would silently resize figures and change font sizes in at least two scripts —
including the one that produces the paper's figures. `plot_style.jl` carries a comment saying so,
so a future pass doesn't "finish the job".

Note the colours are `global`, not `const`, so re-including `plot_style.jl` in one session (e.g.
`paper_1.jl` pulling it in transitively) reassigns without a redefinition warning.

Verified: colours compare equal to the pre-extraction literals from `test_opt_stokes.jl` and
`aruco_accuracy.jl`; aruco's own `PLOT_CONFIG` still reads font 11 / 320x480; `paper_1.jl`
resolves `def_blue` correctly through the chain.

## 2026-09-18: Phase 5f — write_gt_stokes.jl documented+gated, worker error handling consolidated

Done in two commits because the second half touches `test_opt_stokes.jl`.

**Part 1 (`4bfbffb`):** `write_gt_stokes.jl` went from **zero** docstrings to zero undocumented
functions (6 added), one `println` → `@info`, and gained the script gate.

**The gate is the substantive change.** `include`ing this file used to launch a full parallel
ground-truth batch; it is now inert (3.6 s, nothing written). Nothing in the repo includes it, so
no dependent broke — but it was a live footgun for interactive use, and it is the thing that bit
this session on 2026-09-17.

Two docstrings worth their ink: `_get_F_ext`'s records that the force is **kg·mm/s², not
newtons**, and `calibrate_multipliers`' records that it is the procedure that *produced* the
table hardcoded in `_get_F_ext` — not obvious from either function alone. The `_get_F_ext`
unreachable-branch bug was left alone **by explicit decision** ("no effect at the moment"); the
docstring says nothing the mis-ordered ladder would contradict.

**Part 2: `_handle_worker_error` + `write_error_log` moved into `ParallelExecution.jl`** and
exported, deleting the divergent copy in `test_opt_stokes.jl`. The shared version keeps
`write_gt_stokes.jl`'s log-persisting behaviour, as the plan wanted, with two adjustments:
- **Signatures loosened** to `(err, idx::Int, params)` and `write_error_log(err, bt::Vector;
  params=Dict(), ...)`. The `write_gt` original annotated `err::Exception` / `params::Dict`, but
  `test_opt_stokes.jl`'s call sites pass them untyped.
- Message generalised from `"write_gt_data failed for params index $idx"` to `"Task $idx failed"`.

**This is a deliberate behaviour change for `test_opt_stokes.jl`:** its workers previously only
`@error`'d; they now also persist a log file. Checked first that its param dicts carry
`"filepath_res"` at all three parallel call sites (lines ~4871, ~4985, ~5117), so logs land in
each run's own `Results/logs` rather than dumping into the cwd via the `"."` fallback.

**Subtle risk that had to be checked:** `_handle_worker_error` calls `catch_backtrace()`. That is
dynamically scoped, so moving it into a module function still called from inside a `catch` block
works — verified by a live synthetic failure: the log was written with both params and a
stacktrace. Also verified both consumers still load, the gate still holds, and
`test_opt_stokes.jl`'s colours and `PLOT_CONFIG` (font 12, right margin 5pt = 1.7639mm) are
unchanged.

## 2026-09-19: SIMPLEX QUADRATURE BUG — every Tet/Tri integral was wrong (FIXED)

Found via Phase 5g. `experiments/verify_meshes.jl` compares a Tet and a Hex solve of the same
squeeze-flow problem; it had not run since the geometry-dispatch refactor (stale `def_problem`
signature) and was never in `runtests.jl`. Once ported it failed 20/20: Tet and Hex disagreed by
**87%** (cumulative compression −2.13 mm vs −13.10 mm).

**Root cause — one bug, in the quadrature weights only.**

Numerical integration pulls back to a *master element*: `∫_Ω f dx ≈ Σ w_k f(ξ_k)|det J|` with
`J = coords · ∇λ`. So **`∇λ` defines the master element**, and the weights must satisfy
`Σ w_k = that master element's measure`. The two are halves of one convention.

`_basis_tri`/`_basis_tet` take `∇λ` from **Eq. (3.39) of the 4774 FEM lecture notes**
(`/media/soshala/Shared Vol/SMEAR-Notes/Literature/Lecture Notes/FEM lecture notes 4774.pdf`,
§3.3.5), whose master element is the **equilateral / regular unit-edge simplex**:

    λ1 = 1/3 − ξ1 − (1/√3)ξ2 ;  λ2 = 1/3 + ξ1 − (1/√3)ξ2 ;  λ3 = 1/3 + (2/√3)ξ2

Differentiating gives `[-1,-1/√3; 1,-1/√3; 0,2/√3]` — the code's matrix verbatim. **`∇λ` is
correct; do not "fix" it to unit-simplex gradients.** (An earlier diagnosis in this session
wrongly called it a bug — the lecture-notes cross-check overturned that.)

The **weights**, however, came from published tables built on the *right/unit* simplex, and from
two different conventions at that:

| rule | was | should be | error |
|---|---|---|---|
| tri n=1, n=3 | 0.5 (unit-simplex area) | √3/4 = 0.433013 | 2/√3 = 1.1547x |
| tri n=4 | 1.0 (fractional table) | √3/4 | 2.3094x |
| tet n=1,4,5 | 1.0 (fractional table) | 1/(6√2) = 0.117851 | 6√2 = 8.4853x |

Over-integrated stiffness ⇒ far too stiff ⇒ under-deformation. The signature was unmistakable:
Tet crept at a near-constant −0.11 mm/step while Hex physically decelerated −0.95 → −0.79 as the
gap closed.

**Fix:** `TRI_MASTER_AREA = √3/4` and `TET_MASTER_VOLUME = 1/(6√2)` in `src/fem/fem.jl`, with all
six rules written as normalised fractions times their measure. `∇λ` untouched.

**Results:** unit tet volume 1.41421 → 0.1666667 (exact 1/6); unit tri area 0.57735 → 0.5;
cylinder-mesh volume ratio 8.48528 → 1.00000. Tet vs Hex solve: 87% apart → **1.8e-6 apart**
(−13.101336 vs −13.101359). `verify_meshes_test` 0/20 → **20/20**.

**No published number is affected.** Hex/Quad/Line are tensor-product rules on [-1,1] and were
always exact (volume ratio 1.0000); `_surface_element_shape` maps Hex → Quad, so a Hex pipeline
never touches `_basis_tri` either. Every paper result tree is `Hex2_16`/`Hex2_6`. Tet converged
*onto* the Hex answer, which independently confirms Hex was right all along.

**Why it survived so long:** only simplices have the master-element ambiguity (tensor-product
elements don't); `mesh_templates_test.jl` exercises Tet *mesh generation* (node counts,
connectivity) but never Tet *integration*, so its 144 tests passed throughout; and the one test
that would have caught it lived in `experiments/`, was absent from `runtests.jl`, and could not
even run. **`test/verify_meshes_test.jl` is now registered in `runtests.jl`** (~6 min) as the
standing guard.

## 2026-09-19: verify_meshes_test — β sweep, and why the tolerance is relative

Extended `test/verify_meshes_test.jl` from one β to three, because **β selects which half of the
simplex quadrature is exercised**: the system is `A = η·A_bar + β·b`, where `A_bar` is the
*volume* integral (Tet rule) and `b` the *surface* integral (Tri rule for Tet meshes, Quad for
Hex). At the original β=1e-5 the surface term vanishes, so the test verified only the Tet volume
fix and left the Tri fix completely unchecked.

Cases are `((1e-5, 20.0), (100.0, 5.0), (1e4, 5.0))` — (β, sim_time). The β→0 case keeps 20 s as
the only one able to catch Tet and Hex *drifting apart* over time; the surface-dominated cases
run 5 s because a weight mismatch shows ~88% error on step one. 33 tests, ~8m30s.

**The added cases initially failed** (0.1-0.4% disagreement vs `atol=1e-3`). A convergence sweep
settled whether that was a second bug or discretization error:

| ne | β=1e-5 | β=100 | β=1e4 |
|---|---|---|---|
| 4 | 0.0023% | 0.7891% | 0.7994% |
| 6 | 0.0040% | 0.4091% | 0.3596% |
| 8 | 0.0001% | 0.3381% | 0.4449% |
| 10 | 0.0002% | 0.2319% | 0.3148% |

**Discretization error, not a bug.** It converges under refinement (~0.8% → ~0.3%), vanishes
entirely at β→0 (the volume rule is exact to 1e-4 %), and scales with how much the surface term
matters — i.e. Tri-vs-Quad faceting of the curved side wall. Non-monotonicity at β=1e4/ne=8 is
Gmsh retopologising; unstructured meshes do not nest, so convergence is noisy.

**Tolerance is now relative** (`VM_RTOL = 0.02`), not `atol=1e-3`. Step magnitudes vary with β
(≈0.95 mm at β→0, ≈0.65 mm at β=1e4) so a fixed absolute tolerance means a different strictness
per case. 2% clears the measured 0.79% worst case by ~2.5x and sits ~40x below the 87% signal of
a quadrature mismatch. Hex is the denominator.

**`ne` is elements-per-direction, NOT a characteristic length** — bigger is finer. At ne=11 the
Hex mesh has 1430 elements ≈ 11³. I initially read it backwards and ran a "refinement" sweep that
was actually coarsening. Production trees: ground truth `Hex2_16` (ne=16), fits `Hex2_6` (ne=6).

**Hex is more accurate than Tet per DOF**, not less — worth knowing when reading a disagreement.
A Q2 hex spans the triquadratic space (27 nodes); a P2 tet only the complete quadratic (10). At
ne=11 Tet needs 7896 elements against Hex's 1430 for the same ~12.5k velocity DOFs, and tets are
the more locking-prone choice in the near-incompressible Stokes limit. Tets' advantage is
meshing complex geometry, which a cylinder does not need. So when Tet and Hex disagree, expect
the Tet side to carry most of the error — consistent with Tet converging *onto* Hex once the
quadrature was fixed.

## 2026-09-19: Phase 5h — test/ consistency, and two things it exposed

Three changes, necessarily one unit: registering `tikhonov_test.jl` without fixing line 101 turns
the suite red, and fixing line 101 without registering it leaves the next such bug equally
invisible.

1. **`stokes_optimization_test.jl` wrapped in a `@testset`** — the only test file without one.
   Verified whitespace-and-wrapper only: exactly one `@testset` line and one `end` added, nothing
   removed (compared as a `Counter` of stripped lines).
2. **`tikhonov_test.jl:101` `round(...)` → `round.(...)`** — the bug deferred since the start of
   the refactor. Some entries store η/β as a 1-element `Vector`, others as a scalar, so the
   scalar method threw `MethodError` on the vector ones. **Now exits 0.**
3. **`tikhonov_test.jl` registered in `runtests.jl`.** All seven test files are now registered
   (audited, not assumed).

**Two discoveries worth keeping:**

- **`stokes_optimization_test.jl` runs 93,868 assertions**, not "a few bare `@test`s". Without an
  enclosing `@testset` they reported into the ambient context, so the baseline recorded the file
  as "clean" and uncounted — **95% of the suite was unmonitored**. It now reports a number that a
  regression would move.
- **The suite no longer has an expected-failure file.** The old "tikhonov exits 1, that is
  expected" caveat is deleted from `CLAUDE.md`. A permanently-red file is precisely what hides a
  genuine new failure.

**`runtests.jl` still cannot execute here**: `ArgumentError: Package Aqua not found in current
path` — the documented `Pkg.test()` breakage (`test/Project.toml` lists only `smearFEM` in
`[deps]`, shadowing the root `[targets]`). So registering `tikhonov_test.jl` fixes the bookkeeping
but is **latent** until that is resolved; verification remains per-file, as `CLAUDE.md` prescribes.
The proper fix — adding `Test`/`Aqua` to `test/Project.toml` — was deliberately **not** bundled
into 5h: it is a dependency-resolution change that can affect precompilation, and it deserves its
own commit. Do **not** use `push!(LOAD_PATH, "@stdlib")`; it has poisoned the precompile cache
before.

**New baseline (all seven exit 0):** stokes 3770, stokes_optimization 93868, mesh_templates 144,
tikhonov 41, cost_functions 34, fem 9+4, verify_meshes 33.

## 2026-09-19: Phase 6 — optimiser consolidation (partial, by measurement)

The plan gated this as "the highest-risk `src/` change — the code that produced the paper's
fits", with "skip and record why" as a legitimate outcome. A longest-common-run analysis
(`difflib.SequenceMatcher` over comment/blank-stripped, whitespace-normalised lines) split the
answer rather than confirming either premise:

| pair | identical | longest contiguous run |
|---|---|---|
| GN vs Tikhonov | **62%** | **33 lines** |
| GN vs LM | 38% | 9 |
| Tikhonov vs LM | 44% | 9 |

**LM is legitimately different — left alone.** Trust-region gain ratio `ρ` for step acceptance,
rejects and restores `θ_prev`, adaptive `λ`, no line search. Its stats dict also returns only 6
keys (**no `simBorderPtsList`**), so routing it through the shared builder would have silently
added a key it never returned. Only the 3-line accumulation loop was shared with it.

**GN and Tikhonov genuinely duplicated** three blocks: a 16-line setup, a 17-line iteration
header, and a 33-line convergence/termination/stats block.

**Extracted (4 helpers):** `_accumulate_derivatives!` (all three), `_warn_ill_conditioned`,
`_check_stop`, `_fit_stats`.

**Deliberately NOT extracted:** the step computation and step acceptance — the parts that
actually differ. `p = t∂2d \\ t∂d` (GN, with a damped `+reg·I` fallback) vs
`(t∂2d/len_d + ∇²R) \\ (t∂d/len_d + ∇R)` (Tikhonov — note it normalises the data term by `len_d`
and GN does not) vs LM's adaptive damping. Forcing these together would be a correctness
regression dressed as cleanup.

**One case needed care:** GN's ill-conditioning `if` does not merely warn — it computes the
damped step inside it, while Tikhonov's only warns. So `_warn_ill_conditioned` returns
`(condition_number, ill_conditioned)` and each function keeps its own branch; output ordering
and arithmetic are unchanged.

**Verification — bit-for-bit.** Baseline captured *before* any edit from a 7-configuration
harness (`:gn`, five `:gn_tikhonov` variants incl. λ_scale=0/1/1e4/vector and a prior θ_p, and
`:lm`) mirroring `tikhonov_test.jl`'s setup (ne=6, 5 steps), dumping η, β, iteration count and
every `cost_list` entry at `%.17g`. Post-refactor output is **identical, all 47 lines**. Full
suite also unchanged: stokes 3770, stokes_optimization 93868, mesh_templates 144, tikhonov 41,
cost_functions 34, fem 9+4, verify_meshes 33.

Net 848 → 892 lines: four documented helpers cost more than the duplication they remove. **The
gain is not line count** — it is that the convergence thresholds now live in one place instead of
two, the same single-point-of-truth argument as the `window_dirs` skip-list.

## 2026-09-19: Phase 7 — test_opt_stokes.jl dedup (7.1, 7.2, 7.5 done; 7.3 skipped; 7.4 open)

**7.1 — `_window_subdirs(exp_path)` extracted (the plan's highest-value item).** The identical
skip-list plus its 8-line explanatory comment was copy-pasted in `replot`, `post_analysis_bulk`
and `post_analysis_real`; editing two of three copies would silently reintroduce the
`single_window` NaN bug. Now one helper, pure extraction, filtering logic untouched.
**Verified on real data**: across 16 experiment directories in the synthetic-bulk and physical
trees, `_window_subdirs` returns byte-identical lists to the inline filter — 0 mismatches.

> **Finding, not acted on:** `replot` still has two branches at (now) ~2948 and ~3125 testing
> `window_dir == "single_window"` / `!= "single_window"`, **inside the very loop that filters
> `single_window` out**. They are unreachable — and were already unreachable before 7.1, since
> the old skip-list `continue`d at the top of the same loop. They clearly once plotted
> `single_window` with a special range, which suggests the 2026-09-16 skip may have been
> **over-applied to `replot`**, silently dropping those per-experiment plots. The skip is
> unambiguously right for the two `post_analysis_*` functions (it fixed the n=12 / NaN bug);
> whether `replot` should also skip it is a separate question worth answering.

**7.2 — docstring misattachment fixed.** `_npts(p) = ...` sat between
`iteration_contour_metrics`'s docstring and the function, so Julia bound that 3636-char
docstring to `_npts`. Moved `_npts` above it; verified the docstring now binds to
`iteration_contour_metrics`.

**7.3 — SKIPPED, premise wrong.** The plan calls these "26 leftover `printstyled` calls". They
are not leftovers. The file already uses **57 `@info`, 51 `@debug`, 41 `@warn` and zero
`println`**, and all three tiers appear within three consecutive lines — `printstyled` is a
deliberate always-visible tier, colour-coded by nesting depth (green=directory, blue=element
size, cyan=sim time, magenta=experiment) for watching multi-hour batches. 13 of the 26 are in
`optimize` itself. Converting them makes batch progress invisible by default and destroys the
hierarchy — exactly what `CLAUDE.md`'s `println` exception exists to prevent.

**7.5 — partial; the plan over-reached.** Removed the two commented-out alternate `PLOT_CONFIG`
blocks. **Only 3 of the 9 globals could be `const`-ified** — `end_obs_win`,
`eta_beta_plt_width`, `eta_beta_plt_height`. The other six (`fs`, `plt_height`, `plt_width`,
`plt_lft_margin`, `plt_right_margin`, `plt_top_margin`) are **reassigned by `set_plot_config`**
at runtime; `const` would hard-error. The plan said "const-ify the load-once globals (lines
27-65)" without distinguishing them.

**7.4 — NOT acted on, needs a decision** (the plan says "ask before acting"). This is deferred
item 11: `plot_results`'s entire per-viscosity `post_analysis_*` dispatch is commented out, and
`main()`'s docstring claims it runs "the full pipeline" while its batch calls are commented out
and only `plot_results()` runs.

## 2026-09-19: single_window restored for replot (only), with a completeness guard

Follow-up to the Phase 7.1 finding. `_window_subdirs` gained `keep_single_window::Bool=false`,
and **only `replot` passes `true`**.

**The asymmetry is deliberate and must stay.** In `post_analysis_bulk`/`post_analysis_real` the
exclusion is load-bearing — it is what fixed the n=12 / `h_pred/h_gt` NaN bug, and re-including
`single_window` there would reintroduce it. `replot` is different: it draws one experiment at a
time and already had the machinery — the `window_dir == "single_window"` branches plotting over
the first window's range, and `pred_is_windowed` detecting the differing `pred_h.csv` length.
Those branches were not vestigial, they were **orphaned by an over-broad filter** applied to all
three call sites on 2026-09-16.

**Empty-directory safety:** `replot`'s window loop now calls `_skip_incomplete(win_exp_path) &&
continue` — reusing the guard the two post-analysis loops already had rather than adding a new
one. Without it an empty `single_window` throws on `read_json(datapath(…,
"experiment_parameters"))`, the loop's first read. Verified both branches: empty dir → listed
but skipped; populated dir → processed.

**Where `single_window` actually lives:** 12 directories, **all under `Carreau`** (plus a
separate `syn_data/single_window_test` tree, unexamined). None in the Stokes bulk tree — which
is why the Stokes bulk post-analysis reported a clean n=6 earlier while Carreau reported n=5.

**End-to-end verification:** `replot` on Carreau replicate 3 exits 0, processes *both* windows at
501 time steps each, and writes PDFs into both `multi_window/plots` and `single_window/plots`.
Before this change the `single_window` set was never regenerated.

## 2026-09-19: `Pkg.test()` FIXED, and 7.4 resolved (batches re-enabled)

**`Pkg.test()` works.** It had been documented as broken for the whole refactor. The recorded
fix ("add `Test`/`Aqua` to `test/Project.toml`") was not quite right — there were **two** faults:

1. **Duplicate mechanisms.** The root `Project.toml` already had a complete `[extras]`/`[targets]`
   block. But a `test/Project.toml` containing only `smearFEM` also existed, and when that file
   is present Pkg uses it *instead of* `[targets]`. Populating it would mean maintaining the dep
   list twice; **removing** it (and its `Manifest.toml`) lets the already-correct root block work.
2. **`[targets]` was itself incomplete.** `cost_functions_test.jl` does `using ... Random ...`,
   and `Random` was in neither `[deps]` nor `[extras]`. Even after removing the shadow,
   resolution would still have failed — later and less obviously. Added to both.

Verified: `Pkg.test()` resolves a temp env with **Aqua v0.8.18**, precompiles it, and runs the
suite. **Do not reintroduce `test/Project.toml`**, and do not use
`push!(LOAD_PATH, "@stdlib")` — that has poisoned the precompile cache before.

**7.4 resolved — user chose "re-enable everything".** In `plot_results` the
`post_analysis_const/bulk/real` dispatch is uncommented, so cross-replicate statistics now
regenerate alongside the plots. In `main()` the three `optimize_*(false)` batches are
uncommented and `data_types` is actually passed to `plot_results` (it had been assigned and
ignored); the dead `avoid_dirs` local is gone. Docstring updated to state plainly that this is a
**multi-hour** run and that `plot_results()` alone regenerates figures without refitting.

> **The script gate is now load-bearing.** `paper_1.jl` does
> `include(".../test_opt_stokes.jl")`. With `optimize_*` live, an ungated include would launch
> hours of refitting. Verified: include takes 9.4 s, `main` is defined but unrun. **Never remove
> that gate.**

**Tet/Tri data sweep — nothing to discard.** Every result tree in `SMEAR-DataFiles` is Hex
(`Hex2_6` x13, `Hex2_16` x9, plus single `Hex2_8/4/2/10` and `Hex_2`); **zero Tet trees exist**.
The 21 paths matching "tet|tri" are false positives — `me-tri-cs` and `mesh_metric_bias`. So the
simplex quadrature bug corrupted no stored data at all: it was purely latent, consistent with
Tet having been unreachable since the geometry-dispatch refactor.

## 2026-09-20: `Pkg.test()` passes — 97,912 tests, 22m32s

First successful `Pkg.test()` in this repo. See the 2026-09-19 entry for the two faults. The
number is worth recording because ~96% of it is `stokes_optimization_test.jl`'s 93,868
assertions, which ran uncounted until Phase 5h gave that file a `@testset`.

Breakdown: stokes 3770 · stokes_optimization 93868 · mesh_templates 144 · tikhonov 41 ·
cost_functions 34 · fem 9+4 · verify_meshes 33 · qa (Aqua) the remainder.

## 2026-09-20: Q4 (`isatty`) resolved — it was hiding a live defect

The plan's open question asked whether the `const isatty = Base.isatty` alias in `smearFEM.jl`
was worth replacing by fixing "the caller that references `smearFEM.isatty` incorrectly".
Investigating it answered both halves and found a real bug:

1. **There is no such caller.** Grepped `smearFEM.jl` *and* the sibling `smearPerception` —
   nothing references `smearFEM.isatty`. The alias protected code that does not exist.
2. **`isatty` does not exist in Julia 1.12 at all** — not `Base.isatty`, not `Base.Libc.isatty`,
   not bare. So `isdefined(Base, :isatty)` was **false**, the guard's `else` branch always won,
   and `const isatty = (io->false)` meant `_isatty_default()` returned `false` unconditionally.
   **`progress_guard` therefore always returned `NonTtyProgress`, even in a live terminal** — the
   redrawing progress bar had been silently dead.

**Fix:** deleted the alias, and replaced `progress_guard`'s ~30 lines of probing
(`_get_default_stdout` tried `Base.STDOUT` and `Main.STDOUT`, both Julia-0.6 names that do not
exist; `_isatty_default` wrapped the call in try/catch; both were nested *inside* `progress_guard`
so they were redefined on every call) with the one check that is correct on current Julia:

```julia
if stdout isa Base.TTY
```

**Verified in both contexts**, which is the only way to test this: piped → `NonTtyProgress`
(unchanged); real terminal (forced with `script -qec`) → `ProgressMeter.Progress` (**restored**).
Zero `isatty` references remain in `src/`.

**Lesson worth keeping:** a `isdefined(Base, :x)` feature-guard with a silent fallback hides the
failure permanently once upstream drops `x`. This one degraded a UI feature, but the same shape
around a numerical fallback would be far worse. There are no other `isdefined(Base, ...)` guards
in `src/` — checked.

## 2026-09-20: deferred-list pass — Q2, #10, #7, #8, #9 closed

**Q2 (`figures.jl` script gate) — resolved by measurement, not judgement.** The plan guessed the
partial gate was deliberate. In fact **exactly 1 of 19 public functions refits**:
`run_lambda_sweep`, which calls `optimize`. Everything else in all four parts — including Part
2's own `lambda_sweep_table`/`plot_lambda_sweep`/`plot_lambda_contour_error` — only reads. So
"Part 1 only" had no rationale. The gate now runs 8 entry points across all four parts and
excludes `run_lambda_sweep` alone, with the rule stated inline.
- It had to **move to the end of the file**: at line 533 it could not reference
  `plot_beta_bounding` (defined at 1539). That constraint is probably why it only ever
  covered Part 1.
- Each call is wrapped so one missing dataset warns and the rest still regenerate.
- Verified end-to-end: all 8 parts ran, zero failures.

**#10 `aruco_accuracy.jl` — was broken three layers deep, now runs.** My deferred note was
wrong in one detail and incomplete in another:
1. Read path had a spurious `physical_data/` segment. (as recorded)
2. `set_file` **was** present — but written `set_file(dirname(savepath))`, creating the *parent*
   of `plots` rather than `plots`. My note said it was absent; it was misapplied.
3. **A third bug the first two hid:** once it could read the file, `BoundsError: 115-element
   Vector at index [1:162]`. The script builds one time axis from `stage_separation/frame_index`
   (162 samples) and used it for the plate figure too — but `plate_separation` is a separate,
   shorter acquisition (115 samples; `mold_b` is 146 again) with no `frame_index` of its own.
   It now derives its own axis as index÷fps, the same way the stage axis is built.
   **Caveat:** that assumes the 115 plate samples are consecutive frames at the recorded fps.
   The file does not state it. The reported scalars do not depend on it; only the x-axis does.
Runs clean now, first time since 2026-07-14: stage separation 107.663 ± 0.138 mm (n=162),
drift −0.109 mm, plate scale 1.018 (residual 0.18 mm vs 10.0 mm).

**#7 dead code — the list said 3, a fresh scan found 7.** Deleted 5: `_normalize_field`,
`_truncate_colormap` (`plotting.jl`), `_read_sparse_mat` (`io.jl`), `closest_point_contour`,
`fit_curve_2D` (`PostProcess.jl`). **Restored 2 on the user's instruction — "1D 2D 3D meshing
functions should not be touched":** `_meshgrid_ring` (`meshes/mesh_structured.jl`) and
`_second_derivative_pairs` (`fem.jl`, branches on `ndim == 1,2,3`). **`src/fem/meshes/` is
off-limits for dead-code removal** — unused there means held for dimensional support, not
deletable.

**#1 `SqueezeFlow.model` deleted** — and with it the documented guideline exception. It was the
only abstractly-typed field, so it forced "defaults for every field" to carry a caveat.
`SqueezeFlow()` now constructs bare with all 8 fields defaulted.

**#8 comments — 181 restating comments removed** from `run_example.jl` (91),
`stokes_solver.jl` (84), `io.jl` (5), `plotting.jl` (1). Verified **comment-only: zero code-text
changes** in every file. `src/fem/meshes/` excluded. **Deliberately kept** anything the code does
not say: the `# Jacobian matrix [dx/dxi ...]` layout notes, `# *2 because we have two surfaces`,
`# second derivatives vanish for linear basis`, `# slip boundary condition only affects the
tangential components`, the `(for ndof = 1) / ...` dual-meaning notes, `# x direction` on loop
indices, and the `# Meshes.jl` export-list file tags.

**#9 `μu_btm`/`μu_side` — now configurable, not deleted** (user's call). They are keyword
arguments on `simulate` and `stokes_single_step_force`, defaulting to `0.0`, documented on
`simulate`. Verified: defaults are **bit-identical** to the old hardcoded zeros, and setting
`μu_btm=0.05` genuinely changes the solution (step 1: −0.022295 → −0.021670, less net
compression from a driven bottom plate — the right direction). This also gives the
boundary-key fix teeth: `q_d[:bottom]`/`q_d[:border]` now matter because they can be non-zero.

**Deferred list: 13 → 9 open.** Closed: #1, #7 (partly — 5 of 7, 2 restored by instruction),
#8, #9, #10, #11. Still open: #2 (`q_d` dense round-trip), #3 (`get_c_mat` docstring), #4
(`plot_covariance!` export comment), #5 (`simulate` output empty under velocity control),
#6 (`simulate_single_tstep_stokes` bypasses `get_mesh_dir()`), #12 (`const_vel` stale name),
#13 (six untraced "Incomplete run" warnings).

## 2026-09-20: estimate/predict extraction — the paper's method moved into src/

User's architecture call, verified before acting: `estimate` and `predict` are **core library**
functions (every symbol they need — `fit_model`, `update_model!`, `reset_model!`, `simulate`,
`get_height`, and the three types — is already exported by `smearFEM`; neither touches
`datapath`, `exp_params` or anything paper-local), while orchestration and I/O stay in
`paper_1/`. `set_time_window` moved too, as Eq. 20 of the same formulation.

**New: `src/optimization/window_estimation.jl`** — the complete moving-window formulation of
Section 3:
- `set_time_window` — Eq. 20, `w_k = [t_k, t_{k+1}]`, moved verbatim (109 lines, was
  self-contained).
- `estimate_window` — Eq. 25, `θ_k* = argmin_θ d_k(θ)`, **plus step (iii.c)**: it overwrites
  `θ` in place so it seeds the next window (`θ̂_{k+1} ← θ_k*`) and calls `update_model!` so
  `M_{k+1,0} ← M_{k,N_k}`. Both mutations are documented — a caller needing the pre-fit state
  must copy first.
- `predict_window` — the k → k+1 prediction under a fixed preceding estimate; `reset_model!`
  first so it starts from the committed reference rather than wherever the last prediction left
  the mesh.
All three exported.

**Duplication removed.** The k→k+1 prediction previously existed **twice** — inline in
`optimize`'s multi-window loop and again in `run_window_predictions` (which `predict` calls from
disk). Both now call `predict_window`. That was the same single-point-of-truth hazard as the
`window_dirs` skip-list.

`pipeline.jl`: 5020 → 4911 lines.

**NOT done, deliberately:** splitting `optimize` (776 lines) into per-concern functions. That is
the riskier half and needs baselines for the `constant` and `physical` branches too — the
baseline below covers only `synthetic`/`bulk_viscosity`/`multi_window`/`:gn`.

**Verification approach — and why the first attempt was abandoned.** `optimize` at the
production `ne=6` ran **1h25m without finishing** (~108 full 50-step simulations; GN iterations
plus every line-search evaluation each cost one). Two baselines plus a post-change run would
have been 6+ hours, so that run was killed and the harness re-cut at **`ne=4`** — same branch,
same loop, ~34 min per run. Both runs therefore sit on the *same* `src/`, which also removes the
staleness problem the original before/after pair existed to solve.

Before-run: 2014 s, **4553 CSVs**. The after-run is compared file-by-file; see the next entry
for the result.

## 2026-09-20: extraction VERIFIED — 4553/4553 CSVs byte-identical

Before-run 2014 s, after-run 2002 s, **4553 CSVs each, all byte-identical**. The only differing
file is `logs/time_log.txt`, and only in its wall-clock fields and the `filepath_res` path that
the harness varies deliberately. `set_time_window`/`estimate_window`/`predict_window` are
therefore a pure extraction on the `synthetic`/`bulk_viscosity`/`multi_window`/`:gn` path.

**The verification earned its cost — the first after-run failed.** `predict_window` was typed
`θ_prev::AbstractVector{<:Real}` but both call sites pass a tuple, and `Tuple` is not an
`AbstractVector`; the run died 535 s in with a `MethodError`. Signature widened to
`Union{AbstractVector{<:Real},Tuple{Real,Real}}`.

Note the bug was in the *prediction* path — the one place two implementations were being merged
into one, i.e. exactly where a mistake was most likely.

**Process lesson:** run a ~1 min smoke test exercising the new functions with the *real*
argument types before committing 34 min to a full run. A cheap gate first would have caught this
immediately. The smoke test now lives at `scratchpad/smoke_ep.jl` in shape: build a tiny
`def_problem`, call `estimate_window` (checks it recovers η=β=100 and mutates `θ` in place per
step iii.c), then `predict_window` with both a tuple and a vector.

**Coverage caveat, unchanged:** this covers one path only. The `constant`-viscosity branch,
`single_window` mode and `physical` data are NOT exercised by this baseline. They share
`optimize`'s setup code, which the extraction did not touch — but if the deferred per-concern
split of `optimize` ever happens, it needs its own baselines for those branches.

## 2026-10-12: publish docs pass — README / CONTRIBUTING / coding_guide brought in line with code

Audit of README.md, CONTRIBUTING.md and docs/coding_guide.md against the actual source. Fixed:
- README: `def_problem` exists only for `Cylinder`/`Cuboid` (README implied all 5 geometries);
  clamp bounds are `[1e-12, 1e12]` for both η and β (README and `_val_check`'s own docstring
  said `[1e-3,1e5]`/`[1e-3,1e8]`); `experiments/verify_meshes.jl` → now a test; test list
  completed; layout table covers config/utils/cost_functions/window_estimation/statistics.
- **Julia floor raised `1.6.7` → `1.11`** in Project.toml + README. Stdlib compat pins
  (Dates/Logging 1.11.0, Statistics 1.11.1) already made <1.11 unresolvable; CI only tests 1.11.
- `docs/coding_guide.md` rewritten: it described a long-gone layout (`src/examples/`,
  `Meshgrid1D/2D/3D`, `MeshgridCube`, `meshgrid_cube`, `init_cylinder`, `C_vol` on
  MeshgridCylinder, Makie). Mesh field is `volume_element_shape` (+ `surface_element_shape`),
  not `element_shape` — the `AbstractMeshgrid` docstring had the same error, also fixed.
- `docs/src/index.md`: `pkg "add smearFEM"` was invalid syntax and the package is unregistered.
- **35 `printstyled` calls** in `smearOptimize.jl` (33) and `run_example.jl` (2) converted —
  the 2026-09-17 `println` sweep missed them. Mapping: `[WARNING]` → `@warn`; start /
  iteration / converged / complete → `@info`; per-step `[ACCEPT]`/`[REJECT]`/`[DAMPED]` and the
  Tikhonov prior/data-precision line → `@debug`. Plus 11 commented-out `println`/`display` lines
  deleted.
- Four internal notes moved `docs/` → `claud_docs/` and untracked (`git rm --cached`):
  meshes_refactor_plan.md, refactor_element_basis_split.md, data_migration_view_level.md,
  webserever.bash.txt.

`StaticArrays` (declared, zero uses in src/, experiments/, test/) removed via `Pkg.rm`; Aqua 7/7.

## 2026-10-12: GitLab mirror synced — gitlab.tue.nl/robotics-lab/soft-robotics/smear-fem

Pushed `6ab3553` to GitLab `main` (fast-forward from `466186f`). Local checkout of that repo is
`../smear-fem`. It is NOT a plain copy of this repo — keep these GitLab-only differences on every
sync: `.gitlab-ci.yml` + `docs/make.jl` (GitLab Pages, no `deploydocs`), `config.toml.example` at
repo root, README/CONTRIBUTING/docs-index links pointing at gitlab.tue.nl, no `.github/`.
Sync method that worked: `git archive HEAD` (tracked files only — a raw `cp` leaks `paper_1.tex`,
`CLAUDE.md`, mesh caches, because GitLab's `.gitignore` lacked those rules) into a fresh clone.
README docs/API links point at GitHub Pages (`soshalaw.github.io/smearFEM.jl/dev/`) on the user's instruction (`c67aaea`) — unsure gitlab.tue.nl can host Pages. Everything else links to GitLab.

**GitLab `smear-fem` = paper 1 only (owner, 2026-11-09).** Paper-1 code = `features/tet_mesh`
@ `4578f67` (what GitLab `main` mirrors) + `07594e9` (contour sensitivities rotated with camera
view) + `7c93012` (reset Gmsh options per mesh). The other `features/realtime_solver` commits
(`409421a` real-time simulate, `1e2938e`, `ed36680`, `d19ff68`) came later and belong to paper 2 —
do NOT sync them to GitLab. There is no `paper1` branch on GitHub; `paper_2` is the paper-2 line.
2026-11-09: committed in `../smear-fem` (NOT pushed; GitLab unreachable from the sandbox): `f49a9f8`
paper_1 scripts read physical contours + `video_metadata` from `img_data/<view>/` (owner: paper 1;
`optimize` already read `img_data/view_1/`, so the scoring code had been reading the wrong, flat
path), then `223be28` = `07594e9`, `8b09991` = `7c93012` (via `git am`). The `img_data/<view>` fix
exists only on GitLab — GitHub's `features/tet_mesh`/`realtime_solver` still read the flat path.

## 2026-10-12: GitLab CI OOM — measured test memory (Julia 1.12 local, Pkg.test)

GitLab runner is a Kubernetes executor ("Error in container build ... OOMKilled", exit 137).
`JULIA_NUM_PRECOMPILE_TASKS: "2"` (a9c78d7) got precompilation through; the kill moved to the
test run. Suite split via `SMEAR_TEST_GROUP=fast|slow|all` (runtests.jl, default all).
Peak RSS: fast group + coverage **1.90 GB** (15 min; 7.4 min without coverage);
slow group (`verify_meshes_test.jl`) **~4.8-5.0 GB** (12-17 min). `--heap-size-hint=2G` changes
neither — it's live mesh/solver data, not uncollected garbage, so don't retry GC tuning.
Unused test extras BenchmarkTools/Images/ProfileView dropped (4578f67 / a9c78d7).

## 2026-10-13: real-time solver — IN PROGRESS on branch `features/realtime_solver` (uncommitted)

**Goal (user):** forward prediction at **50 Hz with dt = 0.1 s**, i.e. one simulated step in
**≤ 20 ms** wall time, and the fast path must live **inside the fitting code** (`simulate`, so
`fit_model` gets it too, sensitivities included). User asked to stay in Julia after discussion
(C++ port buys nothing: UMFPACK is already C; the slowness was allocation, fixable in Julia).

**Baseline (Hex2_6 cylinder, 1885 u-nodes, 287 p-nodes, 192 el, saddle 5653 DOF, 3 views):
~600 ms/step.** Breakdown: sparse LU ~165 ms, `assemble_system_A` 155 ms (139 MB alloc/call),
`_B` 35 ms, M via hvcat + `C'*A*C` products ~11%, `_get_2D_data(GRAD=true)` ~20 ms.

**Done so far (state when stopped): ~157 ms/step before the last two tweaks, not re-timed since.**
- New file `src/solver/stokes_force_system.jl` (included after stokes_solver.jl, nothing exported):
  `ForceSystem` struct, `_force_system` (fixed sparsity pattern + element→nzval position maps),
  `_assemble_force_system!` (threaded element kernels, scatter into `nz_visc`/`nz_slip`/`nz_div`,
  `K.nzval = η nz_visc + β nz_slip + nz_div`), `_lagged_solve!` (iterative refinement against a
  stale UMFPACK factorization, `lu!` refactor when > `refactor_after` corrections or no
  convergence), `_extrapolate_guess!`.
- Key fact that makes it work: `C_uc` and `q_top` are disjoint 0/1 selection columns (checked
  numerically), so M = [T'AT T'B; B'T 0] with T = [C_uc q_top] is assembled directly; unknown
  order kept as [q_f; p; μ]. dM/dη = pattern with `nz_visc`, dM/dβ = `nz_slip`; RHS is
  [0;…;F], θ-independent, so sensitivities are M ∂sol/∂θ = −(∂M/∂θ) sol (one 2-column solve).
- **Gotcha: `BasisFunctionCache` is `NTuple{7, Any}`** — first version was 1.9 s/10 GB alloc
  from dynamic dispatch. Fixed by function barriers with concretely typed kernel args
  (`_element_matrices!`, `_slip_faces!`). Assembly now **10 ms, 129 kB** (was 359 ms).
- Viscous element block written as K[(a,i),(b,j)] = w(δij ∇Na·∇Nb + ∂jNa ∂iNb) — equals
  2wBCB' with the "standard" C = diag(1,1,1,½,½,½).
- `simulate` force branch rewired (old M/dMdη/dMdβ build, the `@debug` block that used A/B/M,
  and the per-step `lu` removed). Throws `ArgumentError` if `μu_btm`/`μu_side` ≠ 0 (all call
  sites pass 0; fast path assumes q_d = 0). Velocity-control branch untouched.
- **Aliasing gotcha:** `sol` is now reused in place, so `p = copy(p_f)'` — a bare view would
  make every stored pressure in the history equal the last step.

**Verification done:** M vs old construction max rel diff 1.1e-15 (initial) / 1.9e-15 (deformed
mesh). Full `simulate` outputs (all 10 return values, 40 steps, constant + bulk_viscosity) vs
pre-change reference: ≤ 1.2e-11 rel. **That diff was with tol=1e-12 and no extrapolation.**

**NOT yet done / next steps:**
1. Re-run the before/after diff after the last change (tol 1e-10 + `_extrapolate_guess!`).
   Scripts in the session scratchpad are gone after reboot: reference = run old `simulate`
   (git stash) on Cylinder(25,40), ne=6, η=β=100, F=-9518.61, 40 steps dt=0.1, views 0/30/60,
   `serialize` the return tuple; diff each element.
2. Run the test suite (`Pkg.test()`, or fast group `SMEAR_TEST_GROUP=fast`) — never run on this
   branch yet. `stokes_optimization_test.jl` exercises fits through the new path.
3. Remaining per-step cost: ~3 ms per UMFPACK triangular solve (memory-bound, 3.7M L+U nnz;
   UMFPACK IRSTEP already 0), 0.5 ms per K*x. With extrapolation the main solve takes 2–3
   corrections, sensitivities 3–4 (initial residual ~1e-6 vs ~1e-3 without). Refactor (`lu!`,
   146 ms, reuses symbolic) is synchronous → 50 Hz jitter; consider a background refactor or
   Krylov (GMRES, would need e.g. Krylov.jl — ask before adding deps) or MKL Pardiso.
4. `back_project` GRAD path is O(n²): `R*dxdθ[:,:,i]` is computed inside the per-node loop
   (PostProcess.jl ~line 240) — hoist it out of the j-loop; pure perf, same numbers.
5. Prediction-only flag to skip sensitivity solves + history pushes for the real-time loop.
6. Then decide whether the β/η scaling lookup or a ROM is still needed: under force control with
   fixed β/η, velocity ∝ 1/η exactly (pressure unchanged), so shape-vs-height depends only on
   κ = β/η for constant params — not yet checked numerically.
- `steps_since_factor` counts `_lagged_solve!` calls (2 per step), not time steps.
- Two `@debug` lines in `_lagged_solve!` log residual/corrections (`JULIA_DEBUG=smearFEM`).

## 2026-10-13 (later): real-time solver — 586 → ~17 ms/step, velocity control fixed

Continuation of the entry above; the step-by-step record with every measurement is
`claud_docs/realtime_solver_plan.md` (B1–B18, C1–C3). Goal restated by the user: **everything
≥ 50 Hz** (≤ 20 ms per 0.1 s step), force and velocity control, sensitivities included.

What moved the number, in order of impact:
- **One sensitivity solve, not two**: M = ηĀ + βb + D with a θ-free RHS is homogeneous, so
  η∂x/∂η + β∂x/∂β = −[u;0] (force) or [0;p;0] (velocity). Checked to 1e-14.
- **Better initial guess**: solve for the *unit* force/velocity response and scale by the
  control (immune to noisy measured force); cubic extrapolation of a unit-viscosity history.
  Offline the cubic guess is 5e-11 (constant η); in situ ~1e-8, because stored solutions
  carry tolerance-level residuals that a cubic amplifies ×15.
- **Tolerances** 1e-9 (state) / 1e-8 (sensitivities) relative residual: one correction per
  solve instead of two/three; outputs still ≤ 2.6e-9 from the pre-branch code.
- **Memory traffic, not flops**: the threaded scatter/gather was bandwidth-bound (no gain from
  threads until Int32 lists and fewer stored arrays); symmetric half of the element kernel;
  residuals as column-parallel Kᵀx (4×); ∂M/∂β on its own 8k-entry pattern (100×).
- Smaller items: cached SqueezeSystem per model (setup 766 → ~170 ms/call), hull-boundary and
  `back_project` loops in scalars (2D projection 2.6 → 0.77 ms), nodal velocity by index
  gather instead of an n×1 *sparse* matrix (3.5 → 0.13 ms).

Dead ends: GMRES (≤ 1 iteration saved), UMFPACK METIS/symmetric/"best" orderings (≤ 10 %),
η-rescaling of the stale factorization for bulk viscosity (kept — exact and cheap — but only
2.21 → 2.0 corrections; the poor *guess* was the real problem), and a **background
refactorization** on a pinned thread, built and then removed: A/B showed it slower in 40-step
runs (contention for cores/bandwidth/OpenBLAS threads; GC stalls while a long UMFPACK ccall
holds no safepoint) and only break-even in 200-step runs. Details in the plan's B1 entry.

Found along the way:
- **Velocity control was broken at HEAD** — `zero_matrix_p_q` only ever assigned in the force
  branch; never ran since v1.0.0. Reference for the rewrite came from a patched HEAD export.
- Julia 1.12 `-t auto` = 16 default + 1 interactive thread, and the main task runs on the
  interactive one, so `Threads.@spawn` work never lands there. On 1.11 or `-t N,0` a long task
  picked up by thread 1 while the sticky main task waits would block it.
- A GC requested while another thread is inside a long ccall (UMFPACK numeric factorization)
  waits for that call to return — background C work and GC-heavy Julia code do not mix.
- Benchmarks on this laptop drift ±2 ms run to run and badly when the user's browsers are
  active (load average 5.7 seen) — always compare configurations back to back.
- Top-level `BLAS.set_num_threads(Threads.nthreads())` in `src/smearFEM.jl` only runs at
  precompile time; runtime BLAS threads stay at 8. Not changed (global policy).

## 2026-10-14: Phase E — Pardiso backend (in progress, uncommitted)

User asked to reach 20 ms everywhere, "open to anything" without losing accuracy. Done: paired
z/w solve (concurrent on UMFPACK), register-accumulated element kernel (assembly 6.1 → 2.8 ms),
MKL Pardiso backend with UMFPACK fallback (factor 9.3 vs 150 ms, solve 1.3 vs 3.6 ms),
staleness-triggered refactor. Median ~9–12 ms/step, accuracy unchanged (≤ 2.5e-9). Gotchas:
Pardiso.jl Int32 indices (convert-per-call → GC spikes), explicit diagonal for symmetric MKL,
iparm(34) needed for bit-reproducible multithreaded results. Remaining: full test run, GC
pauses from `_get_2D_data` allocations, docs. Details: plan, Phase E.

## 2026-10-14: Phase E finished — MKL Pardiso, 2D projection, a multi-view gradient bug

- Pardiso backend completed: refactor at the start of the step after staleness is seen (no
  wasted round), `iparm(34)` for bit-reproducible multithreaded results, Int32 lower triangle.
- 2D projection 1.15 → 0.31 ms/step and 0.93 → 0.25 MB/step: no spline resampling unless
  WRITECONTOUR, scalar `back_project`, hull from `eachcol`, views in parallel.
- **Bug (pre-existing): `back_project` never rotated `dxdθ` by the view angle**, so 2D contour
  sensitivities were wrong (~12 % at 45°) for every view except 0°; multi-view Gauss-Newton fits
  used them. Found while rewriting `back_project`, confirmed by finite differences, fixed, test
  added. The pre-branch reference `gradList` is wrong for views 30°/60°.
- Median 9–12 ms/step, worst steady ~18–22 ms, step 1 ~22 ms; full suite 97,982 green in ~3 min.
- GC with Plots & co. loaded: young ~60–80 ms, full ~320 ms — explicit GC before the loop is
  not a fix; fewer returned outputs would be.

## 2026-10-14: what dropping the 2D projection would do; MKL facts corrected

- User asked what happens if the 2D camera projection is dropped (not needed for the next
  project steps). A/B (scratch copy of `simulate` without the three `_get_2D_data` calls,
  force/constant, 40 steps, 3 views, quiet machine): 3D results bit-identical; 10.96 → 10.46
  ms/step with sensitivities, 8.11 → 7.59 without; allocations 0.55 → 0.31 MB/step (GC
  pauses roughly half as often). Breaks: `fit_model` and all line searches (`contour_cost` on
  `simBorderPts`/`gradList`), cost functions, `window_estimation.jl`, paper_1 pipeline/
  figures/metrics, WRITECONTOUR/ANIMATE output, and the tests carrying ~96 % of the suite's
  assertions (stokes_optimization, tikhonov, cost_functions, the rotated-view testset).
  The projection only needs `pos3D` and `gradList_3d`, which `simulate` already returns, so it
  can move out of `simulate` (or behind a keyword) without losing anything. Awaiting decision.
- Corrected earlier claims about MKL: MKL_jll 2025.2 covers only x86-64 Linux/Windows (no
  macOS), artifacts ~730 MB on disk (not ~300), Intel Simplified Software License,
  `using Pardiso` +0.55 s. README said "(x86-64)" — now "(x86-64 Linux and Windows)".

## 2026-10-14: camera projection moved out of `simulate` (Phase F); Pardiso kept

- User: keep MKL Pardiso with the UMFPACK fallback; move the projection out of `simulate`
  (the next project steps need no camera).
- `simulate` now returns 7 outputs (`output, displacement, surface_pts_3D, pos3D, velocity,
  pressure, gradList_3d`). New exported `project_contours(mdl, pos3D, conditions; grad3D)` →
  `borderPts2DList, gradList, pos2D`; owns WRITECONTOUR and the 2D GIFs; threaded over time
  steps (~2.3 ms for 41 states vs ~0.5 ms/step inside the loop before). Fits call
  `_simulate_contours`. Updated: write_sim_data, paper_1 pipeline (9 sites), tests, README,
  coding guide.
- Verified bit-identical against references saved from the old code (sims in 3 modes, gn/lm/
  Tikhonov fits, written files). Only intended difference: the first frame's contour
  sensitivities are 2×nb×2 zeros instead of 3×nb×2 (consumers read rows 1:2 only).
- Found: `contour_cost` uses only the first view of each frame; the paper pipeline fits one
  view per call at 0/5/15/30/45°, so the back_project gradient bug (fixed earlier today)
  affected every per-view fit at 5–45°, not "multi-view fits" as first reported.

## 2026-10-14: next phase keeps the solver as is

- User: next phase = same solver, a list of applied forces as in paper 1, fitting as a
  post-processing step; online use comes later. Step-by-step API and model reduction are
  parked (plan, "Status after Phase F").
- The back_project gradient bug does not touch paper 1's numbers as far as the data shows:
  every fit tree is view_1 except one synthetic cube run (view_2–5, July 2026) that no
  paper script reads.

## 2026-10-14: real-time work committed as three commits

`07594e9` fix (rotated-view contour sensitivities, minimal fix on the old back_project),
`409421a` perf (solver; pre-move state rebuilt from the transcript, bit-identical to saved
references), `1e2938e` refactor (projection out of simulate). Built and tested in a scratch git
worktree (copy the gitignored Manifest.toml and mesh caches in), then `git reset` (mixed) moved
the branch without touching the working tree. Not pushed. The user's own edits stay uncommitted.

## 2026-10-14: first CI run of the branch — 13 mesh errors, pre-existing, fixed (7c93012)

CI (workflow_dispatch; pushes to feature branches don't trigger it) failed on Ubuntu, Windows
and macOS with the same 13 errors, all Gmsh mesh generation (mesh_templates_test, tet cases
of verify_meshes_test); every solver test passed, incl. Pardiso on Windows and the UMFPACK
fallback on macOS (97,856 passed each). Cause: no gmsh CLI on CI → Julia-API fallback in one
persistent Gmsh session, and gmsh.clear() keeps global options, so Mesh.RecombineAll from hex
templates leaked into tet/tri/line meshes. Reproduced locally with PATH hiding /usr/bin/gmsh;
fix `gmsh.option.restoreDefaults()` before each mesh → full suite 97,987/97,987 without CLI
and with an empty mesh cache. Old CI logs (May) expired (HTTP 410), so "red since May for the
same reason" is likely, not confirmed.

## 2026-10-14: parent-folder handoff docs; two documentation layers

`smear-modules/claude_docs/` holds handoffs from the claude.ai Project: `handoff.md` (dated log,
newest first) and `HANDOFF.md` (a Paper 2 handoff for Claude Code; perception notes belong in
`../smearPerception/claud_docs/`, not here — user, 2026-10-14: smearFEM.jl is for modeling). User:
the parent docs are the global, conceptual view; each module's `claud_docs/` the local view;
update both each session. Added a conceptual 2026-10-14 FE entry + status line to handoff.md and
corrected HANDOFF.md §1/§5/§6 Q3/§7 (FE = smearFEM.jl, ~10 ms/step on the paper-1 hex mesh,
tets not timed, forward model 3D-only). Paper 2 uses tet elements and a 3D closest-point cost —
the next FE-side items are a tet benchmark and that residual.

Same day: the user asked to merge `handoff.md` and `HANDOFF.md` into one. Now a single
`smear-modules/claude_docs/handoff.md`: intro, status at a glance, reference §0–§8 (the former
HANDOFF.md, numbering kept so its internal §/2.5 references hold), session log §9 (the former
handoff.md entries, newest first). Every line carried over except the old headers and four
deliberate edits; pre-merge copies were in the session scratchpad only.

CI on `7c93012` (run 38547028134, workflow_dispatch): all green — Ubuntu 10 min, Windows 13 min,
macOS 31 min (x64 under Rosetta, UMFPACK fallback), docs 3 min. First green CI on record since
at least May 2026.

The user confirmed the green CI themselves. Branch layout for the merge (2026-10-14):
`features/realtime_solver` = `features/tet_mesh` + our 4 commits; `tet_mesh` = `publish_ready`
+ 147 commits; neither is merged and no PR exists. `main` has 5 commits the branch lacks (the
PR #21 merge, a Codecov-flags CI change, a docs/make.jl fix, a .gitignore line, a dependabot
merge); a dry-run `git merge-tree` of the branch into `main` is clean. Merge the two together:
`tet_mesh` alone still has the Gmsh option leak, so its CI would be red.

2026-10-14 (afternoon), user: do not merge `features/realtime_solver` into `main` yet; the FE solver
stays as it is for now.

## 2026-10-15: Branch `features/linear_elasticity` — real-time elasticity, Stokes/optimization stripped

User request: find the branch with the linear elasticity implementation, make it a separate
branch independent of the Stokes model and the optimization functions, optimized for real-time.
Decisions (user, via questions): **strip** Stokes + optimization (not just decouple); implement
**both** the legacy squeeze and the paper-2 volume update; sensitivities **optional** (off by
default).

**Where the old code was.** `src/examples/squeeze_linear_elasticity.jl` (+ `test/linear_elasticity_test.jl`,
`scripts/elasticity/`) exists only on the OLD lineage (dev, IGA*, gmsh_intergration, gpu_optimization,
model_optimization, …). Newest: `features/gmsh_intergration` @ `2b066a7` (2026-05-01);
`gpu_optimization`'s copy differs only by a kwarg name. The current lineage (`main` → `tet_mesh` →
`realtime_solver`) never had it — `git merge-base` with gmsh_intergration is `ca8a2ce`, where the
file did not exist. Old code used the pre-refactor API (`FunctionClass` strings, `ne^ndim` sizing,
`meshgrid_cylinder` 6-tuple, camera contours inside `simulate`), so it was **re-implemented on the
current FEM core**, not merged. The legacy analytic test (frictionless uniaxial: u_z = εz,
u_r = −νεr) was kept as the oracle.

**Branched from `features/realtime_solver` @ `ed36680`.** Removed: `src/solver/{stokes_solver,
stokes_setup,squeeze_system,run_example}.jl`, `src/optimization/`, `src/fem/{scenarios,geometries}.jl`,
`src/analysis/{experiment_tree,statistical_analysis}.jl`, `src/io/analysis_plots.jl`,
`write_stokes_scene`/`_extract_p_from_u_nodes` (io.jl), `plot_matches`/`plot_covariance!`
(plotting.jl), the Stokes/optimization tests and experiments (stokes/, convergence_analysis/,
paper_1/, model_optimization/, visualizations/). Kept: meshes, fem.jl, PostProcess.jl (camera
observation model — neither Stokes nor optimization), io, config, pointcloud_metrics,
`aruco_accuracy.jl` (deleted later that day, see the last 2026-10-15 entry). Deps dropped (Aqua stale-deps): Colors, IterativeSolvers, LinearSolve,
Measures, Printf. `pointcloud_metrics.jl` had been getting `KDTree` from the deleted
cost_functions.jl — now imports NearestNeighbors/Statistics itself.

**New code.**
- `LinearElasticity(; mesh, λ, μ)` (models.jl) replaces the stale struct; `lame_parameters(E, ν)`.
  Units kPa (mm, kg·mm/s²).
- `BasisFunctionCache(mesh)` now one mesh, concrete fields `N, ΔN, w, N_s, ΔN_s, w_s` (was a
  Stokes u/p/x `NTuple{7,Any}`).
- `src/solver/elastic_system.jl` — `ElasticSystem`: fixed pattern on a `dof` map (3 × nNodes,
  0 = eliminated, shared unknowns allowed), gather lists, threaded element kernel writing μA+λL
  and L (`A = 2ε:ε`, same node-pair form as the Stokes viscous kernel; `L = div div`), slip b on
  its own small pattern (`dKdβ`), `_refined_solve!` (single-rhs port of `_lagged_solve!`, same
  `_stale`/`_refactor_now` policy), `_symv!` column-parallel product (K must stay symmetric).
- `src/solver/elastic_squeeze.jl` — `simulate(mdl, cParam; control="force"|"displacement", β,
  sensitivities)`: unknowns = all components except bottom z (eliminated) and top z (→ one plate
  unknown, last). Displacement control = identity row/col (`_prescribe_plate!`), reaction from the
  saved plate column. cParam = per-step INCREMENT (legacy semantics). Unit-response solve + cubic
  extrapolation, refactorize at step 1 of every call. Sensitivities: solves for ∂/∂λ (L) and ∂/∂β
  (b); ∂/∂μ from homogeneity (Σθ∂z/∂θ = −z force, 0 displacement). Returns a NamedTuple
  `(plate, displacement, pos3D, grad3D)`; grad3D (3, nNodes, 3) = [λ, μ, β].
- `src/solver/volume_update.jl` — `volume_update!(mdl, nodes, normals, d; β_table=0)`: u·n = d
  (tangential free), table u_z = 0 auto-added, rest traction-free. Constrained nodes rotated into a
  frame spanning their normals (Gram–Schmidt, several constraints per node OK), prescribed rotated
  unknowns → identity rows. Pattern = full 3N unconstrained K (all node-pair blocks are full 3×3),
  so the Pardiso symbolic analysis is reused whichever nodes are observed. `β_table` is
  `[not decided]` regularization.

**Gotchas found.**
- **`top_nodes`/`bottom_nodes` omit the nodes shared with the side** (structured cuboid Q2 ne=4:
  49 of 81 top-face nodes). First smoke test was 3.5 % off the analytic solution because the
  plate rims were unconstrained. Plate/table nodes now come from `unique(vec(IEN_top/IEN_bottom))`.
- **Gmsh cylinder `IEN_sides` is unset** (4×1 garbage) — use `side_nodes`.
- **`reset_mesh!` aliases `NodeList = initial_state`** (no copy): solvers must replace NodeList
  (`X = X + u`), never mutate it. Tested (`initial_state == X` after runs).
- `mesh.nNodes` through the abstractly typed `mdl.mesh` made `volume_update!`'s loops dynamic:
  34 → 19 ms after `nN::Int = ...`. Generic `mul!` on 3×3 views was 18 % of a call → explicit loops.
- β = 0 leaves plate rigid modes free (x, y translation, z rotation): use small β. Pardiso then
  perturbs pivots silently, so `_refactor!` warns when `iparm(14) > 0`.

**Verification (all by running code).** Kernel = B C Bᵀ to 2e-16 (Hex1/2, distorted). Global K =
dense assembly to 4e-17. Uniaxial squeeze: u_z to 1e-11 (Hex2), plate force = EAε to 1e-10 (Hex2),
1e-8 (Tet2 — the 1e-9 residual tol × near-frictionless conditioning; test uses rtol 1e-6).
Sensitivities vs central FD, one step: 1e-7…1e-5 rel. Volume update vs exact linear field
(normal strains + rigid z-rotation, zero shear on faces): 1e-15 on Hex2, Tet1, Tet2. Mutation
test: `TET_MASTER_VOLUME = 1/6` makes the Tet force tests fail (guard works; replaces the deleted
`verify_meshes_test.jl`). `Pkg.test()`: **221/221, ~1 min**.

**Performance (Pardiso, 8 threads, paper-1 cylinder elem 6 mm, 12.5 % compression in 100 steps).**
Hex Q2 1885 nodes (n = 5366, nnz 862k): step median 7.2 ms / max 16 ms; with sensitivities
15.7 / 29 ms (17 % of steps > 20 ms — the refactorization steps). Tet P2 2555 nodes (n = 7128):
6.9 / 19 ms; sens 14.3 / 37 ms. Breakdown: assembly 2.2 ms (kernel 0.8, gather ~1.3), Pardiso
refactor ~9 ms every ~10 steps, solve ~1 ms, ~1 refinement round per solve. Combining μA+λL in
the kernel (instead of gathering A and L separately) and slip on its own pattern took assembly
7.3 → 2.2 ms. Volume update ~20 ms (half of it the fresh numeric factorization). Pattern build
~1.5 s once per mesh (cached in a WeakKeyDict).

**Open / not done.** Sensitivity-step spikes need a background refactorization (not built).
Nothing committed yet at the time of writing (user had not asked).

## 2026-10-15 (later): verification pass on `features/linear_elasticity` — what it found

User asked "did you check everything?". Ran the checks that had been skipped:

- **UMFPACK fallback** (every Mac/ARM machine, macOS CI): forced via
  `@eval smearFEM _sparse_lu(K::SparseMatrixCSC{Float64,Int}) = _Umfpack(nothing)` and ran the
  elasticity tests: all pass.
- **Gmsh Julia-API path** (what CI uses): `env PATH=/nonexistent <abs julia path>`, test file
  `include_string`-ed with `MESH_DIR` swapped for a scratch copy of `mesh_files/templates`, so the
  repo cache was untouched and every Tet box was generated by gmsh_jll: all pass.
- **Docs**: `docs/make.jl` + `doctest(smearFEM)` in a scratch env (Documenter + dev'd smearFEM, not
  the repo's docs/Project.toml, which pulls PyCall/Conda): both exit 0; only warnings are 54
  docstrings not in the manual (warnonly) and the skipped local deploy.
- **BUG (fixed): UMFPACK hides a singular stiffness.** The earlier comment "UMFPACK fails loudly"
  was false: `lu`/`lu!` keep rounding-level pivots, so a volume update with radial normals and
  `β_table = 0` silently returned an arbitrary 0.27 mm rigid rotation (Pardiso: 0.004 mm, and it
  warned). Now `_singular(f)`: Pardiso `iparm(14) > 0`; UMFPACK
  `F.info[LibSuiteSparse.UMFPACK_RCOND + 1] < 1e-12` (min|diag U|/max|diag U|: ~1e-15 singular,
  2.5e-9 for β = 1e-9 squeeze, ~1e-2 volume update with any table slip). `_refactor!` warns on
  either; new testset "singular stiffness is reported" (`@test_logs`, both backends). Relies on the
  `UmfpackLU.info` field (SparseArrays internals, present since 1.9).
- **BUG (fixed): `experiments/aruco_accuracy.jl` broke** — `using Measures` (for `pt`) after I
  dropped Measures from Project.toml. Now `using Plots, Plots.PlotMeasures`. Include + gate verified;
  `main()` not run (needs the calibration data, writes into the data tree). Moot: the script was
  deleted later that day (next entry).
- **Wrong number (fixed in README):** "pattern build ~1.5 s" was compilation. Compiled: 0.15–0.5 s.
- **Wrong scenario label (fixed):** the README timing table said "12.5 % over 100 steps" but its
  numbers came from a force run of unknown compression. Re-measured (browser active), 100 × 0.05 mm
  displacement steps = 12.5 %; force −25/step = 10.9 %, same within 0.5 ms:
  Pardiso Hex2 6.9 (max 17) ms, sens 15.0 (28) ms, 7/99 steps > 20 ms; Tet2 6.5 (17), sens 14.4
  (27); first step 17–27 ms; volume update 20 ms. UMFPACK: 7.7–7.8 ms (max 15–20; it never
  refactorizes after step 1, refinement keeps up), sens 22–24 ms (48–76/99 > 20 ms), first step
  130–175 ms, volume update 130–160 ms.
- **Multi-step sensitivity accuracy** (frozen geometry) vs FD of the full run: force 1/10/25 steps
  (0/0.2/0.6 % compression): ~1e-6 / 0.2 % / 0.5 %; displacement (0.5/5/12.5 %): ~1e-7 / 1.3 % /
  3.4 % (worst of λ, μ, β). Now stated in the `simulate` docstring and README.
- Julia 1.11 (the CI version) is NOT installed locally (only 1.12.6) — untested until CI runs.
- `Pkg.test()`: **225/225**, exit 0, no stray warnings (~1 min).

## 2026-10-15 (later): `aruco_accuracy.jl` removed — user: not needed on any branch

- Only three branch tips had it: `features/tet_mesh` (4578f67), `features/realtime_solver`
  (ed36680) and `features/linear_elasticity`. Checked with `git ls-tree` on every local and remote
  ref, after fetching the first two (their remote tips matched the local ones). Not on `main`,
  `dev`, `publish_ready` or any other branch.
- `features/linear_elasticity`: `git rm -f` (my `Plots.PlotMeasures` fix went with it); the README
  layout row no longer lists it. No other tracked file referred to it, so neither the package nor
  the tests change (Aqua stale-deps already passed: every dep is used by `src/`).
- The other two branches: the one-file removal commits, made from temporary worktrees so this
  checkout's uncommitted work stays untouched, were **denied by the auto-mode classifier ("Modify
  Shared Resources")**. Nothing was applied (worktree list and both tips checked); waiting for the
  user. Nothing else on those branches refers to the script. `plot_style.jl` stays there: there it
  is also included by `paper_1/pipeline.jl` (corrected: I first wrote `test_opt_stokes.jl`, which
  is not on those branches).
- Here, `experiments/plot_style.jl` (its only remaining user was the aruco script) and
  `experiments/ParallelExecution.jl` (its only users were the deleted batch scripts; the README
  still documents it) now have no users. Kept, flagged to the user.

## 2026-10-15 (later): committed on all three branches — user: "remove the unused scripts and commit on all branches"

- Checked first, by `git grep` on each branch: on `features/tet_mesh`/`features/realtime_solver`
  `plot_style.jl` is included by `paper_1/pipeline.jl`, and `ParallelExecution.jl` by
  `paper_1/pipeline.jl` and `stokes/write_gt_stokes.jl`. So on those two only the ArUco script goes.
- `features/tet_mesh` `fdf2989`, `features/realtime_solver` `d19ff68`: "chore: remove the ArUco
  accuracy experiment" (one file each), from temporary worktrees; auto mode allowed it this time.
  `git merge-tree` of the two: no conflicts (both delete the same file).
- `features/linear_elasticity`: the branch pointer moved `ed36680` → `d19ff68` with
  `git reset --soft` (ancestry checked first; index and working tree untouched), so the branch
  shares that commit and is `realtime_solver` + 1. Then `git rm` of `experiments/plot_style.jl` and
  `experiments/ParallelExecution.jl`, the README paragraph on ParallelExecution dropped, and
  everything committed as `cc86cbf` "feat: real-time linear elasticity, without the Stokes model
  and the optimization code" (46 files, +1231/−15644; the body lists the parts). Staged list
  checked: nothing from claud_docs/, CLAUDE.md, memory.md or Manifest.toml (all gitignored).
- Nothing pushed. tet_mesh and realtime_solver are 1 ahead of origin; linear_elasticity has no
  upstream yet.
- Clean checkout of `cc86cbf` (detached worktree in the scratchpad, Manifest.toml copied in,
  meshes regenerated by the gmsh CLI): `Pkg.test()` 225/225, 1m07s, exit 0. So the commit holds
  every file it needs.
- Then (user: "yes") pushed all three; `features/linear_elasticity` is new on origin, tracking
  it. No open PR has these branches as head (only dependabot PRs), so the pushes triggered no
  CI. Dispatched CI run 38772998784 on `features/linear_elasticity` (tests on Julia 1.11:
  ubuntu-22.04, macOS-latest, windows-latest; docs job on Julia 1, which does not deploy from a
  feature-branch dispatch).
- **CI run 38772998784: green.** 225/225 on every OS — test step ubuntu 1m14s, macOS 3m24s (x64
  Julia on the macOS runner; no MKL there, so UMFPACK), windows 1m25s; jobs 430/1017/685 s
  including setup. Documentation (build + doctests) 277 s. So Julia 1.11 and the UMFPACK path in
  CI are now verified, not just assumed.

## 2026-10-23: perception link (FE ↔ smearPerception), branch `features/linear_elasticity`, uncommitted

User: "we need a way to communicate between smearFEM and smearPerception"; chose (questions) to build
the offline and the live link now, shared memory for live (handoff §5 proposal); asked which side
should sample φ_s at FE nodes "computationally efficient" → FE side (field crosses each step anyway
for the cost; sampling on the perception side adds a per-window round trip; sampling itself is µs).

Built: `src/io/perception_link.jl` (+ `Mmap` stdlib dep, exports in smearFEM.jl), its Python twin
`smearPerception/src/smear_perception/fe_link.py` (holds the spec), `reconstruct_bag.py --shm`.
Design: one /dev/shm file per direction (plain mmap on both sides — NOT Python
multiprocessing.shared_memory, whose resource tracker in 3.12 also unlinks segments a process
only attached to — known CPython issue, `track=False` only from 3.13; from memory, not tested here),
64 KB header with self-describing JSON layout, ring of fixed-size slots, per-slot seqlock
(2k+1 writing, 2k+2 done), records-written counter; reader errors when overrun (never skips);
reader-attached flag so the writer waits while Julia loads (first test lost 16+ records to the
~5 s `using smearFEM`). Julia atomics: `unsafe_load(p, :acquire)` / `unsafe_store!(p, v, :release)`
(Julia ≥ 1.10). Python side relies on x86-64 TSO.

Verified (all by running code):
- Python writer → Julia reader and HDF5 file → Julia on a 5×7×9 grid: fields identical,
  `sample_field` = Python's to 1e-7 mm, NaN pattern identical (incl. last-layer and corner points).
- Julia writer → Python reader (FE → perception direction), overrun detection both ways.
- Live, real size (71×71×51, 10 k crossings, 100 k capacity, 16 slots), Python at 30 Hz, Julia
  concurrent: 600/600 in order; publish 0.63 ms; publish → available in Julia median 2.0 ms, p99
  3.9, max 4.6 ms (incl. 1 ms poll sleep). First read ~0.5 s (compilation); backlog drains.
- GC: first version allocated 5.1 MB/read → full GCs ~240 ms every ~8 steps (`@timed` gctime);
  now reads into preallocated buffers, 0 MB/read, no GC.
- End to end: Carreau/5 bag, steps 0–2, cap 7 mm, real driver with `--shm`: what Julia got over shm
  is bit-identical to what it reads back from the HDF5 file of the same run (NaN normals included).
- `Pkg.test()` 261/261 (~1 min); Python `tests/test_fe_link.py` and `test_imports.py` pass.
Not done: FE-side consumer (volume-update correspondences, closest-point cost), the window-start
mesh message FE → perception (channel exists, record not defined), live rclpy node.

## 2026-10-23 (later): launch order, stale segments, end of stream

User: "can I launch everything at the same time with the live method?" Tested before answering:
both together worked, but (B) perception > 10 s slower → FE `open` timed out (default 10 s) and
perception then waited forever in `wait_for_reader`; (C) a segment left by a crashed run → the FE
attached to it, the new Python writer truncated and rewrote THE SAME inode (O_TRUNC), the FE errored,
perception waited forever. Fixed on both sides: writer PID at header offset 48; readers wait only for
a segment whose writer is alive (`kill(pid, 0)`); the Python writer now unlinks before creating (as
Julia's already did); default open timeouts Inf; a reader whose writer is gone returns
`nothing`/None once every record is read (end of bag or crash), so
`while (st = next_step!(link)) !== nothing` ends. Re-tested: A together, B perception 15 s late,
C stale segment, D perception SIGKILLed after 3 steps (FE gets 0–2, then ends), E FE 30 s early —
all correct. Test added (stale PID ignored; `getpid` needs the process still running, so
`run(...; wait=false)`). `Pkg.test()` 262/262. Residual: a stale file whose PID was reused by an
unrelated process would look live (unlikely; delete /dev/shm/smear_* if a reader attaches to nothing).

## 2026-10-23 (review): is the shared-memory ring the right live transport? Measured: no

User asked for a critical re-check of the Julia↔Python link. Measured on the laptop, Carreau/5 grid
(71×71×51, 10 k crossings), 30 Hz, concurrent Julia reader, latency publish → step in Julia, steps 31+:
- ring as built (1 ms sleep poll): median 2.0–2.5 ms, p99 3.9–5.7, max 4.6–7.1 ms
- ring, reader spinning (`sched_yield`, burns a core; @eval'd `_read_into!`): median 1.1, p99 3.6, max 6.0 ms
- Unix-domain socket prototype (scratch: Python `sendall` of a 64-byte header + φ + count + n×3 points
  + normals; Julia `listen`/`accept`, `read!`/`unsafe_read` into preallocated buffers):
  1.53 MB/msg, median 0.44, p99 1.22–1.35, max 1.24–1.74 ms; ~1.4 KB allocated per message (one
  2.2 MB stream-buffer growth once); back-to-back 600 msgs: median 0.14 ms. Excludes the ×1000 mm
  conversion (~0.1 ms, inferred).
Why the ring loses: it copies twice per step (Python → shm, shm → Julia buffer; the seqlock check needs
the copy), the same count as a socket (→ kernel → user), but moves 3.7 MB (fixed capacity) vs 1.53 MB
and does the copies in series; the socket pipelines them. Zero-copy would need in-place consumption +
slot ownership (more complexity).
Socket robustness, verified: sender first or receiver first both work (client retries connect, listener
`rm`s a stale socket file); sender SIGKILLed after 54 msgs → Julia `EOFError` immediately.
Ring fragility found: first `next_step!` compiles 0.43–0.78 s; 16 slots at 30 Hz = 0.53 s → one run
overflowed (the earlier 600/600 runs passed by a small margin; at 10 Hz the margin is 1.6 s).
Checked and NOT a problem: a dtype change on the writer (e.g. φ Float64) fails loudly (MethodError in
`open_perception_link`), not silently.
Remaining review items (transport-independent unless noted): no step index j in the record or the HDF5;
offline reader loads every step at once and has a different API/type from the live one; the FE must drain
the link in its own task with window-sized buffering before online estimation (a GN pass takes seconds;
16 slots = 1.6 s at 10 Hz); ring-only: missing seqlock fences (formally racy; x86 TSO + opaque calls
make it work in practice; unsafe on ARM), no close flag (publisher closed in a live REPL → reader waits
forever), late joiner errors at once, pid 0 counts as alive and VERSION was not bumped for the PID field,
fixed max_points; `sample_field` allocates two small arrays per point.
Recommendation given to the owner: keep two processes and the HDF5 offline path; replace the ring by a
socket stream (UDS, same code over TCP for a second machine); add j; one Julia iterator for file and live.
Owner's decision pending; nothing changed in the code by this review.

## 2026-10-23 (latest): socket link and the per-step record (owner decisions); ring removed

Owner, after the review: socket stream (the recommended option). Then: "each index should consist of
surface observation, the fact if the probe is in contact or not, if in contact the force
measurement"; chose (questions): contact by force threshold (value not decided), the wrench at every
step (not only in contact), the probe pose at every step.
Built: `perception_link.jl` rewritten — `ShmChannel` and its API removed, `Mmap` dep → `Sockets`;
`PerceptionLink(io)`, `open_perception_link(path)` (retries connect), `next_step!(link)` (no timeout
argument any more); `PerceptionStep` gains `n`, `contact`, `wrench`, `probe_pose`;
`read_perception_steps` returns `(; grid, steps, t0_ns, dt_ns)`. Python twin (`fe_link.py`) rewritten
the same way; driver `reconstruct_bag.py --link [path] --contact-threshold F`.
Design choices (Claude, owner may veto): `contact` Int8 with −1 = unknown (no threshold set, or NaN
wrench), so missing data is never read as "no contact"; pose as perception's 4×4 T (no quaternion-
order ambiguity), transposed back on read; END message so a crash (EOF) differs from a complete run;
hello sent with the first step, so t0 = t_n − n·Δt is known; "STEP"/"END." tags catch a desync; FE
units at the boundary (forces ×1e3 → kg·mm/s², torques ×1e6, lengths ×1e3).
Verified by running code:
- `Pkg.test()` 275/275; link testset 50 checks: HDF5 fixture, the byte stream Python's publisher sent
  (`stream.bin`), socket (stale file → retries then timeout error; stream cut inside the last step →
  `EOFError`). `read!` on the contiguous point views takes Base's StridedArray path: 0 allocations.
- Carreau/5 steps 2–4, real driver with `--link` and `--save-field`, FE reading concurrently: live steps
  bit-identical to the HDF5 read-back (17/17), n = 2, 3, 4, t0 = t_2 − 2Δt, END received, socket file gone.
- Latency, real classes, 71×71×51 grid + 10 k crossings (1.53 MB per step), send → converted step in
  Julia, steps 31+: at 30 Hz median 0.86 ms, p99 1.59, max 2.05 ms; back to back median 0.33, p99 0.55,
  max 0.8 ms; 2.1–2.5 KB allocated per step. First step 3–5 s (FE load + compile; perception waits,
  nothing lost). Above the prototype's 0.44 ms at 30 Hz: float64 → float32 conversion in Python and the
  unit conversion here (inferred); idle wake-up between steps would explain the back-to-back figure being
  lower (inferred).
- Start order and crashes: FE 15 s before perception ✓; perception SIGKILLed → FE `EOFError` after 128
  steps (socket file left) ✓; with that stale file, FE first and perception 5 s later ✓ (file replaced,
  removed after the clean run); FE SIGKILLed → perception `BrokenPipeError`, socket file removed ✓.
- F/T and probe path: a TEST bag (scratch `make_sensor_bag.py`: 4 Carreau/5 frames plus made-up 100 Hz
  signals, WrenchStamped F = (0.1, 0, −3t) N, M = (0.01, 0.02, 0.5t) N·m, and /tf world → probe, 30° about
  z, (0.09 + 0.01t, 0, 0.05) m) → driver with `--contact-threshold 0.5 --link` → Julia: wrench, contact
  [0, 0, 1, 1] and pose exact in FE units (13/13); the HDF5 file holds the same. Bag deleted (385 MB).
Open: FE consumer of the record; FE → perception message (window-start mesh; the socket is two-way);
for a live camera node, send from a background thread with a bounded queue so a slow FE cannot stall
the camera loop (blocking is right for bag replay); one Julia iterator for file and live (the offline
reader still loads a whole file).
- Buffering between the processes, measured (user asked whether there is a buffer if the FE is late):
  effectively none. Kernel socket buffer = SO_SNDBUF 212 992 B (`net.core.wmem_default`; `wmem_max`
  4 MB) ≈ 1/7 of a Carreau/5 step; Julia reads the socket only while a task waits in `next_step!` and
  calls `stop_reading` when the wait ends (`base/stream.jl:422`, 1.12.6), so nothing accumulates on the
  FE side while it computes. FE paused 5 s after 3 steps (sleep, or a non-yielding busy loop):
  perception completed 0 steps during the pause, resumed ~1 ms after the FE did, 30/30 delivered. So
  an FE delay goes straight back to perception: fine for bag replay; live it would stall the camera
  loop. A Julia reader thread alone would not fix it (GC stops every thread; pauses ~60–320 ms measured
  in this package). Proposed: perception-side queue + sender thread, sized for the longest transient FE
  delay (~1.5 MB per step; 10 s at 10 Hz = 150 MB); overflow policy is the owner's call.
- Window memory for the estimation (discussed with the user, not built): each GN/LM iteration re-simulates
  the window, so every step of the window stays in memory until its estimation ends — per step the
  observed surface (points + normals, ~0.25 MB at Carreau/5) for the closest-point cost, wrench/contact/
  pose for the forward run; at the window start the field for the volume update. Dense φ_s must also be
  kept until the window-start FE shape exists (combined field, §2.5), per window if windows overlap
  (handoff §6 q17). Proposed API: a preallocated store of `PerceptionStep` slots addressed by n and
  `next_step!(link, slot)` reading straight into a slot (no deepcopy → no GC churn).

## 2026-10-27 — Integrity check after the file deletion/recovery

- `git fsck` clean; every tracked file present, no NUL bytes or invalid UTF-8 (text files incl. claud_docs).
- `test/data/perception_link/` had come back as `test/data/#9977220` (e2fsck's lost+found name for an
  orphaned directory); contents intact (valid HDF5 headers), renamed back.
- `Pkg.test()`: 225/225 pass (2.5 min incl. precompile). `test/perception_link_test.jl` is not in
  `runtests.jl`; run alone it passes 50/50 (also inside Claude Code's sandbox).

## 2026-10-28 — perception link: fields permuted on read; `sample_field` by Interpolations.jl (uncommitted)

- User: permute the fields to perception's axis order (`phi[i,j,k]` = Python's), and use
  off-the-shelf libraries. `next_step!` reads into `link.phi`/`link.count` (wire order) and
  `permutedims!` into the step; `read_perception_steps` permutes per step.
- `sample_field` now Interpolations.jl (`extrapolate(scale(interpolate!(phi, BSpline(Linear())),
  centres...), NaN)`): no copy of the field (656 B per call vs 78 KB with `interpolate`), 0 B per
  sample. Interpolations 0.16.2 was already in the Manifest (indirect); added to Project.toml
  [deps] + compat "0.16". Manifest NOT re-resolved: the only Julia installed is 1.13.3 and a
  resolve rewrote the whole 1.12.6 Manifest (stdlib bumps, format 2.1) — reverted; loading works
  without it. User to run `Pkg.resolve()` when they choose to move the Manifest to 1.13.
- **Bug found by the swap (both languages):** the hand-written sampler's "last layer" special case
  caught every point in [n−1, n) grid units, so points up to one voxel past the last voxel centre
  got the last layer's value instead of NaN. Interpolations.jl/SciPy return NaN there. Elsewhere
  identical (7e-16 on 20 000 random points, same NaN pattern). Low impact (grid edges are far
  from the specimen).
- Fixture: `expected.h5` recomputed with the SciPy sampler from the stored fields (as
  `make_fixture.py` does; the script itself could not run: Unix socket blocked in the sandbox,
  bypass declined). 110 samples changed, all past the last centre. Test: size check now (5, 7, 9);
  "defined points > 100" lowered to > 50 (now 97/123/151 of 302 by design).
- Run (sandbox, scratch depot stacked over ~/.julia): 45/46; the socket testset errors only
  because /tmp is read-only in the sandbox. Full `Pkg.test()` not run.

## 2026-10-30 — perception link moved to a new `paper_2` branch (owner)

- Owner: the link to smearPerception is paper-2 work and does not belong on `features/linear_elasticity`;
  make a `paper_2` branch here too (smearPerception's paper-2 branch has the same name).
- `features/linear_elasticity`: 9886408 removes what e9aa169 added for the link: `src/io/perception_link.jl`,
  its export and include lines in `src/smearFEM.jl`, Interpolations and Sockets in Project.toml ([deps] and
  [compat]), `test/perception_link_test.jl`, `test/data/perception_link/`. Those files are back to cc86cbf;
  the rest of e9aa169 (claud_docs tracked, .gitignore) stays.
- `paper_2` (new): this note, then a commit that adds the link back (a revert of 9886408), so its tree is
  e9aa169's plus this note. Branched after the removal on purpose: from e9aa169, a later merge of
  `features/linear_elasticity` into `paper_2` would delete the link; this way it keeps it. Link changes go on
  `paper_2`; merging `paper_2` into `features/linear_elasticity` would bring the link back.
- Tests, cloud session (Julia 1.13.3 installed for it; fresh resolve, the Manifest is not tracked;
  Interpolations 0.16.3): `features/linear_elasticity` `Pkg.test()` 225/225; `paper_2` 225/225 and
  `test/perception_link_test.jl` 50/50, socket testset included.
- README line 12 still says "This branch (`features/linear_elasticity`)" on `paper_2` as well.
- Other PCs: `git fetch`, then `git switch paper_2` for the link; pulling `features/linear_elasticity` deletes
  the link files from that checkout.

## 2026-10-30 (later) — perception link tested across two processes

- This branch's reader (`open_perception_link`, `next_step!`) against smearPerception's Python publisher,
  two processes on the default socket, Julia 1.13.3: 10 scenarios passed (details in smearPerception's
  claud_docs/memory.md, 2026-10-30). Socket steps equal `read_perception_steps` of the same run, bit for
  bit. Full-size steps (571 k voxels, 2.9 MB) at 30 Hz: `next_step!` 1.8 ms each once data is waiting, about
  1.5 kB allocated per step after warm-up, 0 ms in GC. Perception killed at a step boundary or mid-step:
  `EOFError` after exactly the complete steps.
- The first `next_step!` compiles (about 0.45 s, 52 MB): read a step before timing matters, or add a
  precompile workload if that ever hurts.

## 2026-10-30 (later) — cross-process link test kept in smearPerception

- The check of the previous entry is now smearPerception's `tests/test_fe_link_julia.py` (8 tests; 7dd9386
  there). It runs this branch's reader as `julia --project=<this repo>`, found at `SMEAR_FEM_DIR`, else
  `../smearFEM.jl` next to smearPerception. It is skipped without `julia` or without
  `src/io/perception_link.jl`. Rerun it after changing `perception_link.jl`; the header of that file now
  says so.

## 2026-10-30 (later) — attribution lines removed, `paper_2` renamed `features/volume_update`, CLAUDE.md tracked (owner)

- Owner's global rule: no attribution lines (`Co-Authored-By: Claude ...`, `Claude-Session: ...`) in commit
  messages. Claude's commits here had them (all but 362f74b, rewritten because its parent changed). Rewritten
  without them and force-pushed, trees, authors and dates unchanged: 9886408 → 9cba822, 144f6ac → b9f828b
  (`features/linear_elasticity`); bead842 → db03437, 1a1c7ee → 5dcb215, 362f74b → 617fe99 (`paper_2`). Older
  entries above still name the old hashes.
- `paper_2` renamed `features/volume_update` (owner): the perception link and the volume-update work go there.
- Another clone: `git fetch --prune origin`; with a local `paper_2`, `git branch -m paper_2 features/volume_update
  && git branch -u origin/features/volume_update`; then `git reset --hard origin/<branch>` on each of the two
  branches, after saving local work.
- `claud_docs/` is tracked on purpose here, as in smearPerception (owner, 2026-10-30): the notes are shared between
  PCs through the repo; commit and push them after every update, even without a code change. `.gitignore` no
  longer ignores `CLAUDE.md`. The project instructions (`claud_docs/CLAUDE.md` and the root stub
  `@claud_docs/CLAUDE.md`) exist only on the lab PC, so they are committed from there, with this exception
  written into them. One committed from elsewhere would have overwritten the ignored copy on the next pull.

## 2026-10-31 — 2026-11-01 — initial FE mesh from φ_s (`mesh_from_field`), local commits, not pushed

Owner's request (2026-10-30): build the paper-2 initial mesh at t = 0 from φ_s on the FE side; table at
z = 0 on the rig; test against the Carreau/5 GT mesh. Spec and plan in `claud_docs/specs/` and
`claud_docs/plans/` (9010bf3, pushed). Implemented inline by Claude (superpowers executing-plans) while
the owner was away; commits f7641a5, fe6cd2e, 20f766d, d603939, 72b3964 on `features/volume_update` and
f1c8cd9 in smearPerception, all local until the owner reviews.

- No Poisson reconstruction (owner asked why it was needed; it is not): φ_s is already a signed distance;
  the table closes the unobserved bottom, and any other unobserved patch of the surface is an error.
- New dependencies (added by the owner): MarchingCubes.jl, ImageMorphology.jl (`label_components`,
  `component_lengths`, which returns an OffsetVector with index 0 = background).
- Rulings made during execution (ledger in `.superpowers/sdd/2026-10-31-mesh-from-field/progress.md`,
  git-ignored): marching-cubes vertices near the table snapped exactly onto it (Float32 φ_s moved the cap
  by 1.6e-9 mm); `gt_comparison.jl` takes the table height from the reconstruction's `table_z` attribute
  instead of a fixed 4.685 (a fixed value would cut 4.7 mm off a rig specimen silently).
- **Gmsh out of memory, twice (2026-10-31 00:52 and 2026-11-01 10:44, kernel log):** the first end-to-end
  run (synthetic reconstruction written by perception's own `ReconstructionWriter`: r 25 h 40 cylinder at
  Carreau/5's cyl_T) gave φ = 1e-14 mm where the surface passes through voxel centres (coordinates through
  metres and Float32). Only exact zeros were nudged, so marching cubes made needles of quality 6e-15;
  Gmsh warned "Poor input mesh quality (min gamma = 6.2e-15)", its iterative solver returned NaN, and it
  allocated 13 GB RAM + 25 GB swap until the OOM killer. It ran in VS Code's cgroup scope, and VS Code
  crashed. Reproduced safely from the saved `surface.msh` under `prlimit --as=2G` in a 6 GB
  `systemd-run --scope`: `std::bad_alloc` after 15 s, SIGABRT. Fix (owner approved): |φ| ≥ 1e-3·Δ with
  its sign (worst quality 2.4e-12 → 2e-3 in the test with ±1e-12 values), snap tolerance 1e-2·Δ, Gmsh CLI
  under `prlimit --as=<half the RAM>` on Linux, no in-process retry after a CLI killed by a signal.
  `Sys.total_memory()` reports a cgroup's limit, so inside a capped scope the cap is half of that.
- Measurements (analytic TSDF cylinder r 25, Δ 1 mm, elem 3 mm, Tet2; scored by smearPerception's
  `compare_mesh_gt.py` against an Open3D r 25 cylinder, resolution 512): 26 046 nodes, 17 108 tets,
  23 s, 1.2 GB peak; observed → GT median −0.002 mm, p95 0.007, max 0.317; GT → observed median +0.024,
  p95 0.570, max 1.237 (every GT vertex beyond 0.3 mm is on or next to the two sharp rims; 0.48 mm
  elsewhere); volume −0.51 %. Unit-test cylinder (r 30, elem 6): volume within 2 %, cap between π29² and
  π30², the cap 95–96 % of πr² from marching cubes alone.
- Open3D's OBJ writer keeps 6 significant digits and its reader parses float32, so comparisons through OBJ
  files resolve ~1e-3 mm at best (Python test tolerances set accordingly).
- Not done: the Carreau/5 comparison itself. The synthetic bag is not on the laptop; with it, run
  `reconstruct_bag.py <bag> out.h5 --gt <sim dir> --save-field --free-space-veto --steps 0 1`, then
  `experiments/mesh_init/gt_comparison.jl`, then `compare_mesh_gt.py`.
- `Pkg.test()` 267/267 on 2026-11-01 (225 elasticity/mesh/qa + 38 observed mesh + Gmsh cap 4).

### 2026-11-01 (later) — final review of the branch: two fresh reviewers, one fix pass

Owner allowed helper agents for the review. Reviewer A (library) and B (GT-comparison path across both
repos, docs), both Opus, read-only, Gmsh only under a memory cap. Both: "with fixes", nothing critical.
- Fixed, each test-first (RED → GREEN), `Pkg.test()` 274/274, smearPerception 39/39:
  - **Leak check vs noise (A, confirmed):** the spec's "no ring in any horizontal slice" refused healthy noisy
    fields: a noise dimple in the voxel layer just under a flat top is a ring in its slice, so a specimen
    meshed or not depending on its top's height modulo Δ (σ = 0.1Δ was enough at 0.3Δ above a plane). Now a
    ring counts only if it encloses unobserved voxels filled as outside (a leak always does), and outside
    pockets enclosed by material in 3D (noise) are filled as inside with a warning; without that, σ = 0.3Δ
    left 5–7 bubbles = extra closed surfaces, which the Gmsh CLI rejects ("Invalid exterior boundary mesh
    for parametrization"). Spec amended. Still refused: the side-wall hole, a specimen taller than the grid.
  - **No in-process retry after any CLI failure (A, confirmed reachable):** the retry has no memory cap.
    The API now runs only when no CLI is on PATH. The fallback had no recorded reason (c9fd532).
  - **−0.0 (A):** the floor sent −0.0 to −ε (inside) while the labelling counts it outside; a lone −0.0
    voxel became a second closed surface. Floor uses `F < 0` now.
  - **gt_comparison.jl `table_z` (B, confirmed):** `something(table_z, <read attribute>)` evaluates the read
    first, so an explicit `table_z` did not help a file without the attribute. Fixed; clear error; CLI arg.
  - **Python tests (B, mutation run):** 5 of 7 injected bugs (swapped directions, flipped signs, metres left
    unconverted, volume_obs = volume_gt, area for volume) passed; now 7/7 caught. Missing mesh file: Open3D
    returns an empty mesh and segfaults on it; now FileNotFoundError.
- **Real Carreau/5 GT (B, by running code):** all 536 GT OBJs are watertight and orientable after duplicate
  removal, bottoms at z = 0. The analytic observed mesh scored against the real step-0 GT: observed → GT
  median +0.000, p95 0.017, max 0.317 mm; GT → observed median +0.018, p95 0.521, max 1.199 mm; volume
  −0.43 %. Frames, units and step indexing hold on the real files. The GT volume itself falls 0.7 % over the run.
- Deferred minors (listed in CLAUDE.md "Initial mesh from φ_s"), plus: statistics are per vertex, so
  percentiles depend on each mesh's tessellation (fake vs real GT p95 not comparable).
- Correction to the entry above: the OBJ precision limit (5e-4 mm) applies to OBJs written by Open3D at
  |x| ≥ 100 mm (6 significant digits); the Julia-written observed OBJ and the VTK-written GT resolve ~4e-6 mm
  (Open3D reads float32).

## 2026-11-04 — cleanup of `features/volume_update`: dead code archived, stale docs, duplication, readability

Owner approved: (a) dead code to an archive branch, (b) stale docs and small bugs, (c) duplication,
(d) readability; the solver/volume-update method is the owner's, refactored only where the result stays
identical. Commits on `features/volume_update` (not pushed): 4d711a8 [REMOVE], 5b2c289 [FIX], a59d480 [CHANGE]
helpers, 5bd2b33 [CHANGE] readability. Archive: local branch `archive/dead_code` = e01e4c0 + 6a7e31d
(`ARCHIVE.md`), not pushed.

- **Verification.** `Pkg.test()` 274/274 before, 277/277 after (3 new: `reset_mesh!` copy, in a testset that
  runs for three meshes). `test/perception_link_test.jl` 45/46 before and after; the error is the socket testset,
  `/tmp` read-only in Claude Code's sandbox (EROFS); not bypassed. A throwaway snapshot script
  ($TMPDIR, not in the repo) serialized 89 results (`_meshgrid_cuboid` for order 1–3 × ne 1–3 incl. the
  order-4 error; structured cylinder/box/square/line for orders 1–2, ne 1–3, two ndof; Gmsh cylinder/box/square/
  disk/line meshes generated afresh; an observed mesh; `rearrange`; `simulate` both controls ± sensitivities,
  two `volume_update!`, `update_model!` on a Gmsh Hex2 cylinder, a structured box and the observed mesh) and
  compared with `isequal` + type: identical after every batch. Two baseline runs agreed except
  `MeshgridCylinder.IEN_sides`, which no generator fills: `Matrix{Int}(undef, 4, 1)`, uninitialised memory.
- **Archived (no callers on this branch, grep over src/test/experiments/docs/README):** `src/fem/PostProcess.jl`
  (Stokes camera/contour pipeline; its users were deleted with the Stokes model), `src/fem/types.jl`
  (`Conditions`, `EnvConditions`), `Model{T}`, the brute-force `hausdorff_distance`/`chamfer_distance` (no
  caller or test at all; the KDTree versions have no test either). The brief said nothing calls PostProcess.jl:
  wrong for `_set_cam_frame`, which `_animate_3d` (plotting.jl) uses; its vector method moved there, the
  4×4-matrix method went (unreachable: `cam_pose` is typed `Vector{Float64}`). `rearrange` moved to io.jl.
  ConvexHulls2d, DataInterpolations, ElasticArrays left Project.toml ([deps], [compat]): only PostProcess
  loaded them and Aqua's stale-deps test would fail. The local Manifest (untracked) was not touched; Pkg.test
  ran with it unchanged.
- **Docs fixed:** `elem_size` of Gmsh cylinders/boxes is `nz`, elements along the height (templates), so
  `effect_elem_sze` is a count there and the benchmark's "element size 6.0 mm" was ~6.7 mm; documented in
  the mesh docstrings, mesh_types, coding_guide, benchmark (log now "6 elements along the height (~6.7 mm)").
  Keyword not renamed (public, tests/README/examples use it). Stokes leftovers in comments (elastic_squeeze,
  sparse_lu: the timings are labelled as measured on the former Stokes system; config examples), plotting's
  "50 %" (code is 10 %), `get_c_mat` signature (deferred #3), `gaussian_quadrature` ("order 2"),
  `_meshgrid_cylinder`'s `nNodes^3` → `size(NodeList, 2)` (same value). coding_guide.md/README/api.md no longer
  list the removed files; coding_guide.md is otherwise still Stokes-era (geometries.jl, stokes_solver.jl, ...).
- **`_as_points_by_rows` not changed:** every caller passes a user array, so no layout is known; documented
  that a cloud with no more points than coordinates is misread (2 points in 3D always, 3 points in 3D as rows).
- **Duplication:** `_template_path(name)` (6 copies), `_dof_ids(ndof, nNodes)` (8 loops + mesh_observed's
  reshape; same values and `Matrix{Int64}`). `reset_mesh!` copies `initial_state`. The alias "workarounds"
  stay as code: `X = X + u` in `simulate` is needed because `pos3D` keeps every state, and `volume_update!`'s
  `mesh.NodeList = X + u` because callers hold the old NodeList (the test checks `NodeList === pos3D[end]`);
  only their comments changed.
- **Skipped: sharing `_prescribe_plate!` with `volume_update!`'s three loops.** Different data (one unit unknown
  with precomputed `plate_col`/`plate_row` vs many with `mirror`/`diag`), different order (all right-hand sides
  first, then zeroing, vs per unknown), and a shared per-unknown helper can flip the sign of zero entries
  (0.0 − 0.0 vs −x), so bit-identity is not guaranteed; a helper would also change `SqueezePlates`. Small gain.
- **`_meshgrid_cuboid` split** into `_cuboid_nodes`, `_cuboid_connectivity`, `_cuboid_faces` and per-order
  tables derived from the old code (Q1/Q2 equal fem.jl's node triples). Two quirks kept, owner to decide:
  Q3 `IEN_bottom`/`IEN_top` use local nodes 33:36/37:40, which lie inside the element (the face's inner nodes
  are 49:52/53:56); with ne = 1 `IEN_top` stays all zeros (`if k == 1 … elseif k == ne`). Also: `element_shape`
  is ignored there, so `meshgrid_cuboid`/`meshgrid_cylinder(...; element_shape=:Tet)` structured returns hexes
  labelled `:Tet`.
- **Lines > 110 wrapped** in every .jl file changed vs main except `src/io/perception_link.jl` (rerunning
  smearPerception's `tests/test_fe_link_julia.py` is required after a change there and needs the other repo).
- Sandbox: `~/.julia` is read-only; `JULIA_DEPOT_PATH="$TMPDIR/depot:$HOME/.julia:"` works (first run
  precompiles into the scratch depot). The registry update is refused by the proxy (harmless).

## 2026-11-05 — first `mesh_from_field` on Carreau/5 (step 0), table-cut gap, timings

- Owner: the FE mesh is needed only at step 0. Input: smearPerception `output/mesh_init/carreau5_*.h5`
  (`reconstruct_bag.py --save-field`, steps 0–1, p2p, mu 3.137, cap 7, veto, drop-off).
- With perception's `--table-cut 2`, `_close_field` errors "not closed" (ring slices z 7–43 mm): depth points
  below table + 2 mm are dropped, so the wall's lowest 2 mm (z layers 5, 6 mm; table 4.685) are unobserved and
  the interior connects to the outside under the wall. The code predates the table cut. Owner: drop the cut for
  now. Proposed fix, not done: extrude the lowest observed wall down to the table in `_close_field`.
- Without the cut: 29 385 nodes, 19 328 Tet2, volume 78 220 vs GT 78 477 mm³ (−0.33 %); compare_mesh_gt:
  observed->GT p95 0.059 / max 0.284 mm, GT->observed p95 0.536 / max 1.129 (rims). Quality 6√2V/l_rms³ min
  0.24, median 0.77. Warm timing: close 0.03 s, marching cubes 0.4 s, Gmsh ≈ 4.5 s; first call +9 s compile.
- Owner asked whether Gmsh is the most efficient route: faster ones exist (TetGen on the MC surface,
  isosurface stuffing — Labelle & Shewchuk 2007, CGAL Mesh_3), but a one-off ~5 s at t = 0 is not on the
  critical path; recommended keeping Gmsh unless remeshing during a run is needed.
- `systemd-run --user --scope` fails inside Claude Code's sandbox ("Failed to connect to bus"): run outside.
- Tet2 node order: smearFEM's (Gmsh's with 9↔10 swapped) equals VTK Lagrange tet order (edges 12, 23, 13, 14,
  24, 34), checked by mid-node positions in smearPerception's `output/mesh_init/mesh_to_vtu.jl`.

## 2026-11-05 (later) — forward Stokes on the observed step-0 mesh: branch `features/observed_forward`

Owner: before the volume update, run the forward simulation on the mesh from the initial observation
(Carreau/5) and compare h as in the convergence analysis. Owner's choices: new branch off
`features/realtime_solver` (Stokes lives there only); top-plate nodes marked at initialization as the FE
code does (set_boundary_cond: z == max z plate, z == 0 table); runs at 6.7 mm (≈ nz 6) and 3 mm.
- Worktree `../smearFEM.jl-observed`, branch `features/observed_forward` from d19ff68. Committed locally
  for the owner's review (not pushed): 065a494 copied unchanged from volume_update (test file without the
  volume-update testset), cade90a the new `observed_cylinder_meshes`/`ObservedCylinder`/`set_model` with a
  plate testset on the analytic TSDF cylinder, e957614 `experiments/mesh_init/forward_observed.jl`.
  `test/mesh_observed_test.jl`: 55/55 pass (27 s, warm). `p2` closure renamed `tet2_mesh`.
  Brought from volume_update: mesh_observed.jl, perception_link.jl, gmsh_utils.jl (memory cap),
  observed_tet.geo, MeshgridObserved + `_dof_ids`/`_template_path`; deps MarchingCubes, ImageMorphology,
  Interpolations, Sockets (Pkg.add preserve=all, compat as volume_update).
- New [not decided]: `observed_cylinder_meshes(phi, grid; table_z, elem_size, out_dir)` → (mesh_u Tet2 3 DOF,
  mesh_p Tet1 = the corners of the same tets, mesh_x Tet2): plate height = median over grid columns of the
  highest upward zero crossing (44.6852 on Carreau/5 = GT 40 mm above the table; the max-z vertex is the rim
  lip, 0.2–0.45 mm higher); field cut at the plate like at the table (max with the plane); Top as its own Gmsh
  surface (template `observed_cylinder_tet.geo`, groups Top/Bottom/Lateral as the cylinder templates, so Gmsh
  keeps the top rim edge); z shifted to table = 0, table/plate nodes snapped exactly (the rim curves' Gmsh
  point nodes added to the node lists). Geometry `ObservedCylinder(phi, grid, table_z, out_dir)` +
  `set_model` (no def_problem: it derives η from the power law). Experiment
  `experiments/mesh_init/forward_observed.jl <sim dir> <out> hex6 tet6 <h5>:<elem> ...`.
- Run (sim_params η(t), β 10, cParam −1e4, 53.5 s, sensitivities off; out smearPerception
  `output/mesh_init/forward_carreau5/`, plot `h_vs_t.png`), h vs Carreau h.csv, end RAE / rRMSE / ms per step:
  hex6 1885 n: +2.05 % / 1.0 % / 23; tet6 2555 n: +2.45 % / 1.2 % / 14;
  obs d1 e6.67 4194 n: −0.25 % / 0.53 % / 32; obs d0.5 e6.67 4128 n: +0.80 % / 0.29 % / 28;
  obs d1 e3 32.6 k n: −1.37 % / 0.90 % / 904; obs d0.5 e3 33.5 k n: +0.43 % / 0.15 % / 835.
- Reading (inferred): the templates' +2 % is this FE/model's own error vs the external Carreau code at nz 6
  (the GT meshes match h.csv exactly, so they were not made by this replay). Every observed mesh squeezes
  faster than the template at its size; suspected cause: the bevelled rims shrink the plate/table contact
  radius by about a voxel (d1 below d0.5 at both sizes). d1 e6.67's −0.25 % is cancellation (coarse
  stiffness + vs faster squeeze −). Next to separate them: a Tet2 template at 3 mm (nz ≈ 13), contact radii.
- Gotcha: `@elapsed (x = f())` keeps x local; use time() differences (twice today).

## 2026-11-05 (evening) — forward Stokes ported back to `features/volume_update`; observed run via single_simulation.jl

Owner: "use the single_simulation.jl file in the stokes experiment for this. Before that add the stokes model
to the volume update branch and do all development there." Asked scope/commits: forward Stokes only
(no optimization); one commit per area. Commits (local, not pushed): d8a13e8, f18d28f, da16f87, 9567d33 (port),
104badf (cherry-pick of observed_forward cade90a; conflicts in smearFEM.jl exports and the test file's last
testset, both kept), 69bd3f0 (tet 3D GIF), 60f33d4 (observed case). Details: CLAUDE.md, the new top section.
- Porting findings: realtime's `BasisFunctionCache(mdl::Stokes)` was replaced on volume_update by a one-mesh
  cache, hence `StokesBasisCache`; elastic_system.jl had copied five helpers from squeeze_system.jl verbatim
  (precompile refuses method overwrites: "Method overwriting is not permitted during Module precompilation");
  `SPARSE_LU_LOCK` was defined in both stokes_solver.jl and sparse_lu.jl; `_solve_pair!`/`F2` were archived
  with the cleanup but Stokes `simulate` defaults to sensitivities=true and needs them; realtime's
  `write_sim_data` docstring described a long-gone signature (rewritten).
- Verification: squeeze_system 75/75 and stokes 3770/3770 (realtime's baselines); `Pkg.test()` 4136/4136; smoke
  run of def_problem → write_sim_data (Hex2, 20 steps, two views) wrote h, histories, VTK and all GIFs.
- Observed run (Carreau/5, carreau5_drop_nocut_d0.5.h5, 6.667 mm, 535 steps, sensitivities on): 4128 nodes,
  h(end) 20.1587 vs 19.9993 (+0.80 %, same as forward_observed.jl on the 4128-node mesh); write_sim_data
  total 294 s (GIFs/VTK dominate; the solve is ~30 ms/step).
- Gmsh gives one of two meshes for the same `surface.msh` + `.geo` (identical md5): 4128 nodes (twice) or 4008
  (twice), end error +0.80 % vs +0.87 % (inferred: nondeterminism in Gmsh 4.12's reparametrized surface
  meshing; not investigated). Compare runs by their node count.
- A free node on the bevelled top rim (z0 38.3 mm, r 24.7 mm) ends 0.06 mm ABOVE the plate in the observed
  run: Stokes has no contact constraint for lateral nodes; the template's sharp rim has no such node.
  h from max z is therefore wrong on observed meshes; read h from a plate node (smearPerception
  `output/mesh_init/gif_squeeze.py` does).
- smearPerception `output/mesh_init/gif_squeeze.py` (template Tet2 vs observed side by side, from
  forward_observed.jl `--nodes`) was made before the owner asked for single_simulation.jl; observed_forward's
  uncommitted `--nodes` change stays in its worktree.


## 2026-11-05 (night) — surface GIF; convergence dataset; observed-mesh convergence check; worktree removed

- d03b42a: tet meshes get `3D_surface.gif` (boundary faces' edges and nodes) next to `3D_grid.gif` (all
  elements). Checked frames 0 and 535 of the observed Carreau/5 run (4128 nodes): both render.
- The convergence experiment is realtime's `experiments/convergence_analysis/forward_convergence.jl`:
  cylinder r 25 h 40, constant η 100, β 100, F 9518.61, 5 s at dt 2.5e-3 (2000 steps); δh = |h_end − h_ref|/h_ref,
  δr = relative RMS of the final radius profile (first surface node at each new integer z) against
  free_curve2000.csv; reference `ground_truth/sim_data/Stokes/force/constant/Hex_2/convergence_analysis/
  mesh_convergence_analysis/mesh_convergence_tfem_data/data` (TFEM, h_ref = 37.51466982753849).
  Paper-1 Hex2 series (experiments/.../stokes_convergence/mesh_convergence_analysis/*.csv): h_eff 21.4 → 3.03,
  δh 1.04e-3 → 6.5e-5, δr 2.1e-3 → 6.4e-5.
- The local SMEAR-DataFiles copy had only 7 TFEM VTKs and empty/partial mesh_sz_* runs. Copied (unzip -n, no
  overwrite) all of Appendix E from the Shared Vol's SMEAR_appendices.zip into SMEAR-DataFiles/Data:
  Hex_2/ 95,879 files (19 GB), experiments/sim_data/convergence_analysis/ 8,627 files; counts match the zip.
- Carreau/5 is the same cylinder (sim_params r 25, h 40) and step 0 is undeformed, so its step-0 field
  (carreau5_drop_nocut_d0.5.h5) gives the observed mesh for the convergence case; no new render (owner agreed).
- `experiments/mesh_init/observed_convergence.jl` [not decided]: observed vs Tet2 template at 10, 8, 6.667, 5 mm,
  no GIFs/VTK; writes runs and summary.csv to `experiments/sim_data/convergence_analysis/stokes_convergence/
  mesh_convergence_analysis/observed/`. Printf is not a dep on volume_update (it was realtime's).
- Removed the `smearFEM.jl-observed` worktree and deleted local branch `features/observed_forward` (was e957614,
  never pushed; recover with `git branch features/observed_forward e957614` until git gc). Checked first that
  its other files equal or are older than volume_update's; a plain merge would have brought realtime's
  optimization code (out of scope). Its uncommitted `--nodes` edit to forward_observed.jl was discarded.

## 2026-11-05 (late) — paper-1 convergence analysis on volume_update, accepting the observed mesh

- cfd0664: experiments/convergence_analysis/ copied unchanged (paper-1 smear-fem 6ab3553 = realtime ed36680;
  a cross-repo cherry-pick is not possible, took it from realtime). 57c0810: write_gt_data copied unchanged.
  39ecbfd: CurveFit (imported, unused) and Dierckx (one k=1 spline) — owner added them to Project.toml.
- 71d4c96 [not decided]. Owner: "DO not change how the script is made it should just accept the mesh. The
  aspects to the mesh should be adapted to fit the analysis ... This would ensure the mesh fits the rest of
  the code." So: `ObservedCylinder(field_h5)` (step 0 + `table_z`), `set_model(::ObservedCylinder)` centres
  on the xy bounding-box midpoint (was inline in single_simulation `observed`, now a no-op second time),
  `def_problem(::ObservedCylinder)` (constant viscosity only), write_gt_data `geometry = :observed` at
  element size `h / ne_gt`. forward_convergence.jl only gained `field_h5` (→ `*_observed` folders) and a
  plot style. single_simulation.jl / observed_convergence.jl refactors were reverted at the owner's word.
- Template convention: Gmsh cylinders take `ne` = nz, elements along the height (cylinder_tet.geo
  `elem_size = height / nz`; cylinder_hex.geo nz layers). The analysis compares by h_eff = (πr²h/ne)^(1/3)
  from the real element count. My stopped mesh_init sweep had passed mm to the template (wrong pairing).
- Observed mesher size cap: above ≈8 mm the mesh no longer coarsens (409 P1 nodes at 8, 10, 15, 20 mm)
  because Gmsh's MeshSizeExtendFromBoundary/MeshSizeFromPoints (both default 1) take the rim curves' size;
  with both 0 it scales (20 mm → 50 nodes). Owner: ignore nz = 2. Fine end works: Tet2 nodes 14k (4 mm),
  34k (3), 52k (2.5), 107k (2), 229k (1.5), meshing ≤ 11 s. Gmsh warns "Poor input mesh quality (min gamma
  8e-6) for computing parametrization": marching-cubes slivers in surface.msh; meshes still fine.
- Gmsh nondeterminism again: nz 6 observed gave 4183 nodes this time (4128/4008 before).
- Started: observed then template Tet2 at nz 4..16 (step 2), 2000 steps each, then
  compare_tet_hex_mesh_convergence(["Tet2", "Tet2_observed"]); SMEAR_DATA_DIR=SMEAR-DataFiles/Data. Paper-1
  Hex2 CSVs sit at the mesh_convergence_analysis root, not in Hex2/, so the comparison skips Hex2.
- Early mesh_init sweep numbers (before it was stopped): observed 2548-node mesh δh 1.54e-3, δr 7.46e-3 —
  δr is likely the observed geometry (r ≈ 24.7 vs 25, ≈1.2 %), which mesh refinement cannot remove.

## 2026-11-08 — Tet2 template series found; volumes of the observed meshes (corrects "r ≈ 24.7")

- Tet2 template series (forward_convergence.jl, 21 Sep, nz 2–8) was only in the Shared Vol's
  archive_2026-10-22/SMEAR-DataFiles_unpublished.tar.zst; extracted its experiments/.../Tet2/ CSVs+plots.
- observed_convergence.jl (aa1eac8) now reuses forward_convergence.jl and overlays Hex2/Tet2/observed
  (comparison_hex_tet_observed/). Timings in that overlay span three solver generations (not comparable).
- CORRECTION: the observed marching-cubes surface (carreau5_drop_nocut_d0.5, step 0) is accurate: volume
  78488 mm³ (−0.07 % vs π·25²·40), height 40.000, side radius 24.994 ± 0.010 mm away from the rims. The
  earlier "r ≈ 24.7" was a single node on the bevelled top rim.
- The observed VOLUME meshes lose volume: P1 volume 77422 (8 mm, −1.4 %), 77677 (6.667, −1.1 %), 78117
  (4 mm, −0.5 %), and P2 adds nothing because observed_cylinder_tet.geo has Mesh.SecondOrderLinear = 1
  (straight mid-nodes; curved ones folded tets on the reparametrized surface). The template's
  cylinder_tet.geo has curved mid-nodes on the CAD cylinder. Same element quality (vol/edge³ ≈ 0.094);
  at the same target h/nz the observed mesh has ~1.65× more tets (MeshSizeMax caps the interior; the
  template only sizes its 10 points and the interior grows to ~8.3 mm edges).
- Inferred: under constant force a smaller volume squeezes faster (Stefan: ḣ ∝ F h⁵/(η V²)), so faceting
  volume loss lowers the observed h_end (observed 37.457 vs TFEM 37.515 at nz 4) and is likely a large part
  of the δh plateau, with the rim bevels; not separated yet.

## 2026-11-08 (later) — volume logging; curved observed boundary ([not decided], default off)

Owner: "log the volumes of the meshes at each effective mesh size ... from vol in assemble_system_A. Log
the volume for [the current] approach then make the change, log the volume and get the results ... plots
of the volumes as well."
- `mesh_volume(mdl, cache)` / `mesh_volume(X, IEN, ΔN_x_gp, wpoints)` (stokes_solver.jl, exported): Σ w|det J|
  over the geometry mesh, the `vol` of `assemble_system_A`. That `vol` was accumulated TWICE per Gauss point
  (an extra `vol += w` after the loop) and never returned; the extra line is gone (no result used it).
  `simulate` now returns an 8th output `volume` (before step 1 and after each step, 2001 entries for 2000
  steps); `write_sim_data` writes `data/volume.csv`. Every caller destructures ≤ 7 outputs: unaffected.
- Volumes, current approach (verified): observed straight −1.424 % (h 3.82) … −0.425 % (h 1.69); Tet2
  template −2.6e-4 (nz 2) → −3e-7 (nz 12); Hex2 −7.8e-4 (nz 2) → −6e-7. Over the 5 s run every mesh loses
  the same 1.4e-6 relative (time integration, not mesh), so the observed gap is all initial geometry.
  Straight-run histories came from their geometry VTUs (WriteVTK raw-appended zlib; Tet2 IEN not reordered,
  geometry_i = pos3D[i], i = 1 initial); written into each run as data/volume.csv like new runs.
  Paper Hex2 runs at nz 8/10/16 do NOT match today's rebuilt cylinder_hex meshes (node counts differ;
  paper ne 624/784/2832); nz 2/4/6/12/14 match. The volume plot's Hex2/Tet2 points are today's meshes
  (`template_volumes`, t = 0 only: those runs predate the logging).
- Plots/CSV: observed_convergence.jl `plot_volumes()` → mesh_convergence_analysis/volume/
  (volume_vs_elem_size.pdf, volume_vs_time_<series>.pdf, volume_comparison.csv, template_volumes.csv).
  Labels need LaTeXStrings: the plot font has no "₀".
- `_curve_boundary!` (mesh_observed.jl), shared by `mesh_from_field` (Free faces) and
  `observed_cylinder_meshes` (Lateral faces) behind `curved_boundary=false`: each boundary-face mid-node
  moves to the closest point of the marching-cubes surface part (KDTree on triangle centroids, k = 16,
  Ericson's point–triangle); mid-nodes within 1e-3Δ of the table/plate plane stay (rims, plates flat);
  elements whose det J changes sign at nodes/edge mids/Gauss points get their mid-nodes back. The .geo
  templates are unchanged (still SecondOrderLinear). Plumbed: ObservedCylinder 5th positional /
  `curved_boundary` kw, set_model, write_gt_data `exp_params["curved_boundary"]`, forward_convergence kw
  (→ `*_observed_curved` folders), SHAPE_STYLE "Tet2_observed_curved", observed_convergence.jl `--curved`.
- Curved volumes (Carreau/5 d0.5 field, verified): −0.281 % (nz 4), −0.233, −0.178, −0.151, −0.129 % (nz 12);
  0–5 mid-nodes reverted per mesh, max shift ~0.5–0.6 mm (rim bevels). Floor = marching-cubes surface −0.066 %.
- Disk: the straight observed series is 35 GB (nz 12 alone 16 GB, ~1/3 VTK); 40 GB free, so the curved
  series ran nz 4–10 first. `Pkg.test()`: everything passes except Aqua stale deps = CurveFit/Dierckx (owner
  added them for the experiments; src never loads them) — pre-existing, left to the owner.
- Curved series results (nz 4/6/8/10; verified): δh 8.03e-4, 8.55e-4, 7.85e-4, 7.81e-4 (straight 1.54e-3 …
  1.18e-3); δr 4.60e-3, 4.85e-3, 3.65e-3, 4.45e-3 (straight 7.46e-3 … 5.38e-3); ms/step as straight. Height
  error roughly halves but still plateaus (~8e-4 vs Tet2 template 4.3e-4 at h 3.8), δr ~0.6× and not monotone.
  Inferred: the rest is the geometry itself (rim bevels ~1 voxel, remaining −0.13…−0.28 % volume), not
  discretization. nz 12 curved not run (disk: 21 GB free after nz 4–10; nz 12 needs ~16 GB).
- 2026-11-09, owner: "first let's get the plots up to nz10". `plot_hex_tet_observed`/`plot_volumes` gained
  `max_nz` (caps the observed series only, by their mesh_sz_<nz> run folders; Hex2/Tet2 untouched).
  Written to comparison_hex_tet_observed_nz10/ and volume_nz10/ (full-range folders kept).
- 2026-11-09, owner correction: nz is "not only number of elements in z direction but the number of elements
  in the full mesh" — it sets the whole mesh's resolution (Tet: size h/nz at every point; Hex: nz layers ×
  ~nz² per layer; observed: MeshSizeMax = h/nz). Entries above that say "elements along the height" mean this.
  Reworded in observed_convergence.jl, run_example.jl, CLAUDE.md. The templates' own comments and ~15 other
  docs (Meshes.jl, mesh_types.jl, mesh_gmsh.jl, coding_guide.md, mesh_files/USAGE.md, CHANGES.md, benchmark.jl,
  forward_convergence.jl) still say "along the height": asked the owner.
- Observed size cap measured (2026-11-09, Gmsh 4.12 CLI, Tet2): current mesher 9058/2388/1414 tets at 4/6.7/8 mm
  and 1414 for every target ≥ 8 mm (h_eff stuck at 3.82). With MeshSizeExtendFromBoundary = MeshSizeFromPoints
  = 0: 6213, 1612, 929, 580 (10 mm), 244 (13), 181 (16), 99 (20), 63 (26) → h_eff 2.33 … 10.76, covering the
  Tet2 range and Hex2 except nz 2 (h 21.4, 8 hexes). Proposed (awaiting owner): that as a [not decided]
  option in both observed .geo, observed runs at target sizes matched to Tet2/Hex2 h_eff.
- 2026-11-09: owner: "still nz 4 is not same as nz 4 in tet and hex meshes" → `uniform_size` ([not decided],
  default off; f7d7fc2): `uniform_size = 0;` + MeshSizeExtendFromBoundary/MeshSizeFromPoints = 1 − uniform_size,
  the same lines in both observed .geo. On, observed ne per nz ≈ Tet2's (99/100, 237/286, 580/523, 929/857,
  1598/1430, 3376/3117, 6213/6037 for nz 2,3,4,5,6,8,10), curved boundary with 0 reverts. (The earlier 1.65×
  excess came from these options, not MeshSizeMax.) Hex vs Tet at equal nz share edge length, not ne.
- Owner: "run the convergence analysis only up to 10x10x10 elements" → `--curved --uniform`, nz 2,4,6,8,10
  (Tet_2_observed_curved_uniform; 13 GB; disk left 8.6 GB). Verified results (h_eff: δh, δr, V err, ms/step):
  9.26: 1.82e-3, 4.94e-3, −1.63 %, 4.4 | 5.14: 8.30e-4, 4.41e-3, −0.44 %, 10.1 | 3.66: 8.04e-4, 5.48e-3, −0.24 %,
  32.4 | 2.85: 7.70e-4, 3.86e-3, −0.19 %, 81.5 | 2.33: 7.61e-4, 4.47e-3, −0.15 %, 169. Tet2 at matching h:
  δh 1.18e-3/6.7e-4/4.3e-4/2.8e-4, δr 2.9e-3/1.0e-3/6.4e-4/5.0e-4. Inferred: δh follows Tet2 only at the
  coarsest size, then a floor ~7.6e-4; δr is at a ~4–5e-3 floor at every size (the observed geometry: rims,
  remaining volume), so mesh refinement past h ≈ 5 buys nothing for the observed mesh.
  Figures: comparison_aligned_nz10/, volume_aligned_nz10/ (Hex2, Tet2, aligned observed only). ms/step of
  Hex2/Tet2 are from older solver versions: not comparable. Hex2 volumes skip nz 8/10/16 (rebuilt ≠ paper).
- 2026-11-09: owner: plot only Hex, Tet and Tet2_observed_curved_uniform "but name it as observed" →
  `style_as` kw (series drawn under another style key); comparison_hex_tet_observed_final/, volume_final/
  (nz ≤ 10, the aligned series as "Observed", green diamonds).
- 2026-11-09: owner: no timing ("the pipeline was optimized at a later point"); only radius and height.
  `timing=false` (no cost figures, no ms_per_step column); comparison_hex_tet_observed_final/ regenerated.
- 2026-11-09: owner: "why is there no difference in the radius?" Verified: the observed δr floor is the two RIM
  points of get_r's profile (first surface node per integer z: the table rim and the plate rim), 0.4–0.75 mm short
  at every size (marching-cubes bevel ≈ 1 voxel, field d0.5 → 0.5 mm). Without them δr converges: 1.41e-3,
  6.3e-4, 4.7e-4, 3.9e-4, 3.6e-4 (nz 2–10). Mesh refinement cannot remove the bevel: a geometry/perception error.
- `plot_radius_profiles` (observed_convergence.jl): final r(z) per size over free_curve2000 (TFEM), one figure per
  series (radius_profiles/). Tet2 template runs are NOT on disk (only Tet2/plots PDFs), so no Tet2 figure.
- Owner moved the Hex2 CSVs from the mesh_convergence_analysis root into Hex2/ (2026-11-09); code reads Hex2/.
- Cleanup (owner: "too many observed mesh folders"): mesh_convergence_analysis/ now holds Hex2/, Tet2/,
  Tet2_observed_curved_uniform/, comparison_hex_tet_observed/ (height+radius, "Observed"), volume/,
  radius_profiles/. Deleted: the stale observed/ sweep (7.8 GB), Tet2_observed/, Tet2_observed_curved/ (CSVs; their
  ground_truth runs remain and regenerate them), and all intermediate comparison/volume folders. The CLI with no
  args now writes exactly these figures. Disk 17 GB free.
- 2026-11-09: owner: "delete the superceded ones" → removed ground_truth/.../Tet_2_observed (35 GB) and
  Tet_2_observed_curved (19 GB). Left: Hex_2, Tet_2_observed_curved_uniform, #12058633. Disk 70 GB free. The
  straight/curved-surface-sized numbers survive only in these notes (2026-11-08 entries).
- 2026-11-09: ground_truth/.../constant/#12058633 (created 2026-10-23, the disk-recovery day) was a partial, damaged
  recovery of paper 1's Hex2_16/cylinder/1–6: 512 of 8953 files, 439 = published content + zero padding to 4 KiB,
  73 with foreign blocks mid-file. All present intact in Shared Vol published_4TU_2026-10-16/SMEAR_ground_truth.zip
  (ground_truth/sim_data/Stokes/force/constant/Hex2_16/). Deleted on the owner's word. Shared Vol is nvme0n1p2,
  not auto-mounted: `udisksctl mount -b /dev/nvme0n1p2`.
- 2026-11-09: owner needed the Tet2 template run at nz 6 for a ParaView snapshot (the template runs were not on
  disk). Re-run with `write_gt_data` and mesh_convergence_analysis's exact parameters (not the sweep itself: with
  nz_list=[6] it would rewrite the Tet2 CSVs with one size) → ground_truth/.../constant/Tet_2/convergence_analysis/
  mesh_convergence_analysis/mesh_sz_6 (1.7 GB, vtkFiles/{geometry,velocity,pressure}.pvd + 2001 .vtu each). Final
  h 37.5307164 vs the stored Tet2 sweep 37.5307159 mm (rel. 1.3e-8): same simulation. Script: session scratchpad
  tet2_nz6.jl (not kept). ground_truth now has Tet_2_observed and no Tet_2_observed_curved_uniform: presumably the owner renamed it (inferred, not checked).
- 2026-11-09: owner: the radius error "should be relative RMSE" = sqrt(mean((r−r_ref)²))/sqrt(mean(r_ref²)) (the
  equation in the paper text). The code had sqrt(mean(((r−r_ref)/r_ref)²)) (RMS of relative errors) since paper 1.
  forward_convergence.jl line ~316 changed; new kw `element_shape=:Tet|:Hex` (was hardcoded :Tet, so Hex2 could not
  be recomputed). Both definitions on every stored run: ratio 0.978–1.008 (observed 0.978, Tet2 nz6 0.980, Hex2
  0.989–1.008). Recomputed Hex2 (nz 2–16, stored runs), Tet2 (nz 6 reused, nz 2/4/8 re-run: h_eff and δh identical
  to the stored sweep; 220 MB/715 MB/3.4 GB with VTK) and the observed curved+uniform series (nz 2–10, reused);
  regenerated comparison_hex_tet_observed/, volume/, radius_profiles/ (observed_convergence.jl, no args).
  New δr: Hex2 2.13e-3 → 6.37e-5; Tet2 2.87e-3, 1.02e-3, 6.29e-4, 4.94e-4; observed 4.83e-3, 4.31e-3, 5.36e-3,
  3.77e-3, 4.37e-3. The ground-truth folder is now Tet_2_observed (renamed outside the code); code and plots still
  expect Tet_2_observed_curved_uniform, so the run used a temporary symlink (removed). Not resolved: ask the owner.
- Paper text (2026-11-09): n_s in the rRMSE is the number of 1 mm height levels holding a free-surface node (lowest
  node per level, get_r), not the number of free-surface nodes (n_s = 4 for Hex2 nz 2, 38 for observed).

## 2026-11-09 (evening) — mesh quality over time (owner: "to see if they need to be regenerated mid experiment")

- `mesh_quality(mdl, cache)` / `mesh_quality(X, IEN, ΔN_x_gp)` (stokes_solver.jl, exported), per element from J at the
  volume Gauss points (worst point counts): `mean_ratio` = 3 det(J)^(2/3)/‖J‖²_F (Knupp 2001; J maps from the master
  element, which is the REGULAR tet here (see the simplex-weight gotcha) and the cube, so 1 = ideal shape) and
  `scaled_jacobian` = min det J / max det J (curved-element distortion). Owner chose both. Orientation: Gmsh meshes may
  have det J < 0 throughout (mesh_observed_test allows it), so "inverted" = against the mesh's dominant orientation
  (sign of Σ det J); then mean ratio < 0, scaled Jacobian ≤ 0. Gauss points only (no Bezier bounds).
- `simulate` returns a 9th output `quality`: per instant (as `volume`) a named tuple min_mean_ratio, median_mean_ratio,
  min_scaled_jacobian; `write_sim_data` writes data/quality.csv (header row). Callers destructuring ≤ 8: unaffected.
  Cost ≈ 2 ms per call at nz 6 (≈ the volume's); avg_time.csv of new runs includes it.
- Checks: regular P2 tet 1/1 (also mirrored, scaled), flattened ×0.05 → 0.20; t = 0 at nz 6: Tet2 (1430 tets) mean
  ratio min 0.395 / median 0.817, scaled J min 0.893; observed curved+uniform (2093 tets, Gmsh again ≠ earlier counts)
  0.374 / 0.801 / 0.775; Hex2 (192) 0.944 / 0.946 / 0.467 (curved side elements).
- Carreau/5 (53.5 s, dt 0.1, h 40 → ~20), nz 6, sensitivities off, scratch script quality_carreau5.jl (not kept):
  mean ratio min / median, scaled J min at t = 0 → 53.5 s: observed 0.374 → 0.149 / 0.801 → 0.547, 0.775 → 0.285;
  Tet2 0.395 → 0.206 / 0.817 → 0.559, 0.893 → 0.655; Hex2 0.944 → 0.466 / 0.946 → 0.604, 0.467 → 0.381. Smooth,
  monotone, no inversion. A homogeneous squeeze to h/h0 = 0.5 alone takes an ideal element to 3/4.25 = 0.71, so most
  of the median's drop is the global flattening, not local distortion (inferred). h end: observed 20.30, Tet2 20.49,
  Hex2 20.41 vs GT 19.999. ms/step 42.6 / 16.2 / 17.5 incl. quality.
- No remeshing threshold decided. Proposed test (not done): regenerate mid-run and compare h(t) with the unremeshed run.

## 2026-11-12 — optimization code restored on `features/volume_update` (owner: "cherrypick them and add to optimization folder")

- Removed from this line by cc86cbf (linear_elasticity strip-down); `src/optimization/` was an empty folder here.
  No literal cherry-pick: the commits that wrote these files also touched Stokes/PostProcess code that this branch
  re-ported differently on 2026-11-05. Took the files from realtime HEAD (d19ff68) with `git checkout -- <paths>`,
  unchanged: cost_functions.jl, smearOptimize.jl, window_estimation.jl + the three tests. c24b2b9.
- Dependency check before copying: every function the three files call is defined on this branch (scripted diff of
  definitions realtime vs volume_update); their usings (ArgCheck, NearestNeighbors, Plots) are deps already.
  Included after solver/run_example.jl (realtime had them before geometries/solver; order does not matter, only
  functions). Docs: api.md never listed them (missing_docs is warnonly), nothing to add.
- Committed with the uncommitted 2026-11-09 mesh_quality work left out (only the optimization hunks of
  src/smearFEM.jl staged via `git apply --cached --unidiff-zero`).
- `Pkg.test()` (sandbox depot): 98093, cost_functions 34, stokes_optimization 93868, tikhonov 41 (= the 2026-09-19
  baselines); 1 fail = Aqua stale deps CurveFit/Dierckx, pre-existing.
- Not restored (owner, 2026-11-12: "we do not need them for now"): replicate statistics in src/analysis, experiments/paper_1 (the callers of
  fit_model/estimate_window), experiments/model_optimization, PostProcess's add_noise/outlier helpers.

## 2026-11-12 (later) — costs in 2D and 3D; SignedDistanceCost removed; the paper-2 gated cost

- b254f7c: every cost takes 2 × n or 3 × n frames (n × d read too; a frame of 2–3 points is read as d × n). Residuals
  stacked coordinate by coordinate; divisors kept (length(pairs) = 2·n_pairs, Chamfer 4), so a 2D contour lifted to z = 0
  costs exactly the same. fit_model: 3D observations → side-surface nodes + their 3D sensitivities, no projection
  (`_simulate_contours(model, scene, conditions, obs)`, `_point_dim`). Test: fit_model_3d_test.jl recovers θ_gt = (100,100)
  from (70,130) with :gn, :lm, :gn_tikhonov at rtol 1e-3.
- A point-to-plane variant was built first and fitted its plane through the neighbours' CENTROID: on a coarse curved
  sample (r 25, ~6 mm spacing) the centroid lies inside the surface, cost ≠ 0 at θ_gt, the fit ran to β = 1e12. Plane
  through the matched point fixed it. Then the owner removed SignedDistanceCost entirely (bb960eb; never used).
- FieldCost (r_i = φ_s(x_i), Bylow 2013) proposed and REJECTED by the owner: under probe contact NaN in φ_s means
  unobserved (occluded) or deep inside, not "far", so clamping NaN to μ biases the fit. The handoff (§2.6) had already
  decided the cost; check claude_docs/handoff.md before proposing estimation-method changes.
- 83e8b1b `GatedClosestPointCost(; patch, max_angle_deg)`: per node the closest observed point inside a cube of edge
  `patch` (inrange on the ball through the cube's corners, then the box test; the nearest point overall can lie outside
  the cube while a farther one is inside), kept iff dot(n̂, n_m) ≥ cos(max_angle)·|n̂||n_m| (false for NaN). Owner:
  cube 5×5×5 mm instead of the handoff's radius L; 5°; tune by trial and error; skip frames without pairs; accept the
  re-pairing risk; side nodes now, top surface with the indentation model.
- FE normals `_side_normals(model, X)`: ∂V/∂x_a = Σ w det J J⁻ᵀ∇ξN_a, sign from the total signed volume (Gmsh det J < 0).
  Needs no face lists (gmsh cylinders read the Lateral faces but never store IEN_sides; structured meshes have none).
  Off the rims, cos to radial > 0.999 on the Hex2 ne 6 cylinder.
- Occlusion test: hiding the side nodes with y > c + 10 (846 of 2448 pairs over 6 frames) still recovers θ_gt at 1e-3;
  log line "kept 1602 of 2448 node pairs".
- Pkg.test() 98139: all pass except Aqua stale deps (CurveFit/Dierckx, pre-existing). Sandbox: Pkg's registry update is
  blocked (pkg.julialang.org), harmless.
- Open: the observed side currently = φ_s crossings + normals; φ_m (combine_fields) is not in perception's per-step driver
  yet, so the contact boundary under the probe is not in the observations. Patch/angle on real data: trial and error.
- Same day, owner: "we could do a radius of 5mm as well" → `GatedClosestPointCost(; radius, max_angle_deg)` beside
  `(; patch, ...)`, exactly one (ArgumentError otherwise). A 5 mm radius reaches 5 mm; the 5 mm patch only ±2.5 mm per
  axis. Tests: a point 4.9 mm away is kept by the ball and refused by the cube; 5.2 mm refused by both.

## 2026-11-19 — the FE mesh's bevel at sharp edges; sharp-edge patches for Gmsh ([not decided], off)

Owner: the framework is for any soft-material shape (no rim/side/top node sets); the FE mesh must keep sharp edges,
without a finer mesh (50 Hz). Measured on Carreau/5 step 0 against its GT, top rim only (z > table + 2 mm; the bottom rim
of the 11-05 no-cut fields carries table crossings). Scripts and numbers: scratchpad `bevel_vs_edges.py`, not kept.
- **Zero crossings keep the edge** (owner's point): positions within 0.07 mm (p95) of the GT right at the rim for
  Δ ≤ 0.5. Their normals lean within ~1 mm of it (median 20–37°, p95 up to 49°; central differences over 2Δ).
- **Where the bevel comes from** (GT → surface at the rim, median / p95 mm): marching cubes of the closed field (what
  Gmsh gets) Δ 1: 0.30 / 0.49, Δ 0.5: 0.06 / 0.32; Gmsh's 3 mm mesh of the Δ 1 field: 0.62 / 0.87. Gmsh had no curve at
  the top rim (top and side were one surface, entity 2), so straight 3 mm element edges cut across it. `_close_field`'s
  +Δ fill does NOT add to it: it closes gaps and improves the surface (p95 0.66 → 0.49 at Δ 1).
- Undefined voxels just outside the rim (7–11 % of the voxels within 1 mm, above the top and outside the radius) leave
  gaps up to ~0.7 mm at every Δ in perception's φ_s. Cause not established (guess: rays past the outline → beyond the cap).
- **Detecting sharp edges on marching cubes:** a 90° edge becomes ~two 45° steps, so per-edge dihedral angles fail (also
  why Gmsh's ClassifySurfaces merged the cap into the side on 11-01). The spread of the triangle normals within 3Δ,
  acos(|Σaₖnₖ|/Σaₖ), separates: rim p5 ≥ 32°, smooth parts max 9.5° (Δ 1) / 13.4° (Δ 0.5).
- Built: `_sharp_edge_patches(V, T, free; feature_angle, radius, min_area)` (mesh_observed.jl): band = spread >
  feature_angle/4; the band cuts the free surface into patches; patches < elem_size² join the band; band triangles join
  the neighbouring patch with the closest normal, front by front. `mesh_from_field(...; feature_angle=nothing)`
  [not decided, off]: each patch is its own surface entity (2, 3, …), template `observed_tet.geo` takes `n_free`
  (`Surface Loop {1:n_free+1}`, Free = {2:n_free+1}). Off: mesh bit-identical to before (test cylinder, Δ 0.5, Tet2).
  Gmsh copes with the side as an annulus patch.
- Carreau/5, 3 mm Tet2, rim GT → mesh median / p95 / max mm and nodes:
  | | default sizing off | on | uniform_size off | on |
  |---|---|---|---|---|
  | Δ 1 | 0.61/0.86/1.04, 30 517 | 0.40/0.55/0.68, 42 233 | 0.62/1.00/1.35, 21 034 | 0.40/0.58/0.76, 21 988 |
  | Δ 0.5 | 0.45/0.77/0.97, 32 595 | 0.16/0.37/0.52, 35 885 | 0.59/0.91/1.09, 21 344 | 0.16/0.37/0.52, 21 808 |
  Default sizing (from the marching-cubes triangles) refines along the new zigzag curve (+38 % nodes at Δ 1);
  `uniform_size=true` keeps it to +2–5 %. Volume −0.22 … −0.40 % in all. Far from the rim unchanged (p95 0.03–0.04).
- **Worst tet gets worse with the option:** min quality (6√2V/l_rms³) 0.25 → 0.03 (Δ 0.5 uniform; one element < 0.1),
  1 % and median unchanged. Likely the zigzag patch boundary. Not fixed (owner's call: smooth the boundary, or Gmsh
  Netgen optimization).
- Tests (mesh_observed_test.jl, 72 pass): dome → one patch; cylinder → top and side; mesh with the option: ≥ 40 nodes on
  the rim, rim gap < half of off, node count within 10 %, positive volumes, entities {1,2} off / {1,2,3} on. Mutation
  (band threshold ×16) fails 5 of them. Pkg.test(): 98 188 pass, 5 fail = Aqua stale deps + fit_model_3d on fields
  (both known).
- Not done: `observed_cylinder_meshes` (Stokes plate variant) unchanged; the 11-13 field work still has no notes entry.

## 2026-11-19 (later) — FE mesh conformed to the camera observations ([not decided], off); table-rim kink; Gmsh's environment; 50 Hz

Owner: "the mesh should conform with the camera observations even at sharp edges", at the Hex2-ne-6 size (6.667 mm =
40/6), at 50 Hz. Then, on the first conform run's VTKs: "it looks fine but creats kinks like this" (a peak at a rim), and
"improve the mesh iteratively till perfect. Check on the 50HZ REQUIRMENT as well" (owner afk). Field: Carreau/5 step 0,
Δ 0.5, no table cut. Scripts: scratchpad `bevel/` (evaluate.jl, kinks.py, final_checks.py, h_error.py, env_test.jl), not kept.
- **Built:** `conform::Bool=false` in `mesh_from_field`, `observed_cylinder_meshes`, `ObservedCylinder` (7th field) and the
  driver (`single_simulation.jl observed <h5> <size> <sim dir> conform` → folder `..._conform`). `_conform_to_observations!`
  (mesh_observed.jl) puts every boundary node on the zero crossings (`zero_crossings`, field_crossings.jl): dual contouring's
  least-squares placement (Ju et al. 2002) along 1 / 2 / 3 directions for a node on 1 / 2 / ≥ 3 patches (face / sharp edge /
  corner), from crossings within 2Δ (face) or 5Δ (edge, corner: past the bevel) whose normal is within 30° of the patch's FE
  normal; table and plate nodes move in their plane only; a move that inverts an element is halved up to 4 times, then
  undone. Patches = per-patch physical groups `Patch<i>` in both templates. conform sets `feature_angle = 60` when unset and
  `uniform_size = true`; with `curved_boundary` it throws.
- **The owner's kink was a table-rim node off the table:** node 1 started 0.072 mm above it and sank to −1.42 mm during the
  squeeze. The plate/table sets came from Gmsh's node sets of the surface groups, and Gmsh puts the rim curves' point nodes
  in no surface group, so conform moved them like lateral nodes and the BCs (`z == 0`, `z == h`) did not hold them. Fix (both
  meshers): the in-plane nodes are those of the plate/table faces (`unique(vec(IEN))`), and every node at z = 0 / h is in the
  sets. Tests that did not catch it: the synthetic cylinder and box have axis-aligned normals, so a free rim node only moves
  sideways; a bulged side pushes rim nodes INTO the plane, where the clamp to [0, h] hides it. A waisted side (normals tilted
  away from both planes) fails before the fix; so does the dome's table check.
- **conform needs uniform sizing:** default sizing (from the marching-cubes triangles) puts small elements across the bevel;
  moved to the sharp edge they fold: moves halved, rim gaps and slivers left. The driver's first conform run (4128 nodes,
  default sizing) had a fold > 60° from step 516 (147° at the end, at the plate: corner 638 1.59 mm below the plate, its
  mid-nodes 0.79 mm). Synthetic Δ 1 plate: default 9 moves halved, rim gap 1.55 → 0.80 mm, worst tet 0.251 → 0.169;
  uniform 0 halved, gap → 0.0–0.09 mm, worst tet kept (0.233 → 0.233, 0.234 → 0.240). Hence `uniform_size |= conform`.
- **Conformity** (same 4222-node mesh off → on, default sizing; crossing → FE surface p50/p95/max mm by distance from the true
  edge): 0–0.5 mm 0.50/0.71/0.75 → 0.05/0.12/0.18; 0.5–1 0.49/0.78/1.14 → 0.08/0.19/0.22; 1–2 0.27/0.55/0.84 → 0.02/0.19/0.23;
  2–4 0.14/0.36/0.65 → 0.01/0.17/0.19; faces 0.06/0.18/0.43 → 0.003/0.016/0.10 (uniform sizing the same). GT top rim → FE side
  0.61/0.94/1.08 → 0.06/0.12/0.16 mm. Rim angle at the plate p5/p50/p95 74/81/85° → 89/91/93°, table 73/79/83° → 86/90/91°.
  Volume 77 688 → 78 540 mm³ (πr²h 78 540). Lateral folds at t = 0 p99/max 12.9/20.5° → 6.8/12.0°.
- **Final run** (`observed_carreau5_drop_nocut_d0.5_e6.667_conform_v2`, 833 MB, VTKs in data/vtkFiles: geometry, velocity,
  pressure .pvd): 2900 nodes (P2), 465 (P1), 1612 tets; 961 boundary nodes moved (largest 1.18 mm), 0 halved, 0 undone. Over
  the squeeze (final_checks.py on the VTUs, ParaView's subdivision-level-1 triangles): lateral fold p99/max 7.6/13.4° at t = 0,
  21.3/32.5° at the end (2 > 30°, none > 60°); no node above the plate or below the table at any step. Worst mean ratio
  0.387 → 0.200, volume −0.065 %. The bevelled mesh (4128 nodes) goes 0.23 mm below the table and 0.68 mm above the plate,
  and (4222-node mesh) folds over at the table rim from step 466 (180°). The old `..._conform` folder (1.1 GB) is the run
  before the table-rim fix, kept until the owner decides.
- **h(t) against the GT** (end error, % of the 20.0 mm squeeze): conformed +0.47 mm (2.4 %), exact cylinder r 25 h 40 at the
  same size +0.49 (2.45 %), bevelled +0.15–0.16 (0.7–0.8 %), bevelled at 3 mm +0.09 (0.43 %). The conformed mesh behaves like
  the exact geometry: the remaining error is the 6.667 mm discretisation's (over-resistance). The bevelled mesh looked better
  because its 1.1 % missing volume offset that (inference, not separated by a run).
- **50 Hz** (`simulate(...; sensitivities=false)`, `Conditions()`, `-O3 --threads=auto`, i7-11800H, quiet; 534 steps):
  conformed 2900 nodes median 11.4 ms, mean 12.2, p95 20.4, max 83.8, 28 steps > 20 ms; exact cylinder (2555) 9.9 / 10.6 /
  18.7 / 79.0, 27; bevelled default sizing (4128) 18.6 / 20.1 / 31.6 / 89.9, 79. With sensitivities: 14.5 / 12.5 / 24.6 ms
  median. Of the conformed run's 28 slow steps, 11 hold a GC (241 of 791 ms; 14 collections, 276 ms in all); the others reach
  28 ms (the refactorisations, 13–16 ms every 26–43 steps). `mesh_quality` + `mesh_volume` cost 3.2 ms of every step.
  Verdict: 50 Hz on average and at the median, not as a hard per-step deadline. Single-threaded (`julia --project`, as the
  earlier evaluations and the driver runs ran) the conformed mesh took 13.8–14.4 ms median. Not done (solver side, owner's call):
  optional per-step diagnostics, fewer allocations, refactorisation off the critical path.
- **Gmsh's mesh depended on the inherited environment:** once initialised, Gmsh.jl appends `:<Sys.BINDIR>/` to PATH and sets
  PYTHONPATH, so the first observed mesh of a session differed (Carreau/5: 4222, then 4128, 4128 nodes). The old runner in one
  folder, synthetic cylinder: 7052 (before init) / 6985 (padded env) / 7146 (after init) nodes. `_run_gmsh` now runs the CLI
  in the .geo's folder on relative names with PATH = gmsh's folder, HOME, LANG=C: 7052 all three times (twice). The FOLDER
  can still change it: the synthetic cylinder gives 7052 in eight `/tmp/claude-1000/jl_XXXXXX` folders, 6985 in longer ones;
  Carreau/5 gave 4128 in every folder tried. Mechanism not established (guess: ties broken by pointer order inside Gmsh,
  which the symmetric synthetic input has and a noisy field rarely does). Not ASLR, `prlimit`, or the thread count.
- **Tests** (mesh_observed_test.jl, 104): new "rim nodes stay on the planes" (waisted side) and the dome's table check (both
  RED before the fix), "under a plate" checks `uniform_size = 1` in the .geo (RED before), "the mesh does not depend on the
  environment" (RED with the old runner: 7052 vs 6985). Replaced: "... on the folder or the environment" (unfixable, above).
  Changed: "sharp-edge patches in the mesh" node-count bound 10 % → 40 %: default sizing gave +19 % outside the sandbox
  (passed inside); Carreau/5 had +10–38 %, so 10 % held only in some folders. 104/104 in the sandbox and outside.
  `Pkg.test()` outside the sandbox: 98 220 pass, 5 fail = Aqua stale deps + fit_model_3d on φ_s fields (both known; that
  test's Hex mesh cache dates from 07-14, so the Gmsh change did not touch it; its fitted values moved with the uncommitted
  11-13 field work in cost_functions.jl and the tests).

## 2026-11-20 — are the observed meshers general? Group-tag bug fixed; plate error; free-space counts; camera test

Owner: "is the meshing general for all shapes?", then "I am talking about arbotrary shape observations from a camera as
well". Answer then: not yet. Plan approved ("go ahead"), with the owner's choices: plate height "Error, don't cut",
cavities "Store free-space counts", camera test "Static shapes, t = 0". All code below is uncommitted (owner commits).
- **Group-tag bug (fixed):** `_write_surface_msh` wrote each triangle as `t 2 2 entity entity`, so the entity was also an
  MSH 2.2 physical tag; Gmsh imported unnamed physical groups 1..n and the templates' named groups (Bottom, Free/Lateral,
  Top, Patch i) took the same tags and merged with them: `mesh_from_field`'s Patch i = surfaces {i+1, i+2};
  `observed_cylinder_meshes`' Top (tag 3) = the plate only with one lateral patch, so with ≥ 2 (a box under a plate) a
  side face was in Top and snapped to z = h (inverted tets). Carreau/5 had one lateral patch: the 11-19 deliverable's
  groups were right. Fix: physical tag 0. Tests: "patch groups: one face each" (L-block, 7 groups, each net normal within
  5° of an axis), "patch groups under a plate: Top holds only the plate" (box): RED (8 failures) → GREEN. The tests that
  count entities now read field 5 (`surface_entities`), since field 4 is 0.
- **The fix changed the meshes and ended their folder dependence (11-19):** Carreau/5 gave 2785, 2822 or 2900 nodes by
  folder (the 11-19 deliverable: 2900), now 2884 in every folder; the synthetic cylinder 7052 or 6985, now 6985 (4900
  conformed). 9 folders of 26–157 characters, two inputs; `_run_gmsh`'s docstring says so. Rerunning the driver now gives
  2884, not 2900.
- **Plate (owner: error, don't cut):** `observed_cylinder_meshes` takes the plate at the median column top
  (`_plate_height`) and cut the field there; now > 1 % of the material above it is an `ArgumentError`. Cut share measured
  (analytic fields, scratch cut_share.jl): Carreau/5 0, cylinder 0, noisy σ 0.1Δ 0, σ 0.3Δ 0.33 %, waisted 0, hex prism 0,
  dome 12 %, frustum 29.8 %, L-block 33 %. Test: the dome raises. RED → GREEN.
- **Free-space counts (owner: store them):** perception's `free` (cameras seeing the voxel as empty, written with
  `--save-field` since before this work) is read by `read_perception_steps` into `PerceptionStep.free` (UInt8 or `nothing`;
  the live link sends none) and passed by `mesh_from_field(step, grid)`, `ObservedCylinder` (8th field) and the driver.
  `_close_field(...; free)`: unobserved voxels some camera saw as empty are outside (Δ); enclosed unobserved voxels
  face-adjacent to them raise "not closed" (an unseen patch or an unseen cavity). Tests: a cup whose cavity was seen meshes
  (volume within 5 %); an unseen cavity and the side-wall hole still raise; no counts: as before. Carreau/5's file: counts
  ≤ 2, 155 103 NaN voxels with counts, none with φ < 0; its mesh is identical with and without them (2884 nodes).
- **Suite:** mesh_observed_test.jl 121/121; `Pkg.test()` outside the sandbox 98 237 pass, 5 fail = the known two (Aqua stale
  deps; fit_model with GatedClosestPointCost on φ_s fields, 4).
- **Camera test (owner: static shapes, t = 0):** `SMEAR-DataFiles/camera_test_static/{lblock,frustum,blob}` (475 MB; scripts
  and logs in `scripts/`). OBJs in the FE frame: the probe's L-block (40 × 30, 15 | 30 mm) turned 20° about z, the probe's
  frustum (r 25 → 10, h 30), an irregular blob (star-shaped, dimple, overhang 1.1 mm median / 1.8 max at its foot). Rendered
  one frame with the v6 four-camera scene (`blenderproc run src/render_data.py`, then `renderer.post_process` from
  smear_ros: `renderer.py` no longer starts in smear_blender, h5py is gone from ~/.local), fused with the mesh-init
  settings at Δ 0.5 (`--mu 3.137 --cap 7 --free-space-veto --behind-dropoff --save-field`) + the table-plane removal
  (`--table-margin 10`), meshed at 6.667 mm. Scored with perception's `GroundTruth`: area-uniform GT samples → mesh,
  GT sharp edges (> 30°) every 0.25 mm → mesh, through the P2 nodes (conform moves mid-nodes up to 0.85 mm off the chords;
  gt_comparison.jl's corner-only OBJ understates conformed meshes).
  - With perception's default masks (100 px OPEN/CLOSE) only the frustum meshes: the OPEN keeps only what a 100 × 100 px
    square fits in (~16 mm here), so it removed the L-block's lower step in cameras 2 and 3 and clipped the blob's dome
    top and sides in all four; the band then has holes and both fail "not closed" (correctly: the interior is open).
    With `--mask-kernel 30` or `--no-mask-smoothing` all three mesh, plain and conformed, no inversions.
  - p95 [mm] GT → mesh surface / table rim / upper edges, volume, plain → conform: frustum (100 px) 0.70 → 0.06, 1.06 →
    0.02, 1.46 → 0.06, −2.20 → −0.20 %; blob (30 px) 0.49 → 0.11, 0.82 → 0.00, —, −2.75 → −0.65 %; L-block (30 px)
    0.92 → 0.46, 1.31 → 0.26, convex 2.07 → 1.32 and concave 1.65 → 1.21, −1.70 → +0.24 %. Raw masks alike. Worst
    quality plain → conform: frustum 0.257 → 0.253, blob 0.250 → 0.346, L-block 0.252 → 0.138 (raw 0.297 → 0.189).
  - **Open: the L-block's vertical edges do not conform** (median 0.30–1.29 mm off; horizontal edges 0.02–0.04): conform
    halved 62–80 moves and found no crossings for 20–22 nodes on it (0 halved on the others), and put some nodes 0.5–1.4 mm
    outside a true face. Not the algorithm on clean data: the analytic L-block turned 20° conforms every edge group to
    p95 ≤ 0.061 mm (max 0.079). Perception's crossings near those edges are well placed (p50 0.04–0.19 mm within 1.5 mm)
    but their normals are tilted more than at horizontal edges (median 13–15° vs 7.5°); dual contouring follows the
    normals, so that is the likely cause (inferred, not verified; most vertical edges are some camera's silhouette).
  - Squeeze mesher: the plate error on all three (frustum 29.8 %, blob 8.7 %, L-block 1.1 %: its median column top fell on
    the tall part's bevelled rim, 0.47 mm under its top).
  - **ParaView files for the blob (owner asked):** `blob/vtk_k30/` (world frame, mm): mesh_plain / mesh_conform.vtu (Tet10,
    `distance_to_true_surface_mm` on boundary nodes, `tet_quality`), true_surface.vtu, observed_crossings.vtu (`normal`,
    distance); `blob/blob_closeup.png`; `scripts/blob_vtk.jl`. **Gotcha: a conform run's `observed.msh` holds the nodes
    before conform** (`_conform_to_observations!` moves them after Gmsh writes it), so both meshes were remade in a scratch
    folder and checked equal to the saved boundary.obj (control: the plain remake differs from conform's). Free-surface
    nodes to the true surface p50 / p95 / max: plain 0.12 / 0.38 / 0.59, conform 0.02 / 0.10 / 0.40 mm. Crossings: 139 of
    18 004 are > 1 mm off (max 3.86), all at table height (z −0.2…0.4 mm) around the foot (radius 18.6–23.7 mm); the
    Julia distances give perception's `gt_error` p50 / p95 / max exactly.
  - **Element sizes: judge them with ParaView's Crinkle clip.** A plain Clip/Slice first splits each Tet10 into linear
    sub-tets: 5.3–5.6 polygons per crossed tet on the blob, half under 1 mm², which the owner read as small elements. The
    blob has none (`scripts/element_sizes.jl`, corner edges min / p50 / max, h = 6.67 mm): plain (default sizing, 816 tets)
    3.06 / 6.35 / 10.65, plain uniform and conform (422 tets) 3.5 / 7.7 / 13.5; no tet's mean edge < h/2. The spread is to
    the large side (the uniform meshes' median tet is 1.3× a regular tet of edge h). Picture: `blob/blob_cut_vs_crinkle.png`.
  - **Uniform interior (owner: "I am talking about internal meshes"):** with conform's uniform sizing only 25 of the blob's
    422 tets have no corner on the surface (~6 elements across at 6.67 mm), sized 7.6–9.2 mm: Gmsh leaves the interior
    coarser than elem_size. `/usr/bin/gmsh` 4.12.1 has no Netgen (`Mesh.OptimizeNetgen` and the Frontal 3D algorithm
    fail); HXT is no more uniform. A BCC lattice embedded inside (cube edge elem_size / 0.911, so the mean tet edge is
    elem_size; inside the closed field and ≥ 0.5 elem_size from its surface; `Point{…} In Volume{1}`) gives 110 interior
    tets, all identical (6.67 mm, quality 0.930); all tets p5–p95 5.58–7.95 mm (was 5.91–9.97); 1123 nodes (was 842),
    worst quality 0.263 (was 0.315), both before conform. Margin 0.75 elem_size: 1021 nodes, worst 0.253. Scratch only
    (`scripts/interior_uniform.jl`, figure `blob/blob_interior_now_vs_lattice.png`); plan proposed, not implemented.
- **Correction:** the probe's axis-aligned analytic L-block still has one corner 0.9–1.15 mm off and a 0.005-quality sliver
  after the fix, so that corner was not the group bug (earlier in this session I said it was). The turned one has neither;
  its faces on voxel centres are a guess at the cause, not checked.

## 2026-11-20 (later) — `lattice`: a uniform interior in mesh_from_field

- **Owner:** the interior elements should be uniform. No shape-specific templates or settings: `observed_cylinder_tet.geo`
  should not exist. The plate is the indenter, the next step. So the lattice is in the general mesher only;
  `observed_cylinder_meshes` and its template are untouched until then (they still carry the 50 Hz squeeze).
- **`mesh_from_field(...; lattice=false)` [not decided]:**
  - `_lattice_points` puts a BCC lattice inside the closed field, at least elem_size / 2 from its surface. The cube edge is
    a = 3 elem_size / (1 + √3), so its tets (2 edges a, 4 edges √3/2 a) have mean edge elem_size. The distance is taken
    over the triangles at the 32 nearest vertices (`_distance_to_surface`, `_closest_on_triangle`).
  - `lattice.geo` is always written (empty when off) with `Point(100000 + i)` and `Point{…} In Volume{1}`.
    observed_tet.geo includes it after the volume. The option sets uniform_size.
- **Not every interior tet is a lattice tet.** On the test cylinder (r 30, h 40, 6 mm) 2272 of 2340 are (97 %). At the
  lattice's border Gmsh joins its points across a cube face (edges 0.87 ×3, 1 ×2, 1.41 a; 34 tets) and adds a few points
  in the layer (7 points, 34 tets). The tets among lattice points with all 14 neighbours are all BCC (720 of 720).
- **Tests** (`mesh_observed_test.jl`, 134): lattice points (inside, ≥ margin, BCC spacing, count); uniform interior with
  and without conform (the tets among fully surrounded lattice points all BCC, > 90 % of interior tets BCC, nothing
  inverted, uniform_size on); off by default (`lattice.geo` holds no points). Red first (4 errors: no `lattice`). My
  first test claimed every interior tet is BCC; it failed on the cylinder for the reason above, so I narrowed it.
- **Camera-test shapes** (6.667 mm, `scripts/lattice_check.jl`; off → on): nodes / interior tets (BCC share) / worst
  quality after conform:
  - frustum plain 1781 → 1774, 107 (0 %) → 232 (100 %), 0.257 → 0.249; conform 1290 → 1868, 40 → 232 (100 %), 0.253 → 0.256;
  - blob plain 1528 → 1123, 99 → 110 (100 %), 0.250 → 0.263; conform 842 → 1123, 25 → 110 (100 %), 0.346 → 0.262;
  - L-block plain 1929 → 1605, 70 → 145 (93 %), 0.252 → 0.255; conform 1723 → 2149, 27 → 149 (91 %), 0.129 → 0.145.
  - Nothing inverted, nothing undone by conform; the L-block's halved moves 76 → 81, and Gmsh's "could not be inserted"
    3 → 6. With conform the lattice adds nodes (+25 to +45 %): without it the uniform-size interior had far fewer tets
    (frustum 40 vs 232). Without conform it removes some, because the lattice turns on uniform sizing.
- **Off: 5 of 6 meshes are byte-identical to the saved ones. The 6th (conformed L-block) is Gmsh's folder dependence, not
  the change.**
  - In one folder, the template with and without the Include gives byte-identical observed.msh, and surface.msh equals
    the saved one for all six.
  - Re-meshing the saved L-block inputs inside their own data folder reproduces the saved mesh (same md5), while any
    scratch folder gives another (3 nodes not inserted vs 4). Merging the same bytes as `surface_saved.msh` gives a third
    (5 nodes not inserted).
  - So Gmsh's mesh still depends on the paths for some inputs, against `_run_gmsh`'s docstring ("the same in every
    folder tried": 9 folders, two inputs). The blob, frustum and plain L-block did not change with the folder.

## 2026-11-20 (evening) — 50 Hz with the lattice; where a step's time goes (sensitivities on)

Owner: "check the 50Hz timing", then: conventions for the node count of any shape so the forward sim runs at 30–50 Hz;
picked "(a) typical step at 50 Hz, every step under 33 ms"; "yes need sensitivities"; "What can be improved in the
architecture to make things more efficient?". Scripts and logs: `claud_docs/realtime/step_cost_2026-11-20/` (scratch-loaded
copies of `observed_cylinder_meshes` + template with the lattice, and of `simulate` with phase stamps; no repo edit).
Case: Carreau/5 step 0 field (`carreau5_drop_nocut_d0.5.h5`), 6.667 mm, 535 force-control steps, `Conditions()`, -O3,
i7-11800H (8 cores / 16 threads, 24 MB cache).
- **Lattice vs 50 Hz (sensitivities off, same session):** conform 2900 P2 nodes median 14.7 ms; conform + lattice 4115
  nodes 25.2 ms (493 of 535 steps > 20 ms); plain 4128 21.9; plain + lattice 4115 23.2. h(end) − GT unchanged by the lattice
  (+0.466 vs +0.473 mm). Why: Gmsh's own uniform interior at 6.667 mm has mean edge 8.8 mm (334 interior tets); the lattice
  hits 6.7 mm (940). Same-session timing is slower than 19 Nov (2900 nodes 14.7–15.4 vs 11.4 ms), load or not.
- **Reference resolution** (owner: "effective volume π·25²·40/(6·6·6)"): structured Hex2 ne = 6 = 216 elements, 2197
  nodes (Hex1 343), `effect_elem_sze` 7.137 mm. The observed meshes have 1.32× (conform) to 1.9× (lattice, plain) its nodes:
  6.667 mm < 7.137 mm, and the lattice is denser than one corner node per 363.6 mm³ (that needs cube edge a = 9.0 mm).
- **Slow steps:** no mesh tried keeps every step < 33 ms. 2900 nodes: sens off 8 of 535 > 33 ms (step 1 always), sens on
  17–27; 4128 sens on 232. Max 92–148 ms.
- **Phases** (2900 nodes, sens on, median step 17.1 ms): solve 9.0 ms (53 %, 1 refinement round per step), assembly 4.1
  (22 %), `mesh_volume` + `mesh_quality` 3.6 (23 %), the rest < 0.3. Refactorization every ~25 steps (21 per run): those
  steps 33–35 ms. Allocation 3.4 MB/step, of which the two diagnostics 2.95 MB (1.44 + 1.51 MB per call): they drive
  the GC pauses (12 per run, up to 75–80 ms). Of 17–23 steps > 33 ms: 10–17 refactorization, 5–7 GC.
- **In isolation the parts are twice as fast** (factorize 14–15 ms; solve pair 4.0 ms (two calls) vs 2.8 ms as one 2-RHS
  call; residual 0.1; assembly 1.8; volume 1.5; quality 1.8). Cause: memory. Element matrices 13.2 + K 11.0 + Pardiso
  factor 20.4 MB > 24 MB cache; alternating assembly and solve reproduces the loop (assembly 2.0 → 3.6, solve pair
  4.7 → 8.1 ms). Not the cause: Julia threads 8 vs 16, MKL spin (`KMP_BLOCKTIME=0`): 17.0–17.3 ms either way.

## 2026-12-04 (late) — The fill's neighbours follow the free surface, not the volume elements (Claude Code)

- **Owner:** "Define neighbours by surface faces ... do that." `_surface_neighbours(mesh, nodes)` (volume_fill.jl) is
  now the free-face clique (`IEN_free`): candidates sharing a free face are neighbours, so the fill cannot cross a
  rim through a volume element's interior. The face diagonals are kept on purpose (the mean over a face is a local
  surface average; the bare edge graph gives a mid-node only its two edge ends). Fallback: `_element_neighbours`
  (the old volume graph) for meshes without free faces (the structured test meshes) and for a caller's node on no
  free face. One production caller (volume_update! l.583), four test call sites.
- **Why:** the element clique linked top and side faces of one rim element: on the run mesh 278 of 6 377 links
  crossed a rim (58% of links were not FE edges, mostly within-face diagonals). A graph-edge-only variant was
  measured and rejected: a mid-node then has only its two edge ends, so the affine error on a flat top hole
  doubled (0.023 vs 0.011 mm median on an analytic 5 mm Tet10 mesh).
- **Tests (in `volume_fill_test.jl`):** the neighbour list equals an independently built face clique; a node on no
  free face keeps the element graph; a flat top hole gives the same fill with both graphs (they differ only at the
  rim); the cross-rim transport test (top +1 mm, side 0) keeps the step at the rim (top-ring mean 0.772 vs 0.733
  with the element graph, side ring 0.374 vs 0.480). volume_fill_test 295/295. `Pkg.test()` 98 580 passed, the 5
  known failures (Aqua stale deps, 4 fit_model 3D).
- **A/B** (old tree from `git archive HEAD` vs the change; same recon, mesh, `--stick`, `--no-conform`, all three
  edge modes): the old tree reproduces the 2026-12-04 `stick_plain_20261204` run_A.csv exactly (except `ms`), so the
  comparison is valid. `matched`: the median node moves 0.0014 mm, p95 0.023 mm; two nodes differ by > 0.5 mm at
  the end (surface mid-node 1469 at 1.37 mm, interior mid-nodes 3210/3294 at 0.65/0.35 mm) at the occluded top rim.
  The measured surface is unchanged (median/p95 distance to the crossings within ~0.005 mm), no folds, final min
  mean ratio 0.2651 -> 0.2678. `straight`/`curved`: max 0.13 mm, p95 0.007 mm. Timing old/new: matched
  62.3/62.9 ms, straight 51.3/51.2, curved 79.7/78.6 (interleaved, same machine). Guard and curving columns
  identical.
- **Read:** the change is geometrically the intended graph and the measured surface and quality do not degrade;
  the two `:matched` nodes are in the occluded (made-up) top-rim region, so the difference is a fill branch, not a
  measured error. Watch it in the robustness gate. Committed 2026-12-07 (owner D0; volume_fill + node_normals tests 301/301).

## 2026-12-07 — The estimation cost uses the fill's node-to-surface matching (Claude Code)

- **Owner:** "the node to surface matching approach should be the one used for the cost function as well."
  Plan approved 11:02 with D0 (commit the free-face graph first: 6a90d60), D1 new cost type, D2 the fill takes the same
  object, D3 reach 10 mm / 5° [not decided]. Plan page https://claude.ai/artifact/HuSiaj7us18LY58Fq9Sm9P.
- **Built (5162e43, not pushed/merged):** `_match_along_normal(x, n̂, points, normals; reach, width, min_cos,
  partial_patch=0)` -> `(; matched, v)` in `src/optimization/node_surface_matching.jl` (the old body of
  `_corridor_visibility`, unchanged; `_IN_BETWEEN` moved there). `_corridor_visibility` is a wrapper adding u_obs.
  `NormalSearchCost(; reach, max_angle_deg, width=nothing)` (cost_functions.jl, exported): pairs = matched nodes,
  residual/Jacobian = the gated cost's (shared `_plane_residuals`). Width: a field frame's voxel size
  (`_observed_frame` keeps `width=grid.delta`), else `cost.width`, else ArgumentError. Sim normals normalised in
  the cost. `volume_update!(...; gate, match::NormalSearchCost)`: `cap` removed (reach > 0 checked by the type),
  the camera search reads `match.reach`/`match.max_angle_deg`, the corridor width is always `field.grid.delta`;
  `gate` only for the probe's patch test. `_visibility(gate, match, x, n̂, field, probe, partial_patch)`,
  `_visibility_at(..., reach, partial_patch)`, `_surface_curving(gate, match, ...)`. render_fill.jl `MATCH` const.
- **T1:** fill results bit-identical: 18 cases (angle/reach 5°/10, 30°/10, 30°/4 × edges × contact on/off) on the
  8 mm observed Tet10 cylinder with the dent field, old tree (git archive 6a90d60) vs new, max |Δu| = 0.
- **Tests:** node_surface_matching_test.jl (new, in runtests); cost_functions_test.jl "NormalSearchCost"
  (cylinder residuals within 0.01 mm of δ, Jacobian rows, FD gradient on the sphere, the rim case: the patch's
  nearest crossing is the top face, the normal search pairs the side); fit_model_3d_test.jl T5.
  `Pkg.test()` 98 609 pass, 9 fail: Aqua stale deps + the 4 known gated fit_model_3d assertions + the same 4 with
  NormalSearchCost. T5 fails as the gated cost does: η 84.3/82.5, β 6329/6244 (gated 87.7/85.5, 6596/6046;
  truth 100/100); kept pairs 2139 vs 2135 of 2448 (occluded 1403 vs 1399). So the pairing is not what breaks
  these fits; cause not traced.
- **Gotcha:** a nested @testset that assigns a name the enclosing testset uses (`obs`, `sim` in
  cost_functions_test.jl) overwrites it for later testsets (the outlier testset broke); use distinct names.
- **Open, for the owner:** R4 from the plan review (pre-existing): `_fit_model_GN` keeps the first iteration's
  frame count; a trial step that loses every pair of a frame -> BoundsError, a frame that gains pairs is
  under-normalised. docs/volume_fill.tex still says "the estimation cost is unchanged" (Remarks): out of date.

## 2026-12-07 (evening) — Fusion in the fill view (Claude Code)

- **Owner:** "for tomorrow's meeting I need the fusion results added to the visualization: the fused surface and the
  level sets in xy, xz profiles." Plan page https://claude.ai/artifact/PgQLEPgYeHzHDqQJuTgFKs; "ssd is mounted"
  taken as the go. Not committed.
- `experiments/occlusion_fill/field_series.jl`: `write_field_series(dir, recon; steps)` writes φ_s + count per step as
  `vtkFiles/phi_<i>.vti` + `phi.pvd` (mm, `_grid_centres`, time = n as fill.pvd); script form adds it to an old run
  (15 s for two series). render_fill.jl includes it and calls it after `write_series`.
- `fill_view.py`: `--fused` (φ_s = 0 contour, 35 % opaque, on the CAMERA's side of the cut: behind it the mesh hides
  it), `--profile xy|xz --at V --levels ...` (slice of φ_s, ±μ = 3.137 mm Cool to Warm, NaN grey; level lines, 0 thick
  black; mesh outline orange; crossings within ±0.5 mm green; --sphere ring). Overlays are lifted 0.3 mm towards the
  camera (coplanar with the slice they vanish). Gotchas: `ColorBy(d, None)` raises on slice outputs (use
  `ColorArrayName = ["POINTS", ""]`); a sliced sphere keeps its normals, so lines need Ambient 1 / Diffuse 0;
  **pvbatch takes a negative number on its command line (-35) as its own option: pass arguments via FILL_VIEW.**
- Check: φ_s from the .vti sampled at the crossings: |φ| = 0.0000 (steps 0/10/54/106, ~11 k each); crossings shifted
  0.5 mm in x: median 0.28-0.30 mm, so the check can fail and the field is in the right frame and units.
- Owner, same evening: xz showed nothing; wanted yz and the same y/z scale across images. Added `--profile yz` (x = --at,
  seen from +x, y right) and `--scale` (default 45 mm = half the image height); every profile is centred on the φ_s grid's
  centre, so all profiles share mm per pixel and position. xz screenshots moved to ~/to_delete.
- Output (SSD `stick_plain_20261204/report/fusion/`, `render_fusion.sh`): matched run A, steps 0, 10, 54, 106 × (3-D,
  yz at x = 90 through the sphere centres, xy); sheet `fusion_views_matched_A.{png,pdf}`, copied to the 2026_12_08 meeting folder. phi.pvd in all six series.
- Seen, not traced: φ_s = 0 has small closed loops on the side wall in the xy profiles (bumps off the mesh by ~1-2 mm),
  a negative sheet at the top rim reaching beyond the wall in xz (the known SAM-fringe thin sheets?), and two vertical
  dark bands in the 3-D fused surface at fixed y in every step.
- Owner, later: sheet without the fused surface, 3-D column moved to the right (columns yz, xy, mesh cut); video with a
  zero-level-set column. fill_view.py `--zero-only` (only φ_s = 0, mesh outline, sphere). SSD report scripts:
  `level_frames.py` (pvpython; 3 panels per step, xy z = CUT_Z, xz y = 0, yz x = 90, 700×350 at --scale 35, all one
  scale), `side_by_side.py` takes an optional 8th arg levels_dir (stacked third column). Video of curved/series_A in
  `report/side_by_side_fusion/` (old side_by_side_clip kept); copied to the meeting folder as
  fill_fusion_side_by_side.mp4. The report scripts need ParaView's Python (~/ParaView/bin/pvpython: h5py); system
  python3 has no h5py.
- Owner, 18:10: the sheet's mesh column must be the video's ParaView cut (clip_frames.py, curved run A); video with the
  cut on the right. Sheet now curved run A: yz, xy profiles (render_fusion.sh EDGES=curved, no 3-D render any more) +
  clip_frames' cut scaled by 0.764 to the profiles' mm per pixel; `fusion_views_curved_A.pdf` (the matched sheet moved to
  ~/to_delete). Video column order: cameras | zero level sets | cut.
- Owner: "make the scale text visible, this goes in a report pdf". Sheet now built by `report/fusion/make_sheet.py`
  (column headers, short step labels, ONE colour bar per column drawn under the sheet with matplotlib coolwarm =
  ParaView's Cool to Warm, text 72 px ≈ 8 pt at 16 cm). Panels rendered without bars/axes: fill_view.py `--no-bar`,
  `--no-axes` (`--bar-font N` also exists: ParaView bar with custom ticks, rounded %.0f labels repeated otherwise);
  clip_frames.py 7th arg bar_font (0 = no bar), its report cuts in `report/fusion/cuts_report/`.
- Sheet cropped (owner: too much white): each column to the union of its panels' content, rows to one 72 mm window (yz/cut z -2..70, xy y ±36); text = sheet width / 58 (~8 pt at 16 cm). 3126 × 3502 px.
- Owner: green crossings out of the report sheet, orange outline kept: fill_view.py --no-crossings (--no-outline exists, not used). Row 2's xy panel moved from z = 42 to 24.7 (owner): at 42 the plane cut the coarse mesh's chamfered top rim at a shallow angle (orange 1-3 mm inside φ_s = 0, zig-zag; inferred, not measured).
- Report sheet: fill outline bright green (0, 0.85, 0), 5 px (fill_view.py --outline-colour/--outline-width; default stays orange 3 px for the video).
- Sheet also written as two report figures (owner): fusion_views_curved_A_part1 (steps 0, 10) and _part2 (54, 106), each with headers and bars, same crops and text size as the whole; both in the meeting folder.
## 2026-12-01 — Volume fill for occlusions: the volume update in the owner's four steps (owner away during the build)

Spec `claud_docs/specs/2026-12-01-occlusion-fill-design.md` (approved), plan `claud_docs/plans/2026-12-01-occlusion-fill.md`.
Branch `occlusion-fill` (worktree `.worktrees/occlusion-fill`, off features/volume_update; not merged, not pushed).
- **API:** `volume_update!(mdl, field; gate, nodes=<IEN_free nodes>, probe=nothing, contact=false, cap=10.0,
  interior=:poisson, β_table=0.0) -> (; u, nodes, v)`, `src/optimization/volume_fill.jl`. The old
  `volume_update!(mdl, nodes, normals, d)` is unchanged. `probe = (; points, normals, pose)` (probe frame, mm; pose
  probe → world, NaN = untracked → probe ignored).
- **Pieces:** `_patch_matches` (cost_functions.jl; `_gated_pairs` now its matched pairs, results identical: the four
  fit_model φ_s failures give the same numbers before and after) → `_grow!` → `_visibility` (v 1 / 0.5 / 0, targets
  onto the plane through the match); `_surface_neighbours` (candidates sharing a volume element) → `_diffuse` (one
  sparse solve, 3 RHS; isolated in-between groups held + warning) → `_fill` (push-out ≤ 5 rounds, `_inside_probe` =
  behind the closest sample's tangent plane); `_laplace_extend` (volume_update.jl, scalar P1/P2 Laplacian, Cholesky
  per component pattern).
- **Decisions in the build:** growth takes the Euclidean-nearest crossing and compares its L∞ (cube) / Euclidean
  (ball) distance with the cap. The L∞-nearest crossing was tried in the plan and rejected: on a curved surface it
  sits off to the side (~10° on the r 31 test cylinder) and fails the 5° gate. Inside test needs a 1e-9 mm
  tolerance: a node pushed exactly onto the plane came back "inside" by round-off (push ~1e-15 mm) and used up all
  5 rounds.
- **Numbers:** r 25 → 31 Hex27 cylinder (27 elements): Poisson and elastic give the same surface, min mean ratio 0.575
  vs 0.579, the same volume (+52 %: the boundary sets it). Observed Tet2 cylinder, 6.667 mm (2662 nodes, 1037
  candidates), field 0.5 mm wider, top 1 mm lower, probe 2 mm in, contact on: 66 ms warm with Poisson, of it
  zero_crossings of the 141×141×99 field 45 ms, diffusion + push-out 15, Laplace 18, normals 11 (the elastic
  timing there included building its cached system on a fresh mesh, not comparable). First call ~9 s (compile).
  Speed-up left open: a `PerceptionStep` already carries the crossings (`points`, `normals`); using them would save
  the 45 ms.
- **Tests:** `test/volume_fill_test.jl` (47, in runtests.jl); `Pkg.test()` 98 294 pass + the 5 known failures (before the
  review fixes, which added 3 fill checks). Level-1 review (Claude agent; opencode had no model): PASS, 3 minor, all fixed.
- **Worktree setup:** copy the main checkout's `Manifest.toml` into a new worktree (untracked), or precompile fails
  ("Package Parameters is required but does not seem to be installed").

## 2026-12-01 (later) — Volume fill revised after the owner's review of the illustration

The owner reviewed the step-by-step illustration (artifact "Occlusion fill", claude.ai) and changed step 1 and the
indentor; spec amended (status note at its top, §2, §3, parameters, risks). Built on `occlusion-fill`.
- **Camera matching along the normal** (`_corridor_visibility`): the owner's objection to the closest gated point
  in a patch: on a vertical wall a nearby parallel surface off to the side can be closest and agree in normal
  without being the match. Search x ± t n̂, |t| ≤ `cap` (10 mm), lateral ≤ the voxel size; the nearest same-facing
  crossing (n̂·n_c > 0, NaN skipped) decides: gate → v = 1 onto its plane, gate fails → 0.5. The owner rejected a
  band-width parameter L. One `inrange` ball (radius max(hypot(cap, Δ), √3·partial/2)) serves the corridor and the
  partial patch.
- **Partial patch** (owner's idea): no corridor crossing but any crossing (any normal) in a 10 mm cube → 0.5, so a
  hidden region's rim steps measured → in between → prediction. Replaces `_grow!` (removed) and the dropped idea
  "v = 0 next to v = 1 → in between". `_patch_matches` lost its `nearest` output (only `_grow!` used it).
- **Indentor only in contact**, push-out included (owner: with the flag off the FE mesh decides; the spec's "push-out,
  always" is reversed). In contact: unmatched nodes inside the probe → v = 1 onto it (owner: "nodes inside the
  indentor still considered as seen"); the rest the old 5 mm patch test against the probe. **Open:** how the probe's
  contact surface is decided (options: corridor to the probe with reach 2.5 or 10 mm, measured contact line, overlap
  only); owner: "Let's leave as is and see how things test out".
- `volume_update!`: new keyword `partial_patch=10.0` (0 = off); `cap` is now the reach along the normal and must be
  > 0 (0 used to switch growth off).
- **Tests:** `test/volume_fill_test.jl` 72 (corridor unit tests on synthetic points: off-line ledge, width, both
  directions, reach, far side, NaN normal, gate fail, cube corner; on the mesh: same v = 1 set as
  `volume_correspondences` with u within 0.02 mm (neighbouring crossing), hidden band, hand band 1 → 0.5 → 0, reach,
  probe inside rule, cameras lead inside the probe, contact off leaves the prediction inside the probe).
- **Numbers** (same observed Tet2 case as the first build: 2662 nodes, 1037 candidates, field 0.5 mm wider, top 1 mm
  lower, probe 2 mm in, contact on; quiet machine): 781 v = 1, 256 in between, 0 v = 0; min mean ratio 0.377.
  Poisson 120 ms warm (was 66 ms): visibility 80 ms, of it zero_crossings 29, so the corridor search ~51 ms
  (~1200–1900 crossings per node in the 10 mm ball at Δ 0.5); diffusion + push-out 12, Laplace 16, normals 11.
  Cheaper search if needed (not built): query a small ball first (a corridor crossing with |t| ≤ r_small found
  there is the nearest), the big ball only for nodes without one.
- **Tests after the review:** 73 fill checks; `Pkg.test()` 98 323 pass + the 5 known failures. Level-1 review (Claude
  agent; opencode could not reach its models from the sandbox): PASS, 3 minor (untested √3 term of the search
  radius → test added; test lines > 110 → wrapped; keep `test/cylinder/` mesh cache out of commits). Code commit
  6f5b526 on `occlusion-fill`, not pushed.
- **Interior: quasi-elastic by default** (owner, same day: "we did not work out the math of it. This is a later step
  now test with elastic"). `interior=:elastic` is the default (950ed3d); `:poisson` (`_laplace_extend`) stays as an
  option, `[not decided]`; the Poisson-against-elastic comparison is out of the first experiment. Both give the same
  surface (every candidate is prescribed); they differ only inside. Fill tests 75 (2 pin the default).

## 2026-12-02 — The fill on the indentor render stops at step 3: P2 corner-node normals are arbitrary on flat faces

- **Driver:** `experiments/occlusion_fill/render_fill.jl` (29e810c on `occlusion-fill`, not pushed). Reads a
  reconstruction h5 from smearPerception, builds the step-0 mesh (`mesh_from_field`, 3330 nodes, Tet2, 12 s), then
  `volume_update!` at every step on the carried mesh. No prediction (owner: "Prediction is done later"). Run A uses
  perception's contact flag, run B forces it off. Per step and per v group (1 / 0.5 / 0): node count, how far they
  moved, distance of seen nodes to their crossing, nodes inside the indentor, worst element, time; CSV, plots and
  cross-sections at frames 3, 12, 19, 40, 54, 108. Stops at the first inverted element.
- **Both runs stop at step 3**, 2 mm before contact, so the flag plays no part. Node 621, a corner node on the top,
  jumps 8.5 mm outward and down and inverts 4 elements. It had not moved at steps 1 and 2; its normal turned from up
  to 109° off after step 1 moved its neighbours by at most 0.8 mm. With the wrong normal the corridor search passed
  over the top (its crossings face up, 115° off) and took a wall crossing 8.5 mm away whose normal agreed.
- **Cause:** `_boundary_normals` (`smearOptimize.jl:37`, shared with the estimation cost) takes a node's normal
  from ∂V/∂x. For a P2 surface that derivative vanishes at corner nodes on a flat face: the corner's quadratic shape
  function integrates to zero over a flat triangle; only the mid-nodes carry it. Measured on the top: 5·10⁻⁸ at the
  38 corners against 10 at mid-nodes right after meshing (the direction still comes out up by chance); after step 1
  under 0.01, and 37 of 38 corner normals are > 25° off vertical. Mid-node normals stay right. The estimation cost
  has the same weak corners (unused there at present).
- **Proposed fix, awaits the owner:** normals from the boundary faces (area-weighted face normals) in the shared
  function. Tests proposed: (1) flat-topped P2 mesh with mid-nodes moved 0.05 mm, every top normal within 5° of up
  (fails today, 37 of 38 corners); (2) cylinder, corner and mid-node normals vs the analytic outward normal on side
  and top; (3) the fill on a field equal to the mesh's own surface, after such a perturbation, moves no node more
  than one voxel. Then runs A and B again.
- **For later:** with the 5° gate, 45–58 % of the surface nodes come out in between (v = 0.5) in steps 1–3 though the
  cameras see this rigid dough almost everywhere (none unseen). Gate tuning (owner: by trial and error), after the
  normals are fixed.
- **Masks:** the box-prompt reconstruction (smearPerception `sam-box`) loses cameras over the whole bag; SAM 3's text
  prompt fixes it there (smearPerception memory.md 2026-12-02). `recon_first5_box.h5` steps 0–4 are bit-identical to
  `recon_box.h5`, so A and B were not rerun on it. Depth correction off (a render).
- **Correction:** dough minus indentor is NOT a ground truth for indentor runs (owner). The `indentor-gt` branch and
  the 2026-12-01 entries call it one; read "the overlap's contact flag and dough − indentor surface" as a reference
  for behaviour only.

## 2026-12-02 (later) — Normals from the boundary faces; runs A and B on SAM 3's masks go through; two findings

- **Normals (owner's method, approved; 3a8706a on `occlusion-fill`, not pushed):** `src/optimization/node_normals.jl`,
  its own file as part of the node-to-surface matching (owner: "getting normals should be its own function";
  "this is a part of the node to surface matching step"). `_element_faces(shape, order)` (Tet: corners + P2 edge
  nodes in `_basis_tet`'s order; Hex: nodes on the face's plane via `_HEX_LOCAL_NODES`); `_boundary_faces(mesh)`
  (faces only one element has, keyed by sorted corners; ArgumentError when `size(IEN, 1)` does not fit the label:
  the structured generators label hexes `:Tet`); `_node_normals(X, IEN, faces, nodes)` (each face's corner cross
  product, triangle (c2−c1)×(c3−c1), quad the diagonals; unit; oriented away from its element's centre; summed per
  node and normalised; ArgumentError for a node on no face); `_boundary_normals(mesh, X, nodes)` composes them.
  `_side_normals` (Stokes 3D cost) builds the faces once per `_simulate_contours`. The ∂V/∂x version is gone.
- **Equal weights, not area:** area weighting gave 5.15° on the coarse 12-element structured cylinder (unequal 36.8° /
  26.6° spans; failed 4 old tests at the 5° gate); equal or angle weighting 2.58°.
- **Tests** `test/node_normals_test.jl` (in runtests.jl before volume_fill_test.jl): four cylinders r 25 h 40 (Gmsh Tet
  P1/P2 elem_size 10, structured Hex P1/P2 ne = 8; ne = 4 left only 2 nodes off the rims), boundary moved ≤ 0.05 mm,
  nodes more than one element from a rim within 5° (worst Tet P1 0.95°, Tet P2 2.36°, Hex P1 0.71°, Hex P2 0.97°;
  old code: Tet P2 179.6°); mirrored Tet P2 (old: 80.7°); the fill on its own surface moves < Δ (0.051 mm). Test 3
  also passes on the old code (no jump at 0.05–0.8 mm in one synthetic step): a guard only. Pkg.test 98 331 pass +
  the 5 known failures. Level 1: opencode exit 3 (Spike 401), code-task-reviewer: node-count check, message, line
  wraps. Four more tests proposed (face counts of one Tet10/Hex27; two glued tets; the two errors; mirrored Hex P2).
- **render_fill.jl crash after run A:** `sort(collect(dict))` on `Int => NamedTuple` pairs: Base's `isless(::Pair,
  ::Pair)` uses `ifelse`, so it compares the values too, and matrices have no `isless`. b944865: `by=first`.
- **Runs A and B on `recon_text.h5`** (smearPerception SAM 3 text prompt "orange play dough", depth correction off: a
  render). Output `SMEAR-DataFiles/output/occlusion_fill/carreau5_rigid_top_py_my/fill_text2/` (`fill_text/` = the
  crashed first try). Step-0 mesh 3322 nodes, 1905 Tet2, 9.5 s. Both 121 of 121 steps, 0 inverted; worst mean ratio
  0.273 → 0.250 (A, step 116) / 0.263 (B, step 90); contact 42 steps (6–19, 48–61, 102–115); A 1–49 nodes on the
  indentor, nodes inside it only at step 101 (3; force ~0, below 0.1 N); B up to 54 inside at 44 steps (18 of the 54
  unseen at step 12); seen nodes p95 0.015–0.030 mm off the measured surface (by construction); 52 / 49 ms per step
  median (~6 s a run + ~6 s compile); in between ~45 % (39–50 %).
- **Finding: after a press A and B no longer agree** (steps without contact; the dough is rigid, both see the same):
  surface nodes > 0.5 mm apart 34–40 after press 1, 67–76 after press 2, 111 at the end (49 > 1 mm; max 1.57 → 1.13,
  3.11 → 2.11, 2.67 mm). After press 1 a pure slide along the surface (median 0.78, max 1.13 mm; normal part 0.00).
  After press 3 half keep ≥ 0.3 mm along the normal; median offset from the measured surface 0.29 (A) vs 0.04 mm (B),
  but p95 1.92 vs 3.05 mm: B leaves far nodes among them too, so the gap is not A's alone. Mechanism: a seen node is
  moved onto its match's plane, which corrects only the normal part (measured); in-between nodes take their
  neighbours' mean move, ~0 once those are back (inferred).
- **Finding: the result depends on the mesh.** The same field meshed in a scratch folder (identical surface.msh and
  .geo) gave 3415 nodes, 1940 Tet2, worst mean ratio 0.132 (vs 0.273; four-corner surface tets 38 vs 43). Both runs
  then invert element 1766 at step 29 (no contact): a sliver with all four corners on the wall, worst at steps 27–29
  (0.09, 0.074, −0.083), very likely the 0.132 one at step 0. The folding move: mid-node 1383, 0.17 mm inward along its
  normal. Nothing in the fill guards against it.
- In-between nodes sit p95 1.7–1.9 mm off the measured surface in both runs from step 1 (78 > 1 mm at step 1, 45 of
  them within 3 mm of a rim, some in the top rim's bevel): the step-0 mesh and the 5° gate, not the fill over time.
- Level 1 research check (research-fact-checker; opencode exit 3): 13 problems, all wording or selective figures, no
  wrong number; fixed on the page. Its suggested check went into ~/.claude/review/research-checks.md.
- Throwaway diagnostics in the session scratchpad `occlusion_fill/` (residual_offset.jl, step29.jl, slivers.jl,
  dent_residue.jl, dent_split.jl); `fill_text2/residual_offset.csv` on the SSD.
- **Awaiting the owner** (plan page https://claude.ai/artifact/J6s8dh5dk2LzM6gto3invm, v4): (1) slivers: halve and undo
  inverting moves in the fill as `_conform_to_observations!` does (recommended), or a better step-0 mesh; (2) a normal
  gate sweep 5/10/15/20° on A and B (recommended), or leave it; the four normals tests; the two sam-box tests; an
  OPEN/CLOSE on SAM 3's mask; next: render the indentor run with the rig's ZED cameras.
- **`conform=true` fails on this field (2026-12-02, owner asked whether the conforming mesher was used):** it was not
  (render_fill.jl passes none of conform / feature_angle / uniform_size / lattice). Tried on `recon_text.h5` step 0
  (elem 6.667, scratch folder): the free surface splits into 7 patches; Gmsh warns "Poor input mesh quality (min gamma
  = 8.7e-06)" for the parametrization, surface 5 ends with 1 506 350 invalid elements (2D meshing 323 s), and the 3D
  step started on 1 665 265 nodes with 11 of 15 GB in use: stopped by hand. Cause not looked into (inferred:
  degenerate marching-cubes triangles in a sharp-edge patch; Carreau/5 meshed with conform at Δ 0.5). Conform moves
  boundary nodes only, so it would not remove four-corner slivers anyway.

## 2026-12-02 (evening) — research: conform by default, and the folding elements (owner asked for proposals)

Owner: "I would like it to conform by default and the sliver problem solved. Do a research on this and make
proposals." Scratch experiments only (session scratchpad `occlusion_fill/`: fold_kind, straight_edges, thin_sheet,
mesh_exp, sliver_origin, brim_slice, stl_field.py); no project code changed. Plan page v7:
https://claude.ai/artifact/J6s8dh5dk2LzM6gto3invm. Depth correction off (a render).
- **Folds come from P2 mid-nodes moved on their own, not from slivers.** Four folds classified (brim cut by a crude
  cylinder test cut at every step): every folding element had all 4 corners on the surface and 2 faces on it (an edge
  cap); in each a mid-node made the largest move (0.16–2.06 mm); three of the four were not slivers at step 0 (0.28,
  0.43, 0.70; one 0.057). `volume_update!` matches every free-surface node, mid-nodes included, so it bends edges the
  mesher made straight (`Mesh.SecondOrderLinear = 1`).
- **Straight edges stop them** (scratch copy of the fill: only corners matched and filled, surface mid-nodes at their
  edge midpoints via `_TET_EDGES`, elastic solve as now): folds stopped on 4 of 5 meshes that fold today; the 3415-node
  mesh (worst 0.132 at step 0) still folds in run A at step 50. A quality-floor guard (after the solve, an element
  below 0.1 that the step made worse halves its surface corners' moves, up to 4×, then holds them) carries it through
  (worst 0.095, 280 halved, 44 held). Fit cost of straight edges: free nodes to crossings median 0.44–0.45 → 0.46–0.48 mm,
  p95 within 0.07 mm at frames 3–121. Slightly faster (fewer searches). Tet10 straight-edge validity = the corner Tet4's
  (affine map; standard, checked numerically by the research agent, not proved here).
- **Conform fails in Gmsh because of thin sheets in the field.** SAM 3's mask fringe leaves sheets 1–2 voxels thick at
  z 41–43 mm out to the grid's x edges, and a one-voxel skin 1–2 mm off the wall (z 15–41). They give 6 of 7 sharp-edge
  patches handles (χ −4…−8, 2–3 loops); Gmsh's surface meshing of those is unstable. They are also what made Gmsh's mesh
  folder dependent: with them removed the same mesh came out in three folders (render 2809 conform / 3118 plain nodes,
  STL 4667 / 5650), 0.4–1.4 s.
- **Thin-sheet filter (shape-general):** opening of the closed field's inside mask with a 3×3×3 cube
  (ImageMorphology `opening`, `strel_box`), then give back removed voxels that touch the kept body
  (`mask .& dilate(opened, box)`), then the largest piece. Render step 0: 1718 voxels removed (1568 beyond r 27.5),
  all patches discs. Removes 0 voxels from an axis box, a box turned 45°, a box tilted 20°, a cylinder, the dough STL.
  Dropped: the 6-neighbour (diamond) opening bevels edges 1–2 mm; the opening without give-back cuts 0.62 mm off a
  turned box's edges and 961 voxels off the dough's own surface.
- **Netgen is not in the system Gmsh:** `/usr/bin/gmsh` 4.12.1 errors "Netgen optimizer is not compiled in this
  version of Gmsh" and writes no mesh with `Mesh.OptimizeNetgen = 1` (the research agent's Netgen numbers came from
  pip gmsh 4.15.1).
- The 0.057 sliver (conform, brim-cut field, folder two) came from Gmsh itself (0.057 before and after the conform
  step). A conform step with corners only + the floor gained nothing (step-0 worst 0.263 vs 0.321 today): it stays.
- Conform helps the fill's fit: p95 1.32–1.55 mm vs 1.66–2.15 mm with one patch, same medians. On the filtered plain
  mesh today's fill still folds at step 94 (A and B); straight edges carry it (worst 0.068), the guard at 0.10.
- Dough STL (`smearPerception/tools/test_objects/stl/dough_24112026.stl`) as a field: open3d signed distance on a 1 mm
  grid (`stl_field.py`, scratch); after remove_duplicated_vertices it is watertight; meshes in 1.3–1.4 s, worst 0.386–0.407.
- **Footgun:** `mesh_from_field` deletes `observed.msh` in `out_dir` before meshing. Passing the run's data folder
  rebuilt (overwrote) `fill_text2/mesh/`; restored byte-identical from the scratch backup, the overwritten files moved
  to `~/to_delete/.../fill_text2/mesh_brimcut_rebuild/`. Never pass a folder whose mesh you need.
- **Proposed, awaiting the owner:** P1 straight edges in the fill; P2 floor guard (`quality_floor = 0.1`, [not
  decided]) + a warning when Gmsh hands over an element below it; P3 the thin-sheet filter in `_close_field` (width 3
  voxels, [not decided]); P4 `conform = true` by default (with P3); P5 a Gmsh time limit (coreutils `timeout`, 120 s
  [not decided]) next to the prlimit cap; six tests; then runs A/B into `fill_conform/` and the owner's STL test (field
  held still 20 steps; a sphere pressed 5 mm into the top over 10 steps and out).
- **Corrections after the Level 1 fact check (research-fact-checker; opencode exit 3, Spike 401; 14 wording points, every
  table number matched its log; plan page v8):** invalid elements on the same surface.msh and settings were 28 / 142
  (one folder, two environments), 13 238 (another folder), 1 506 350 (the hung run), not "2 to 1.5 M"; "11 of 15 GB" was
  the machine, seen, not logged (the Gmsh prlimit cap inside an 8 GB systemd scope is 4 GiB); the hang is one folder's
  outcome; "961 voxels" = 2530 removed by the plain opening minus 1569 beyond r 27.5 (thin_sheet logs); conform vs one
  patch p95 over the same seven frames is 1.07–1.55 vs 1.66–2.15 mm; the Tet10 straight-edge property was checked
  numerically by the research agent only. The filter was tested after `_close_field`, so P3 puts it at its end.
- **Owner asked whether cause 2 can be filtered at the SAM mask instead (P3′ on the page, not tested):** against the
  render's true masks (`sam3_text_sweep.csv`, 488 camera-steps) SAM 3 adds a median of 300–490 px outside the dough per
  camera and misses 690–890 px of 75–87 k, so it is no wide band; the sheets plausibly come from the silhouette pixels'
  depth (fusion takes every masked pixel's depth as surface, `view_distances`) along near-level rays from the low
  cameras (inferred). Options: erode the mask 1–2 px, or a depth-edge (flying-pixel) filter in mm; proposed test: fuse
  step 0 with each and count what the 3D filter still removes. OPEN/CLOSE cannot remove a thin edge band.

- 2026-12-02 (night), owner chose P1 (straight surface edges in the fill) and a 1–2 px SAM mask erosion; build plan on
  the plan page v9, awaiting go. Owner asked whether P1 loses the P2 advantage. Answer: the quadratic field inside
  elements stays (shape functions unchanged; Stokes is Taylor–Hood, `models.jl`); the curved surface goes. Measured on
  the conform step-0 meshes (`mesh_volume`, scratch `vol_chords.jl`): straight − curved = −1.03 % volume on the dough
  STL (curved +0.20 %, straight −0.83 %, Gmsh plain −1.05 % against open3d's 166 779 mm³), −0.18 % on the render.
  Gmsh's own Tet10 is straight (`SecondOrderLinear = 1`). Possible later step P1b [not decided]: after the fill, seen
  surface mid-nodes to the observed surface with `_curve_boundary!`'s flip check (exists for step 0).

- 2026-12-02 (night, later), owner chose S1 for the fill (after P1, a whole-surface fit with an identity map to the
  volume mesh): seen surface nodes on springs (weight α·deg toward their crossing) instead of pins in `_diffuse`'s
  Laplacian over nodes that share an element; the volume solve unchanged. Scratch experiment (`fill_variants.jl`,
  `s1_fill.jl`, `s1_trace.jl`; control α = ∞ reproduced today's mesh to 0.0 mm on every mesh and run). S1 keeps the
  volume and fit (STL still 20 steps: −0.16 % / +0.03 % as today, P1 −1.02 / −0.99 %; render gap median ≤ 0.03 mm,
  P1 0.06–0.12) but does NOT stop folds alone: 3118-node plain mesh folds at step 94 for α ≥ 1 (a seen mid-node's
  crossing asks 1.07 mm while its corners move ≤ 0.16; α = 1 passes 0.58), α = 0.3 at 113 (A) / through (B) but −0.84 %
  volume on the conform mesh in run A; the 3415-node mesh folds element 1766, a Gmsh sliver (quality 0.13 at step 0,
  4 corners on the surface), at step 29–32 for every α. P1 passes 3118 A/B and 3415 B, folds 3415 A at 50. Conform
  (2809) and run (3322) meshes pass every variant. Proposed (plan page v13): S1 α = 1 + a per-element guard (that
  element's surface mid-nodes to midpoints, then halve its corners' moves) + P3/conform; awaiting the owner.

- 2026-12-02 (night, latest), owner asked whether the 3118 fold comes from the matching step. Traced (scratch
  `fold_explain.jl`, element 1541, run B, step 94): yes. Mid-node 1345's own corridor match: at steps 90–93 its
  crossings sit ~1 mm out (14–16° off at 93, gate fails, in between); at 94 the voxels around them are NaN and the
  crossings left at the rim pass the 5° gate (2–4°) for that one step → seen, 1.07 mm; in between again from 95. Its
  edge (4.92 mm) then leaves corner 549 40.5° off the chord (atan 4δ/L) and the element inverts along edge 549–552,
  where its two surface faces meet (det J at 549 −141). Not a slow decay (`hinge_trace.jl`): det J along that edge held
  at ~63–64 to step 83; at step 84 two of its nodes (corner 552, mid 1195) were matched 0.91/0.74 mm inward in one
  step, which already inverted it at the nodes (det J −46.2, missed by the quadrature check) and left the faces at
  178–179° (det J 1.6–3.9) from 85. The step-94 offset alone also folds the step-0 element (det J −89), so either jump
  folds it on its own. S1 α = 1 / 0.3 does not prevent the step-84 event (α = 1: −7.7 at 85, −1.0 at 86; 4.2 / 1.9 at
  93): springs on each step's move have no memory and do not see orientation (a mirrored thin element keeps its edge
  lengths); only a det J barrier or a guard does. Counterfactual: the same step with 1345 kept in between leaves it
  valid (min det J at its nodes 2.0). Putting
  only 1345 back on its chord after the fill is not enough (corner 552 stays −8.6: the diffusion carried part of the
  jump to its neighbour 1195). The rendered wall is rigid; why the field there is 1 mm out and then NaN is not traced.
- **The runs' fold check misses corner folds** (`mesh_quality` samples quadrature points; see Known gotchas). Re-check
  with det J at the 10 nodes as well (scratch: `mesh_quality` with Tet10 gradients at the nodes, `NODE_G` in
  `fill_variants.jl`; `s1_fill_nodes.log`; quadrature results reproduce `s1_fill.log`): today's fill folds at a node in
  6 of 8 render runs, 4 from step 1 (3118: element 900 inside out at a corner from step 1 to 93, quadrature quality
  0.126); the run's own 3322 mesh in run A at step 51 for one step (elements 718, 1882 at corner 587, valid at 52), so
  the earlier "runs A/B through 121 steps, 0 inverted" holds only at the quadrature points. STL still field: none.
  S1 delays node folds (3415: step 1/3/7/15–16 for α 10/3/1/0.3) and removes the conform mesh's at α ≤ 3, not the
  3322 mesh's; P1 removes all but 3415 A (50) and 3118 A (1541 at 106, its interior mid-node). No variant passes every
  run; on the conform mesh S1 α ≤ 3 and P1 have none. Any guard must check det J at the nodes (or the exact Bézier
  bound, Johnen et al. 2013). Plan page v18, sections "how a fold happens" and "why springs do not stop it"; fact-checked
  (research-fact-checker; opencode 401), fixes applied.

## 2026-12-02 (night) — The per-element guard tested in scratch; a viewer for the FE mesh (ParaView found)

Owner: "I think guard makes sense." Tested in scratch only (session scratch `occlusion_fill/`: `fill_variants.jl`
`guarded_interior!`, `s1_fill.jl` with `FILL_VARIANTS` and `GUARD_FLOOR`; log `guard_fill.log`). Nothing built.
- **The guard:** after the fill and the interior solve, an element is bad when it is inside out at any of the 14
  points of `_tet2_jacobian_gradients()` (corners, edge midpoints, quadrature points) or when its quadrature quality
  (mean ratio) is below the floor 0.1 [not decided] and below its value before the step. Bad elements first get
  their surface mid-nodes onto the midpoint of their edge's corners (proposed positions); still bad: the proposed
  moves of their surface nodes are halved (s/2 down to 1/16, then 0 = undone), the interior solved again each round,
  at most 8 rounds. Reuses the sample points and the halve-then-undo rule of `_conform_to_observations!`.
- **Gotcha found:** in the first version an undo put the corners back but left straightened mid-nodes straight.
  Element 1541 (3118, run A, today's fill, step 114) stayed inside out at corner 552 with all its surface nodes
  undone (det J −8.32; `guard_quick.log`, `guard_watch.log`): it needs its curved edges. Now s scales each node's
  whole proposed move, straightening included, so an undone element's surface nodes are exactly back (its interior
  mid-node is re-solved); the same run then has no node fold, nothing left bad (`guard_quick2.log`, `guard_fill.log`).
- **Results** (first fold step, quadrature / 10-node check, both at every step; runs A and B, 121 steps; STL still,
  20): with the guard (today's fill, S1 α = 1 and 3 alike) no fold of either kind on the 3118, 2809 (conform) and
  3322 meshes in both runs and on the STL; without it 3118 folds 94 / 1, 2809 A ✓ / 59, 3322 A ✓ / 51. The guard
  acted in 2–17 steps there (straightening only except 3118 A: up to 5 rounds, 9–36 moves undone), never on the STL,
  2809 B, 3322 B. **3415 (Gmsh sliver mesh), run A: not resolved** — 64–108 steps, all 8 rounds used in some steps,
  205–477 moves undone, first inside out at a node at step 53–54 (elements 1515; 685, 1254), 19 / 26 / 136
  element-steps still bad by the guard's test (α 3 / ∞ / 1). A node is undone after 5 rounds, so the round cap may
  not be the cause. Run B on 3415: clean, straightening in 98–109 steps, worst held at the floor.
- **Cost:** where both ran 121 steps (2809 A, 3322 A) gap p95 (0.685 / 1.61 / 1.574 mm) and volume (within
  0.03 %) match at step 121, node positions don't (single coordinates up to 0.6–1.1 mm apart). 3415 has no unguarded
  run past step 29; with the guard run A ends at gap p95 1.68 / 2.26 / 2.10 mm (today / α 1 / α 3) against run B
  1.77–1.78, cause (undone moves or contact) not separated. Time: +20 to +55 % per step in all 12 pairs with the same
  run without the guard, also where it never acted (the check costs, inferred); single runs, a repeat of 3118 A with
  the guard took 257 against 82 ms/step (3×).
- **Next, proposed (plan page v20, "#guard"):** trace 1515 on 3415 A (why the rounds don't fix it), then a build plan
  S1 + guard (α, floor [not decided]) + conform at step 0, replacing P1. Awaiting the owner.
- **Viewer:** owner asked to see the FE mesh deform through the update, from any angle and cut in half (suggested
  Open3D), then: "paraview is installed in the laptop". Two installs: `/opt/ParaView` 5.13.2 (bin: paraview,
  pvbatch, pvpython) and `~/ParaView` 6.2.0, neither on PATH; the GUI has `--script`; inside Claude's sandbox the GUI
  cannot start (no display), pvbatch works. Crinkle clip keeps every cell with at least one node on the kept side, not
  by its centre (5.13.2, one P2 tet, scratch `crinkle_test.py`; the fact-checker found it on a linear tet). `write_scene` (io.jl) writes curved P2 cells (VTK Lagrange tet, same node order)
  as a PVD series but only one point field `p` and fixed file names (`timestep_i`, `displacement.pvd`). Proposed
  (v20): extend `write_scene` with per-step point/cell fields and a series name, `write_point_series` for the
  crossings, a series per run from `render_fill.jl` (v, moves, quality at quadrature points and nodes, guard action,
  `folds_<run>.csv`), a pvpython setup script (`fill_view.py`: Crinkle clip, colour, Nonlinear Subdivision ≥ 2);
  5 tests (ReadVTK.jl as a test-only dependency). Size estimate ~54 MB per run before compression (float64, 3118
  nodes, 1766 elements, 121 steps). Open3D (`view_fe_mesh.py` + HDF5, ~13 MB) kept as option A. Awaiting the go.
- **Level 1 fact check** (research-fact-checker; opencode exit 3, Spike 401): 12 findings, all verified and fixed on
  page v21 (Crinkle rule, the second install, the 3415 A-vs-B comparison is not a guard cost, the fix's log predated
  the code, time repeats 3× not 2×, "conform needed it least" unsupported, rounds/halving [not decided], first-fold
  wording, α list, the mock's step, size bases).
- **Owner, 2026-12-02 (late): S1 removed.** "if the springs does not help the elements not invert I suggest removing
  it. But keep the surface mesh as is. It's just a connectivity matrix for the surface." The fill stays today's: a seen
  node is prescribed onto its crossing, an in-between node takes the mean of its surface neighbours
  (`_surface_neighbours`: surface nodes sharing an element, unchanged); no spring weight α, no separate surface mesh.
  The guard runs after the interior solve. Basis: without the guard S1 folds at the same quadrature step as today for
  α ≥ 1; with it, today's fill and S1 (α 1, 3) are equally fold-free on 3118/2809/3322 (3415 A: 26 vs 136 / 19
  element-steps left bad). S1 existed only in scratch (`update_s1!`), so nothing on a branch changes. Proposed build
  plan now: today's fill + guard + conform at step 0, replacing P1 (after tracing element 1515 on 3415 A). Plan page
  v22, restructured on the owner's request ("update the artifacts ... it is a mess now"): status and decisions on top,
  older sections as a closed record.

## 2026-12-02 (night, later) — Owner's decisions on the guard build; element 1515 traced; fill + guard timing

- **Owner:** "1. Paraview is good enough. 2. Replace 01 [read as: replace P1], 3. Sounds good. Keep in mind things
  should be faster than realtime." So: ParaView viewer (option B); the build replaces P1 with the guard; guard settings
  as tested (floor 0.1, ≤ 8 rounds, halve 4× then undo). Real time taken as the reconstruction's step, dt = 0.1 s
  (`recon_text.h5` attribute `dt_ns`, 10 Hz) [not decided; asked on plan page v23].
- **Trace of 1515** (3415-node Gmsh mesh `residual/mesh`, run A, today's fill + guard; scratch `guard_watch.jl`,
  `trace_1515.log`, `sliver_check.jl`): 1515 is not a sliver (q0 0.80). Its neighbour 1766 is the mesh's only sliver
  (q0 0.132, next worst 0.352), all four corners and 9 of 10 nodes on the surface; they share node 594. 1766 is bad at
  43 of steps 1–48 (not 30, 31, 40–42): straightening alone fixes it there; from step 49 (second press, contact 48–61) the
  guard undoes all 9 of its surface nodes every step. 594 lags the dent; 1515 starts each step flatter (q 0.80 → 0.50
  before steps 49–53; det J at corner 551 after the guard 219, 152, 89, 9.1); step 53 halving 594 inverts it at 551
  (−10.1), undoing all six of its surface nodes leaves −7.6 (its interior nodes are solved from the moves around it);
  step 54 −19.6. Cause [inferred from s and det J; the log has no positions]: a low-quality element lying in the surface that cannot
  follow the surface's moves; holding it pins the surface. Elements with four corners on the free surface are common
  (38–136 per mesh on all four meshes, `sliver_check.log`); 1766's quality sets it apart (0.132 vs worst 0.25–0.32 on
  the others). Run A's other unresolved steps (26 element-steps at 23 steps, 53–121) are not traced. Floor 0 or
  0.05 instead of 0.1 is not better on 3415 A (first node fold 54 vs 53, worst 0.035 vs 0.099; unresolved counts not
  comparable since "bad" changes with the floor); 3118, 2809, 3322
  unchanged (`guard_floor0.0.log`, `guard_floor0.05.log`). Fix ideas for later (not in the build): step-0 quality check
  with a threshold above the floor (1766 is above 0.1; e.g. 0.2 [not decided]); or undone nodes follow their
  element's mean move.
- **Timing, fill + guard as tested** (scratch `guard_timing.jl`, `guard_speed.jl`; quiet laptop, -O3, 1 Julia thread,
  BLAS 8; 121 steps after a warm-up on a copy): median 73/71 (3322 A/B), 61/58 (2809), 69/66 (3118), 130/125 ms
  (3415); steps > 100 ms 8/2, 5/1, 18/6, 108/109 of 121. Median step 3322 B: interior 37 (assembly ~7, Pardiso
  factorization ~17, one refined solve ~5.5; `interior_bench*.log`), check 12 (three `mesh_quality` passes; it
  allocates), corridor 12, normals 3, crossings 3, fill 1. A guard round = another full interior solve + check (~50
  ms). First step 183–283 ms (first factorization of the run's mesh); other ~200 ms spikes [inferred GC].
- **Prototypes, same final mesh to ≤ 2.8e-14 mm:** fused allocation-free check (hand 3×3 det) 1.5–2.3 ms instead of
  10–13; the step's factorization reused for the guard's rounds: guard work 10–11 instead of ~50 ms (3415). My first
  solve was slower (42–54 ms) from a type instability (a function barrier fixes it; parts add up to ~31 ms). Keeping
  the factorization across steps (refinement against an old factor, as `simulate`) was slower (41–62 ms): dropped.
  Estimate after the build ~50–58 ms median on these meshes (not measured end to end: the ~31 ms interior is a sum of
  parts timed alone, the type-instability cause untested, the prototype carried q_prev and neighbours across steps
  while the build keeps no state, ~1.5 ms more); steps over 100 ms remain (prototype 2–6 a run, 9/42 on 3415 B/A).
  Level 1 fact check (research-fact-checker; opencode exit 3): 13 findings, verified and fixed on page v23 (the
  "every step" claim vs steps the log does not print, the trace generalised past step 54, 1515 has three surface
  corners, inferred mechanism unlabelled, floor comparison not like for like, the estimate's "only first and pauses",
  parts presented as the whole interior, spikes not in the solve phase, status line without the sliver mesh).
- **Build plan proposed (plan page v23 "#build", awaiting the go):** (1) guard in `volume_update!(mdl, field; guard=true,
  quality_floor=0.1, guard_rounds=8)` returning `guard` stats, Tet10 only (ArgumentError otherwise; Hex2 tests pass
  guard=false), both interiors; (2) `_element_quality!` + factorize once per step (`_prescribed_system`,
  `_solve_prescribed`; the estimation's `volume_update!(mdl, nodes, normals, d)` untouched; no state between steps);
  (3) render_fill: conform=true at step 0 (P4 default stays open), step-0 sub-floor elements logged, guard stats, both
  fold checks, timing summary, setup before the loop; (4) ParaView writer as the v20 viewer plan; (5) smearPerception
  mask erosion unchanged from the v9 plan. 17 tests. After: built guard reproduces scratch meshes to 1e-9 mm; erosion
  k check; runs A/B into `fill_guard/`; STL test; ParaView screenshots. Out: sliver fix, P3–P5, step-0-geometry
  interior (~20 ms/step less, different result), corridor speed, GC, SAM 3 (0.3 s/image).
- **Owner's go, 2026-12-02 (night): "Yes for both. For 2, let's leave this as proposed now and visit back later; note
  this as a todo."** Build plan v23 approved (5 tasks, 17 tests). **TODO (owner): revisit what "faster than real time"
  means** — for now one perception step, 0.1 s: fill median < 60 ms, p95 < 100 ms, first step and pauses reported.

## 2026-12-03 — Guard build done (branch occlusion-fill, not pushed); erosion fails for conform; the STL test

- **Built on the owner's go of 2026-12-02 (plan page v23, 5 tasks), each task Level-1 reviewed (opencode exit 3/401,
  then code-task-reviewer) and fixed.** Worktree `.worktrees/occlusion-fill`, branch `occlusion-fill`, NOT pushed or
  merged (Level 2 before any merge): 9bbf4f8 + 60860bf guard in `volume_update!(mdl, field; guard=true,
  quality_floor=0.1, guard_rounds=8)` (`_guarded_interior`, `_element_quality!`, `_orientation` in
  src/optimization/volume_fill.jl; factorize once per step in src/solver/volume_update.jl; Tet10 only, else
  ArgumentError "pass guard=false"; returns `guard = (; acted, straightened, rounds, undone, unresolved)`);
  3ca2faa + cb88b1b render_fill.jl (conform at step 0, guard stats, folds at the quadrature AND the 14 points, time
  against 100 ms; warm-up on a copy); 063ffa8 + 5da51bc ParaView output (`write_scene` point/cell fields,
  `write_point_series`, `series_<A|B>/`, `folds_<A|B>.csv`, `experiments/occlusion_fill/fill_view.py`: Crinkle clip,
  `--field v|move_since_0|mean_ratio_14`, `--origin/--normal`; test/write_scene_test.jl); b493268 + 72cb172
  `experiments/occlusion_fill/stl_fill.jl` (`ELEM_SIZE = 6.667` now one constant in render_fill.jl). smearPerception
  sam-box: 253cb75 + 9d79918 `--mask-erode PX`, f12d4cb + 8fd1de5 `tools/test_objects/stl_field.py` (mm, not the SI
  `--save-field` record).
- **Reproduction:** the built guard gives the scratch version's nodes to <= 2.8e-14 mm on the four render meshes, runs
  A and B, acting on the same elements.
- **Erosion (task 5) does NOT clear the thin sheets:** steps 0-4 with k = 0, 1, 2 px (`SMEAR-DataFiles/output/
  occlusion_fill/carreau5_rigid_top_py_my/erode_check/`); conform meshing of step 0 fails at every k in both folders
  (k0 overlapping facets; k1 a discrete curve with wrong topology; k2 segment-facet intersection; "No elements in
  volume 1"). Sharp-edge patches 7 / 5 / 2, highest genus 4 / 6 / 19. Erosion improves the crossings (step 0 median
  0.012 -> 0.003 mm, beyond mu 3.137 mm 337 -> 262, max 9.0 -> 6.2 mm) at -13 % crossings at k = 2; p95 stays ~2 mm.
  As the approved plan said: back to the owner with P3 (3x3x3 opening + give-back of removed voxels touching the
  opened body, then the largest piece; removed voxels outside) as the fallback. Recommended to the owner: P3 as a
  `_close_field`/`mesh_from_field` option (e.g. `sheet_filter`, off by default, [not decided]); alternatives (b) runs
  A/B now on the plain mesh, (c) k = 3, 4. Runs A/B into `fill_guard/` and the whole-bag erosion run wait on it.
- **STL test** (`stl_fill.jl`, owner's spec; `SMEAR-DataFiles/output/occlusion_fill/stl_dough_24112026/`): the 24 Nov
  dough STL as a signed distance field (1 mm), conform mesh 4799 nodes, identical in three folders. Held still 20
  steps: no fold, guard never acts, nodes move 0.09 mm at step 1 and creep to 0.14 mm by step 8, then stay; volume
  -0.17 % from step 1. Sphere (r 15) pressed 5 mm into the top and out: run A (contact) follows it in, lags on the way
  out (1.21 mm off at step 17, 0.50 mm at step 20 with nodes 1.34 mm from step 0; NOT traced; inferred: the dent's
  tilted crossings fail the 5 deg gate once nodes leave the sphere); run B (no contact) never follows the dent (4.89 mm
  off at full depth, 44 nodes inside the sphere, all v = 0.5: the dent's crossings fail the 5 deg gate against the
  undeformed node normals, checked with a scratch script). No folds in any run, worst mean ratio 0.28-0.34. Time on
  4799 nodes: median 91-100 ms, p95 111-156 ms, 5-10 of 20 steps over 100 ms: over the 60 ms target (todo).
- **ParaView screenshots** (owner's list, on page v25): 1541 (3118 mesh, run B, step 94: no fold with the guard, run B
  fold-free over 121 steps on that mesh); 1515 and 1766 (3415 mesh, run A, step 53: 1515 inside out at the 14 points
  steps 53-59; other folds 1254/1930/1932 at 56, 1429 at 60 and 70). Their reruns overlapped another job: timings not used.
- **Two guard findings, not fixed (owner to judge):** A (limit) a sliver's undone nodes pin the surface and a neighbour
  folds (1766 -> 1515); B (slip, in the built and the tested guard) `moves()` puts a straightened mid-node at the
  midpoint of its corners' FULL proposed moves times its own share `s[m]`, so when a corner is halved more often than
  the mid-node the edge is not straight; fix would use the corners' scaled moves. Effect on runs not measured.
- **Tests proposed, not written (await approval):** P3's four (+ optional conform of a sheet field), an stl_field.py ->
  `read_stl_field` contract test (STL review point 1), render_fill -> `write_series` wiring (task-4 review finding 1).
- Pre-existing bug seen: `scripts/reconstruct_bag.py --help` raises TypeError on smearPerception's main checkout.
- Plan page v25: https://claude.ai/artifact/J6s8dh5dk2LzM6gto3invm (build results, decision 1 = the sheets).

## 2026-12-03 (later) — Owner: node motion restricted to a small neighbourhood along the normal (plan, not built)

- **Owner, 2026-12-03:** asked how nodes match if the search runs along the node normal (answer: the corridor along
  n̂ picks the crossing, but the node then moves along the CROSSING's normal onto its plane, `_onto_plane`; in-between
  nodes get the neighbours' mean 3D move; probe nodes go along the nearest sample's normal), then: **"The motion of
  the node should be restricted to a small neighborhood along the normal."**
- **Measured today's motion** (scratch `normal_motion.jl`/`.csv`; STL still/press A/B on a remade mesh, render 3118
  A/B, 3415 A): tangential share of the motion: seen 4-5 % (the 5 deg gate), in between 21-45 %, probe 18-25 %;
  largest move along the normal in one step: seen up to 5.49 mm, in between 4.58, probe 2.91 (10 mm reach). Node-steps
  over 1 mm: seen 3-23 per run, in between 0-53, probe 4-10. At 0.5 mm the probe nodes would be cut in ~half their
  steps (338 of 644 on 3118 A).
- **Plan on page v26 (decision 1), awaiting the go:** every free-surface move x + t·n̂ (n̂ at the step's start),
  |t| <= r: seen = line-plane intersection t = n_c·(c − x)/(n_c·n̂), search reach r, beyond r no match; in between =
  diffuse the scalar t (max principle keeps |t| <= r); probe push along n̂ clipped to r (a node may stay inside a step);
  guard straightening only along the mid-node normal from the corners' halved moves (fixes finding B); `cap` becomes r,
  default 1.0 mm [not decided]. Choices for the owner: r (1 mm rec.), beyond r (no match rec. vs clip), probe obeys r
  (rec.). 7 tests proposed; 5 existing testsets change.
- **Gotcha:** the STL field's conform mesh remade in a temp folder has 4649 nodes, not the 4799 of stl_fill's three
  folders: Gmsh's folder dependence is not only the thin sheets'.
- **Owner correction, same day: "I need the update in 2 steps, 5 mm per step."** Read as: one fill step = two passes;
  each pass moves a free-surface node only along its normal at that pass's start, |t| <= 5 mm; normals recomputed
  between the passes; up to 10 mm a step in all (today's reach). The r = 1 mm plan (v26) is superseded; page v27,
  decision 1, asks the owner to confirm the reading. Recommended: search reach 10 mm per pass (move cut at 5 mm), the
  interior + guard once after both passes; crossings once per step. The 5 mm cut would have acted on 1 node-step in
  the measured runs (3415 A, seen, 5.51 mm 3D), none over 10 mm: the change is the direction plus the second match.
  Cost [estimate]: +~16 ms a step (normals 3 + corridor 12 + fill 1). Nothing implemented.
- **Correction: the two-pass reading above was wrong.** Owner: "I mean the indentation in two steps. Consider two
  frames during the indentation I see that you do the complete indentation in one step." Checked: no run pressed in
  one frame (STL test 0.5 mm/frame, 5 mm over 10; render 1 mm/frame, presses at frames 6-19, 48-61, 102-115, force =
  overlap at 1 N/mm). The 5.5 mm one-frame moves were 3415 A frames 70-73 (sliver folds), not an indentation.
  Proposed (page v28, decision 1): the STL test pressed in 2 frames of 5 mm (10 mm deep; alt. 2 x 2.5 mm), out in 2,
  runs A/B, today's fill; stl_fill.jl press depth/frames/section frames become arguments (defaults = today); output
  stl_dough_24112026/press_2x5/; no new test. The motion-along-normal direction stays open (r follows this run).
- **Owner's answer:** keep 5 mm deep; press it in 4 frames (1.25 mm/frame) "for presenting purposes" (better
  visualization) and in 1 frame for testing ("worst case scenario"). Page v29 decision 1: both, runs A/B each,
  today's fill; stl_fill.jl gets an optional press-frame count (sections at half/full/1.5x, defaults = today's 10 ->
  5/10/15) and can skip the held-still run; outputs stl_dough_24112026/press_4/, press_1/. Awaiting the go.
- **Owner's go (2026-12-03): the 5 mm STL press in 4 frames and in 1 frame; "keep as is for now" for the
  node-motion-along-the-normal direction (parked; its plans v26/v27 in the page record).** Built: stl_fill.jl
  `--press-frames=N` (section frames half/full/1.5x), `--mesh=DIR` (read the saved conform mesh: a new out_dir would
  remesh in a new folder, and Gmsh can give another mesh there, 4649 vs 4799 nodes seen), `--no-still`. Check: the
  defaults with `--mesh=stl_dough_24112026/mesh_a` reproduced every non-timing value of the earlier summary/still/
  press tables exactly (scratch stl_check_default). Level 1: opencode 401 -> code-task-reviewer PASS, 3 minor notes
  (2 taken: docstring for odd N, pointer comment; elem_size with --mesh only labels the mesh). Commit f70397e on
  occlusion-fill, not pushed. Depth correction off (STL field).
- **Results** (SSD stl_dough_24112026/press_4, press_1; page v30): with contact the mesh follows 5 mm in ONE frame
  (0.50 mm max off at full depth, probe nodes moved 4.95 mm, no fold, guard never acted); worst mean ratio falls with
  the step: 0.284 (10 frames), 0.179 (4), 0.109 (1, just above the 0.1 floor). Release lags: 4 frames 0.89 mm max on
  the way out, 0.57 at the end, top 1.20 mm from start; 1 frame: the whole dent stays (4.91 mm off, moved 4.95,
  volume -0.68 % vs -0.17 held still). Inferred cause (counts only, not traced): at the release between 78 -> 140,
  camera-matched nodes move <= 0.07 mm, so the dent's nodes find no crossing within the 5 deg gate (normals tilted vs
  the flat top) -> the gate sweep. Without contact never follows (4.91 mm, 44 nodes in the sphere). 114-133 ms median.
  ParaView cut views: `fill_view.py <series> --field move_since_0 --origin 0.04 -0.09 61.73 --normal 1 0 0`.
- **Fact check of the press results (research-fact-checker; opencode 401):** no wrong number in ~120. Four wording
  fixes on page v31: B moved 0.10-0.14 mm (the held-still settling, not "never moved"); 60 ms is the PROPOSED target
  (scripts' BUDGET_MS is 100); timing spread ~20 ms between runs (the 10-frame setup: 117-123 ms median in the
  2026-12-03 check run vs 98-100 earlier), so the rows' time differences are noise; moved_since_0_max is any node,
  not "the top". Runs used the working tree that became f70397e (only a docstring and a comment changed after).
  New research check (timings need a repeat's spread) added to ~/.claude/review/research-checks.md.
- **Owner: "can we make the indentation a bit bigger? what is the trajectory of z now?"** Now: straight down along z
  at the dough's highest point (0.04, -0.09, 61.73) mm, lowest point 61.73 - d, centre 76.73 - d (r 15). Dough ~65 mm
  wide, 61.7 mm high, domed. Dent width in the x = 0.04 section: 20 mm at 5 mm deep, 26 at 10, 29 at 15 (= r; deeper
  would overhang). Proposed on page v32 (decision 1): `--press-depth=D` (default 5), 10 mm in 4 frames and in 1 frame,
  runs A/B, outputs press_4_d10/, press_1_d10/; check = press_1 rerun at 5 mm. Awaiting the go.
  **Gotcha:** h5py reads stl_field.py's field.h5 as (z, y, x) (Julia reads (x, y, z)); transpose before slicing.
- **Owner's go: "go for 15mm that would be in 12 steps"** (1.25 mm/frame, frames 0-24). Built `--press-depth=D`
  (dd6be48 on occlusion-fill, not pushed; check: 1-frame at 5 mm reproduced press_1 exactly; Level 1 PASS, one
  cosmetic note taken). Run A/B into SSD stl_dough_24112026/press_12_d15/ (page v33). Results: frames 0-4 identical
  to press_4 (same rate). A: guard acts from frame 5 (6.25 mm) to 19; nodes left inside the sphere (1 at 5-6, 29 at 7,
  74 at full depth); the deepest node stops at 9.68 mm (frames 8-17); from frame 8 (10 mm) elements inside out at the
  14 points (never at quadrature points): 11 elements, 34 element-frames, frames 8-18, guard unresolved, worst ratio
  -0.151; full depth 5.91 mm off (dent ~6 mm short); end 1.87 mm off, moved 3.87, volume -0.40 %; 188 ms median,
  guard-round frames 204-299 ms. B: 13.57 mm off at full depth, 88 nodes inside. Inferred (not traced): total depth,
  not step size (same rate fine to 5 mm); ~6.7 mm elements crushed; guard undo pins probe nodes inside (finding A).
  Ideas only: finer top elements, remesh on quality drop, undone nodes follow neighbours.

- 2026-12-03 (later), 15 mm folds TRACED (owner: "remeshing when element quality drops; quasi-elastic, right?" and
  "this is basically a displacement controlled problem, same as displacement-controlled Stokes/elastic squeeze flow,
  what goes wrong here?"). Interior is `:elastic` (E 1, ν 0.3 from render_fill.jl, one solve per frame on the current
  shape, every free-surface node prescribed, table u_z = 0). Corrects the earlier "crushed" inference: in all 34
  element-frames inside out at the 14 points, the corner tet is at 0.44-1.53 of its frame-0 volume (median 0.85),
  never negative, so every fold is a BENT EDGE, not a crushed element (scratch pvbatch on series_press_A: det J at
  the 14 points, corner-tet volumes). Element 2181 (first fold, frame 8, one face on the top): top-edge mid-node 0.93
  mm off its chord by frame 7; inside out only at that edge's corner c0 (det J -0.015 x frame 0), corners at 86 %
  volume; mean ratio 14 pts 0.772 / 0.110 / -0.035 at frames 0 / 7 / 8. Frame 7 -> 8 its six face nodes moved 0 (the
  guard undid the frame's move, restoring the bent edge by design) and the solve moved its 4 interior nodes 0.03-0.11
  mm, which tipped it. 9 of 11 folded elements have 3 corners + 3 mid-nodes on the free surface. Difference with the
  squeeze: there only the plates are prescribed (rigid) and every other node, mid-nodes included, comes from one
  solve; here all 1510 free-surface nodes (frame 8: 55 sphere, 1357 camera, 98 between) are placed on their own.
  Remesh trigger, if ever: the 14-point ratio (0.344 -> 0.179 at frame 4, 0.095 at 7), never the quadrature ratio
  (min 0.250 in this run). Proposed (page v34, decision 1, awaits owner): `straight_edges` option = corners filled,
  surface mid-nodes at their corners' midpoint (scratch `update_p1!` of 2026-12-02), runs press_12_d15_straight/
  and press_4_straight/, one test; remeshing (Gmsh from the current boundary, ~1-2 s each) only if corner tets
  degrade. Fact check of the 15 mm section: element size is 8.49 mm mean edge (p5-p95 5.64-11.52) not the 6.667
  target; repeats differ by up to 45 ms (press_1 A 132.7 vs 177.3); both fixed on the page.
- 2026-12-03 (later still), element 2181 frame by frame (owner asked for an illustration; page v35). det J at c0 =
  t01 . (t02 x t03), t0i = chord + 4 * (mid-node offset): c1's height above the plane of c0's other two edges stays
  3.4-3.9 mm; the bend's tilt (4 x the offset across that plane) grows 0 -> 1.9 mm by frame 6 while c0, the mid-node
  and c1 sit on the sphere (within 0.02 mm from frame 2; the edge follows the sphere's curve, offset 0.48-0.56 mm),
  jumps to 3.41 at frame 7 and passes the height at frame 8 (3.45 vs 3.42): edge leaves c0 at 53 / 17 / 1.7 / -0.3
  deg at frames 0 / 6 / 7 / 8. CORRECTION to the entry above: at frame 7 c0 ends 0.65 mm inside the sphere while its
  mid-node and c1 go fully onto it; the guard ran 3 halving rounds that frame (27 straightened, 29 nodes inside), and
  `_guarded_interior` halves the shares of EVERY node of each bad element node by node (corners and mid-nodes), so a
  held corner bends its other edges. Its `acted` record lists only the first round's bad elements (none of c0's 8),
  so which element held c0 is not shown (inferred: the guard). Hence the proposed `straight_edges` must also keep
  each surface mid-node at the mean of its corners' scaled moves inside the guard. Scratch: e2181_corner.py,
  e2181_sphere.py, e2181_guard.py (pvbatch on series_press_A), page_v35_splice.py.
- 2026-12-03, owner: "surface mesh or volume mesh?" Volume. Of the 34 folded element-frames, 32 have a face on the
  free surface and none of those 6-node surface triangles folds (corner normals keep their side against the centre
  normal; 2181's normal at c0 turns 34 deg by frame 7); 2 touch the surface by an edge only. What flips is the tet:
  det J(c0) = t03 . (t01 x t02), and 2181's interior edge c0->c3 goes from 84.5 deg into the dough (frame 0) to 0.3
  deg outside the surface's tangent plane at c0 (frame 8), the plane tilted by the bent surface edges. Scratch
  e2181_face.py, fold_faces.py; page v37.
- 2026-12-03, owner: "remeshing makes sense", then "what are the other viable options?" Options on page v38 (#edges):
  A straight surface edges; B remesh the volume inside the current surface when the worst mean ratio at the 14
  points < 0.2 [not decided]; C = A + B (was recommended); D the solve places the surface mid-nodes (untested);
  E the guard halves whole edges; F finer top elements. Not viable: remeshing the surface too, stiffer small elements.
  Remesh trial (scratch remesh_spike/, numpy check against the run's own measure: 0.179 on frame 4): the run's
  frame-4 / frame-8 surfaces (463 corners, 922 corner triangles, one discrete surface, MSH 2.2) filled by the Gmsh
  CLI (`Surface Loop(1)={1}; Volume(1)={1}`, CharacteristicLengthMax 6.667, Optimize 1) in 0.08 / 0.06 s wall,
  2877 / 2859 tets; with the run's curved surface mid-nodes kept 2 / 3 tets are inside out at once, with the
  surface mid-nodes straightened 0, worst mean ratio 0.401 / 0.415 (today's mesh 0.179 / -0.034). So a remesh must
  straighten the surface. Not timed: writing the surface, reading back, rebuilding the model and factorization.
  OWNER'S PICK (2026-12-03): "lets try straight surface edges first" (A). Plan on page v38 (#plan-a), awaits go:
  `volume_update!(...; straight_edges=false)`; with true, `_surface_edges(IEN, nodes)` (candidate mid-node ->
  corners, ArgumentError if a corner is not a candidate), fill on corners only, mid-nodes at their corners'
  midpoint (v NaN), and in `_guarded_interior(...; edges)` a surface mid-node moves by the mean of its corners'
  scaled moves plus its own share of the step onto its chord (undo exact; halving keeps the edge straight).
  Runs press_12_d15_straight/, press_4_straight/, press_1_straight/ on the 4799-node mesh; flag-off check against
  press_12_d15/; four tests to approve. B only if the corner tets degrade.

## 2026-12-03 (evening) — Straight surface edges (option A) built and run; a fold on the release (owner decides)

Owner's go ("go aheas") on the plan of page v38: built on branch `occlusion-fill` (worktree), 5d317d2 + review
fixes 7781a49, NOT pushed or merged.
- `volume_update!(...; straight_edges=false)`. With true: `_surface_edges(IEN, nodes)` (candidate mid-node ->
  its edge's corners from `_TET_EDGES`; ArgumentError if a corner is not a candidate); visibility, matching,
  diffusion and push-out on the candidate corners only; the table rule (u_z = 0) on the corners first, then
  `_on_chords!` puts every candidate mid-node on its chord (v = NaN: placed, not matched). In
  `_guarded_interior(...; edges)` a mid-node's share = mean of its corners' shares and its move = mean of their
  scaled moves + share x ((X_a + X_b)/2 - X_m): halving keeps the edge straight, undoing both corners puts it
  back exactly (also an edge curved before the step). Deviates in wording from the plan ("its own share").
- Review (code-task-reviewer; opencode 401 / exit 3): fixes in 7781a49 = straight_edges refuses non-Tet10 meshes
  at the entry (a P1 mesh with guard=false reached `_surface_edges`, which indexes by Tet10 node position), the
  guard skips its second solve when nothing was straightened, docstring on how undone chord mid-nodes count.
  Proposed test for the refusal (P1 mesh, guard off) awaits the owner; the check was tried once by hand.
- Tests: volume_fill_test.jl testset "straight surface edges" (4 approved tests, 13 checks; 124 in the file), each
  mutation-checked. Pkg.test() after the fixes: 98 409 pass + the 5 known failures (Aqua stale deps, fit_model_3d).
- Scripts: render_fill.jl `run_fill(...; straight_edges)`, chord mid-nodes in no node group, new column
  `inside_indentor_chords` (`inside_indentor` keeps its meaning); stl_fill.jl `--straight-edges`. Flag-off rerun of
  the 15 mm press after the fixes = press_12_d15's tables exactly (34 columns but ms, same folds).
- Runs (SSD stl_dough_24112026/press_12_d15_straight, press_4_straight, press_1_straight; saved 4799-node mesh;
  STL field, depth correction off). Today vs straight, run A:
  15 mm/12 frames: inside out at the 14 points 34 element-frames (11 elements, frames 8-18) vs 8 (element 1598
  only, frames 17-24, none on the way in); nodes inside the sphere at frame 12: 74 (corners + mid-nodes) vs 67
  (18 corners + 49 mid-nodes on chords; a chord between corners on the sphere lies inside it); largest distance to
  the surface at full depth / end 5.91 / 1.87 vs 6.35 / 7.45 mm; worst 14-point mean ratio -0.151 vs -0.266;
  volume at the end -0.40 vs -2.48 %. 5 mm/4: worst ratio 0.179 vs 0.344, no folds; distance 0.89 / 0.57 vs
  1.19 / 0.64 mm. 5 mm/1: 0.109 vs 0.335, no folds; dent kept after the release 4.91 vs 4.62 mm.
  Every straight run loses ~1.2 % volume at frame 1, with or without contact (today -0.17 to -0.20 %; the 1-frame
  press with contact -0.68 vs -1.67 %, its press is frame 1): the conform mesh's surface mid-nodes sit on the curved
  surface at frame 0 and frame 1 puts them on chords. Median ms per frame today 114-188, straight 77-139 (35-55 ms
  less; repeats differ by ~20 ms). Runs B: no folds either way; at rest distance 0.29 vs 0.43 mm.
- Element 1598 (15 mm straight, frames 14-24, scratch e1598_trace.py): face on the surface (c0, c1, c2) straight,
  corner tet positive (0.53 of frame 0 at frame 14, 0.28 at frame 20), inside edges bent 0.74-1.45 mm off their
  chords by the quasi-elastic solve; det J < 0 at c1 from frame 17. Inside out before the step from then on, so
  the guard undoes its surface nodes every frame (moved 0.00) while the interior moves: the dent stays (c1 = node
  446 ends 8.7 mm from its start, most of any node; neighbours 4.6-6.6 mm). corner_tets_all.py: no corner tet <= 0
  in any frame of the straight run (smallest 0.158 of frame-0 volume), worst corner-tet mean ratio 0.183 (frame 9),
  0.19 (frames 20-24). Inferred, not run: with straight inside edges too the element would be affine and right side
  up; a run with them would take another path.
- Decision 1 for the owner (page v39 #release-options): (a) every edge straight (inside mid-nodes onto chords after
  the solve; recommended, then the three runs again), (b) remesh (B) when the corner tets fall below 0.2, (c) the
  guard leaves alone an element already inside out before the step. Also: keep the 1.2 % volume step at frame 1, or
  conform the first mesh with straight edges. Nothing of (a)/(b)/(c) built.
- CORRECTIONS after the Level 1 fact-check (research-fact-checker; opencode 401) of the same day, each checked:
  timing above ("35-55 ms less") compared afternoon straight runs with MORNING runs; today's 15 mm run repeated in
  the afternoon on 5d317d2 (scratch stl_check_d15_off.before_fix, 14:16, same code as the straight runs) has
  median 151 / 98 ms (A / B), after the fixes 155 / 89 ms, morning 188 / 118 ms: repeats differ by 20-37 ms;
  straight is 12-15 ms faster at 15 mm in the same session, the 5 mm presses have no same-session repeat. Most
  frames are over 100 ms either way (straight A 17 of 24). Today's 34 folded element-frames: 14 on the way in
  (worst -0.126 at frame 12), 20 on the release. The straight run stays positive pressing in only just: worst
  14-point mean ratio < 0.2 from frame 7, 0.002 at frame 10, while every corner tet is >= 0.175 of frame 0
  with ratio >= 0.183 (rerun corner_tets_all.py: < 0.2 at frames 9-10 and 20-24) -> the near-zero quality also
  comes from bent inside edges (an all-straight Tet10 has its corner tet's ratio at all 14 points). The straight
  runs (14:17-14:19) ran on 5d317d2; the fixes (applied 14:21, committed 14:30) change no node position; the
  flag-off rerun (14:23) and Pkg.test (14:28) ran on the fixed code. 1-frame press with contact: frame 1 is the
  press (-1.67 vs -0.68 %), so "1.2 % at frame 1" holds for the other runs. 1598's inside nodes move only at
  frames 17, 18, 20 after the fold (not "keeps moving"). Mutation checks of the 4 tests were done by hand while
  writing them; no log kept. Page v40 corrected; it also explains the volume step (owner asked): keep it, or
  conform frame 0 with straight edges (recommended; no step, same deficit; report volume against the observed
  shape).
- Owner, 2026-12-03, on the "1.2 % volume loss": "this is called volume update step the volume is not expected to be
  conserved. The material is assumed to be compressible." So volume change in the fill is no cost; the frame-1 step
  is restated as shape (page v41 #volume-step): straight edges move the surface mid-nodes up to 0.43 mm inward at
  frame 1 with no press, median distance of a surface node to the observed surface 0.03 -> 0.09 mm (today's fill
  0.01; run B, `surface_med`). Options unchanged: keep the curved frame 0 (best fit at frame 0, a step no press
  caused) or conform frame 0 with straight edges (no step, the same gap from frame 0; recommended if straight
  edges stay). Recorded in CLAUDE.md's fill section.
- Why the straight runs drop at frame 1 (owner asked), measured (scratch chord_volume.py, pvbatch, exact P2 volume
  by a 5x5x5 collapsed-cube Gauss rule; it reproduces the run tables' -1.188 / -0.167 %): on the frame-0 mesh
  (2893 Tet10, 922 boundary faces) moving only the 1291 boundary mid-nodes onto their chords (median 0.108 mm,
  max 0.452 mm), nothing else, gives -1.029 % (= the -1.03 % of 2026-12-02's vol_chords.log). The other ~0.16 %
  is today's fill's own frame-1 change (-0.17 %, not traced). Stays flat after frame 1: every frame keeps the
  mid-nodes on chords and the corners on the surface. Page v42.
- Owner, 2026-12-03: "the stokes model requires P2/P1 elements if not it becomes unstable." Straight edges keep Tet10
  (10 nodes, quadratic velocity, linear pressure); only the element's shape becomes straight-sided, as on Gmsh's
  observed meshes (`Mesh.SecondOrderLinear = 1`, `curved_boundary=false` default), on which the observed Stokes
  squeeze already ran. Inferred, not run: with prediction in the loop each Stokes window curves edges again and
  each straight-edge update flattens them (a step per update, as large as the window bent them). Page v43.
- Owner, 2026-12-03: "how can we preserve the curve edges and avoid the element folding". Proposed (page v44,
  decision 1; nothing built): move straight, then curve. (1) today's fill and guard on the corners with every
  edge straight (inside too); (2) surface mid-nodes onto the observed surface along the edge normal, inside
  mid-nodes by one more back-substitution of the interior solve, corners held; (3) exact check per element: the
  20 Bezier coefficients of the cubic det J, curving halved up to 8 times where below 0.1 of the straight det J
  [floor not decided], else none. Evidence (scratch corner_tets_all.py, edge_curving.py, edge_sag.py): in all 12
  run series no corner tet was ever <= 0 (smallest 0.158 of frame 0, worst corner-tet mean ratio 0.183, both the
  15 mm straight run A). Surface sag the field asks of each edge (straight run frames): median 0.12 mm, at rest
  max 0.468 mm (tilt <= 15 deg); edges asked > 30 deg at most 9 per frame (15 mm A), mostly on the dent's rim up
  to frame 13; today's fill bent up to 31 per frame (frame 14). Alternatives on the page: inversion-proof inside
  solve, mid-node optimisation (Gmsh HighOrderOptimize-like), straight edges. API proposed: edges = :matched |
  :straight | :curved, new file src/optimization/curved_edges.jl; six tests await approval.

## 2026-12-03 (night) — Curved edges ("move straight, then curve") built and run; two new owner decisions

- Owner's go, "go ahead sounds good", on page v44's plan, its six tests and values (curve floor 0.1, reach L/2,
  test-2 tolerance 0.05 mm). Branch occlusion-fill: cacc4f9 (`edges = :matched | :straight | :curved`,
  `curve_floor=0.1`, new `src/optimization/curved_edges.jl`, replaces the unpushed `straight_edges`; run scripts
  `--edges`, Bézier and mid-node columns), 4bf9e27 (Level 1 review fixes). Not pushed or merged.
- As built: :straight/:curved move the mesh's straight-sided copy (`_straightened`) and add (X - X_mesh) back at the
  end; surface corners matched; every mid-node on its chord (surface ones in steps 1-3 and in the guard,
  `_on_chords!`; inside ones after every solve, `_straight_inside`). :curved step 2: `_surface_curving` searches
  from the chord midpoint along the normalized mean of the corners' normals (`_visibility_at`, partial patch 0,
  reach 0.5 L; mid-nodes whose corner normals cancel are not searched); inside mid-nodes by
  `_interior_solver(mdl, all corners + surface mids)`. Step 3: `_limit_curving`, 20 Bézier coefficients of det J
  (cubic lattice + inverse Bernstein matrix), halve <= 8 rounds, then zero; rechecks only elements touching the
  changed mid-nodes; stops with `unresolved` when every mid-node of a bad element is at 0 already.
- DEVIATION from the approved plan (found while writing these notes, reported on page v47 decision 2): the plan
  said the inside mid-nodes follow "by one more back-substitution of the interior solve, corners held"; the build
  assembles and factorizes a second system every frame (step 1's holds only the surface nodes, so a
  back-substitution on it moves the inside corners too). The Level 1 review did not catch it: my brief paraphrased
  the plan with the build's choice in it. Next time: quote the approved plan to the reviewer, not a paraphrase.
- Gotchas: (1) step 1 treated the straightening of a curved start as a displacement and step 2 held the corners, so
  the inside corners sank 0.09 mm a frame; the straight-sided copy fixed it. (2) The limiter's flatten loop never
  ended when the offsets moved a corner (mutation M3, held = nodes) or with curve_floor = 1; now bounded, and
  curve_floor must be in (0, 1). (3) Every `_interior_solver` call reassembles and refactorizes on the current
  geometry (`_prescribed_system` -> `_refactor!`): nothing to reuse across frames.
- Tests: test/volume_fill_test.jl 202/202 (new testsets "inside mid-nodes on their chords inside the guard" and
  "curved edges: move straight, curve, limit"). Mutations, each caught: M1 limiter off, M2 Bernstein matrix =
  identity, M3 step 2 moves corners (4 fails after the loop fix; it hung before), M4 no inside chords, M5 no
  straight-sided copy, M6 :matched straightens inside. Pkg.test on cacc4f9 + loop fix and on 4bf9e27: 98 487 pass + the 5 known
  failures (Aqua stale deps, 4 in fit_model_3d).
- Level 1 review (opencode: Spike timed out, exit 3; code-task-reviewer): no correctness bug; fixed in 4bf9e27: the
  limiter rechecks only changed elements (no measurable time change: it rarely loops), edge table built once,
  NaN mean normals, run tables keep mid-nodes out of the groups under :straight/:curved (curved mid-nodes with
  camera_v != 1 counted in the probe group, even in run B), a docstring line. Three tests proposed, await the
  owner: the limiter directly (flatten path, unresolved stop, skipped element), argument checks (edges=:other,
  curve_floor 0 and 1), :curved in contact. Code-checks line added: loops that repeat until a condition end on
  every input.
- Runs (SSD stl_dough_24112026/edges_20261203b, 4bf9e27, one session; edges_20261203 on cacc4f9 + loop fix is
  identical except the time and the curved runs' group columns; scripts in the session scratchpad,
  runs.sh / compare.py / diag.jl, throwaway). STL field, no cameras, so no depth correction. :matched reproduces
  the morning press tables exactly (34 common columns, 6 runs). :curved: no fold (Bézier-certified every frame,
  all 6 runs; :matched folds from frame 8 at 15 mm A, 11 frames); the limiter acted only on 15 mm A (10 frames,
  worst ratio 0.10), never flattened, 0 unresolved; end fit median 0.011 mm (:straight 0.09, :matched 0.008);
  frame-1 step in run B 0.455 mm (:straight 0.481, :matched 0.092), then no drift. Median ms A/B: 15 mm matched
  183/96, straight 81/77, curved 174/164; 5 mm/4 95/87, 80/78, 171/162; 5 mm/1 96/87, 85/112, 163/159.
  :straight changed with the build: inside mid-nodes on chords, so the 15 mm release no longer folds (was element
  1598 from frame 17, 7.45 mm off); its 5 mm surface numbers are unchanged.
- Frame 1 of the 4-frame press, run B (diag.jl): :curved 201 ms vs :straight 97: second factorization 57, its solve
  11, surface search 17, limiter 2.5 (one full Bézier check 2.1), rest 16. 240 of 1124 surface mid-nodes find no
  match at the 5 deg gate (none at a sharp rim: corner normals differ < 60 deg; |phi| median by group 0.03-0.21 mm)
  and sit on their chord; all 91 nodes moved > 0.2 mm at frame 1 are such surface mid-nodes.
- Variants at frame 1 (scratch only): inside mid-nodes straight: worst Bézier 0.874 (built 0.880), same fit;
  back-substitution on step 1's system: inside corners would move <= 0.17 mm (dropped), inside mid-nodes <= 0.12 mm
  from the built ones, worst 0.869, ~11 ms; curving gate 10/15/30 deg: 1023/1035/1113 of 1124 matched, mid-node fit
  p95 0.069/0.066/0.035 mm (5 deg: 0.215), but in run B the mid-nodes then follow the dent their corners do not
  (largest mid-node move 1.225 mm).
- Owner decisions (page v47): D1 unmatched surface mid-nodes: chord (built) / keep last frame's offset from the chord
  (recommended; not built or measured) / wider curving gate (needs the gate sweep). D2 inside mid-nodes: second
  factorization (built) / back-substitution (the plan's wording) / straight (recommended: run 15 mm with both, pick
  straight if it holds). Johnen, Remacle & Geuzaine: OpenAlex gives 2012, J. Comput. Phys. (print year not checked).

## 2026-12-03 (late night) — Owner's D1/D2 built: unmatched mid-nodes keep their offset; inside by back-substitution

- **Owner's go (2026-12-03): "Go ahead"** on D1 (b) keep last frame's offset from the chord, D2 (run the 15 mm press
  with (b) back-substitution and (c) straight, take (c) if it holds) and the three review tests. occlusion-fill
  fdc45e6 (not pushed). D1(b): `Δ[:, .!curved] = X_mesh[:, kept] - X[:, kept]` (X = straightened copy, so the offset
  from the chord in the mesh as it came), z zeroed on the table. D2(b): `solve_interior(U)` on step 1's factorization
  with surface corners 0 and surface mids Δ, then every corner's offset set back to 0. 52a893d: comment only.
- D2 run (SSD edges_d2_20261203/press_12_d15_{a,b,c}, one session; a = 4bf9e27 + D1(b), b and c scratch copies).
  Criteria for "(c) holds", fixed before the run in my notes only (not shown to the owner): no fold at 14 points,
  Bézier-certified every frame, curve_unresolved 0, end fit median within 0.002 mm of (a), surface_max no more than
  0.1 mm worse. (c) FAILED the last: run A surface_max 3.31 vs 2.95 mm (per frame up to +0.49 at frame 22; the
  corners diverge too, since the next frame's stiffness is assembled on the curved mesh, inside mids included).
  Why: with inside mids straight the surface elements lose Bézier ratio faster (frame 1 worst 0.705 vs 0.806/0.807),
  the limiter takes back more (curve_acted max 40 vs 32 in a frame). (b) matched (a): same folds (none), all
  certified, fit 0.0103/0.0099 mm, surface_max 2.947 both, per frame within 0.09 mm; median ms A/B: a 177/170,
  b 125/128, c 127/110. So (b), the plan's original wording.
- Tests (fdc45e6): "the limiter on its own: halves, flattens, stops, skips" (two hand-built Tet10 on one face, the
  second inverted), "in contact: surface mid-nodes curved onto the probe, none inside it", "the arguments"; the
  crease testset's ratio helpers hoisted to the curved testset (`straight_det(Ys, e)`, `ratio(Y, Ys, e)`).
  Gotcha: a local function named like one in an enclosing testset (`inside`) becomes the same function: Julia
  lowered the guard testset's `inside(a)` with my body and errored "surface_mids not defined"; renamed `in_probe`.
  Fill tests 218/218; Pkg.test 98 503 + the 5 known failures. Mutations (scratch copy $TMPDIR/mut_d2,
  mutate_d2.py): limiter skip off, flatten without its stop (hangs, killed at 600 s), halve -> 0, no probe in step 2,
  no edges check, curve_floor low / high bound, corners not zeroed: all 8 caught.
- Nine runs (SSD edges_20261203c, fdc45e6, one session): :matched = morning tables exactly (34 columns, 6 runs);
  :matched and :straight = edges_20261203b exactly (time aside); :curved 15 mm = the D2 (b) run exactly. :curved:
  no fold, worst Bézier 0.10/0.81 (15 mm), 0.63/0.81, 0.52/0.81; fit 0.010 mm; frame-1 step run B 0.27 mm (was
  0.455); median ms A/B 15 mm 154/91 matched, 80/79 straight, 126/114 curved; 5 mm/4 93/88, 81/74, 122/118;
  5 mm/1 102/86, 77/78, 118/111.
- The remaining 0.27 mm frame-1 step (diag_step.jl, 4-frame press run B): all inside mid-nodes (686 move > 0.1 mm;
  surface max 0.21, a matched mid at the table rim). The step-0 conform mesh has curved surface edges and straight
  inside edges (all 2952 inside mids exactly on their chords); frame 1's back-substitution bends them, up to 0.31 mm
  off their chords (median 0.09), once (largest move since 0: 0.267 at frame 1, 0.271 at the end). The 240
  unmatched surface mids move <= 0.055 mm; surface mid p95 to the surface at frame 1 0.05 mm (was 0.22).
  New owner decision (page v48): (a) leave (recommended for now) / (b) bend inside edges once at meshing.
- Proposed tests (await the owner): no step where nothing is matched (D1); inside mid-nodes follow (D2, fails with (c)).
- Level 1 review (opencode: Spike timed out, exit 3; code-task-reviewer): no bug. IMPORTANT finding: no test can fail
  for D1(b) - every :curved test starts from Gmsh's straight mesh, where X_mesh - X = 0 at every mid-node, so kept
  offset == chord (it reverted line 587 in a scratch copy: 218/218 still pass). My 8 mutations never reverted D1(b)
  itself. Closed by proposed test 1 (awaits the owner; not written unasked). Minor: a comment's "~50 ms" vs the
  report's "~68 ms" (different runs): number dropped (52a893d). Code-checks line merged: revert each behaviour change
  in a scratch copy and run the tests; a change acting only on inputs no fixture makes passes everything.
- Page v48 (version 1796325407-f547): status on top, decisions 1/2 resolved and the afternoon section closed as a
  record, D2 table, nine-run table, the step-0 inside-edge decision with a figure, two proposed tests.

## 2026-12-03 (night, last) — Owner's "approved both": the two curved-edge tests written; ParaView views

- **Owner, 2026-12-03: "approved both once done get the paraview visulaization".** My reading, said to the owner and
  on the page: the step-0 inside-edge decision -> (a) leave them straight (nothing built), and both proposed tests.
  If the owner meant (b) (bend inside edges once at meshing), that is still open.
- occlusion-fill 6838dbe (not pushed), test/volume_fill_test.jl only:
  - "no step where nothing is matched: unmatched mid-nodes keep their offset": the first `:curved` fixture with
    pre-curved mid-nodes. Each side mid-node (z < 40, both corners at radius > 20) goes on the arc at its two
    corners' MEAN radius, not onto r 25 as the approved wording said: the mesh's rim corners are bevelled (radius
    ~24.1, marching cubes), so r 25 gave offsets up to 4.86 mm, the limiter acted on 52 elements and some far
    mid-nodes barely moved; on the arc offsets are <= ~0.45 mm and the limiter acts on none. Field: y > 10 hidden.
    Checks: > 10 far mid-nodes (y > 20, both corners v = 0) came curved by > 0.1 mm (55 of 97), `curve.acted`
    empty, every unmatched mid-node keeps its offset (to ~8e-15), far ones move < 1e-6 (0 measured).
  - The dent testset renamed "step 2 moves no corner; the inside mid-nodes follow the curving": + some inside
    mid-node's `curve.offsets` > 1e-3 mm.
  - Mutations (scratch copy $TMPDIR/mut_d2, mutate_d2.py; log scratchpad mutate_new_tests.log): `no_kept_offset`
    (line `Δ[:, .!curved] = ...` deleted) fails only test 1 (lines 660, 661); `inside_straight` ((c): offsets
    zero, mids = Δ) fails only test 2 (line 726). Fill tests 223/223; Pkg.test 98 508 + the 5 known failures.
  - Level 1 review (opencode: Spike timed out, exit 3; code-task-reviewer): PASS, nothing to fix. It re-ran
    223/223 and the D1 revert (lines 660, 661 fail); fixture: 97 far mid-nodes, 55 > 0.1 mm, max 0.446; 314
    unmatched; test 2's largest inside offset 0.66 mm over 867. Asked that the owner see the r 25 -> corner-radius
    change (on page v52 and in the reply). Real rims (mid-nodes on r 25, corners inside) are covered by the
    limiter's tests, not this one. `inside_mids` also holds table mid-nodes (harmless: 0 under (c)).
- ParaView (pvbatch, /opt/ParaView 5.13.2). In Claude's sandbox pvbatch cannot reach X ("bad X server
  connection"; `--mesa` too): run it unsandboxed with `--force-offscreen-rendering`, e.g.
  `/opt/ParaView/bin/pvbatch --force-offscreen-rendering experiments/occlusion_fill/fill_view.py
  $S/edges_20261203c/press_12_d15_curved/fill_mesh_a/series_press_A --step 12 --origin 0.04 -0.09 61.73
  --normal 1 0 0 --size 2800 2000 --png out.png` (S = SSD stl_dough_24112026). Views on page v52: frame 12 of
  the 15 mm press, run A, :matched beside :curved (mean ratio at 14 points; :matched 4 elements inside out
  (680, 724, 1029, 2181), worst -0.126, worst surface node 5.91 mm; :curved none, worst 0.026, Bézier 0.104,
  2.61 mm); and press_4 run B frame 1 :curved coloured by move_since_0 (max 0.267 mm, inside mid-nodes).
  move_since_0 auto-ranges: compare two runs' images only with the same range. ImageMagick crops keep a page
  offset: `mogrify +repage` before combining.

## 2026-12-03 (night, after 23:20) — The sphere's whole path at 15 mm on the STL field (owner's go: "Render videos, 10 fps")

- **Owner (2026-12-03, night): "First do the complete trajectory of the sphere. With the sphere indenting 15mm."
  Then "Update the sphere as the frame rate of the video. Use the stl of the play dough."** Asked which video: the
  render's videos, 10 fps (rig ZED 15 fps and live 30 Hz were the other choices). The answer started the planned build.
- smear-rendering ce11e9d (indentor-render, not pushed): `make_indentor_run.py` reads STL doughs (Open3D
  `remove_duplicated_vertices`, so the vertices are the OBJ's; NOT "closed", the plan page said so wrongly) and
  `--trajectory-only` (`--dt`, default 0.1) writes only indentor_trajectory.csv via the shared `write_trajectory`.
  The path: SSD `stl_dough_24112026/trajectory_d15_20261203/path/indentor_trajectory.csv`, 197 frames (press top
  1-20, hold 21-25, retract 26-45, move 46-69, +y 70-114, move 115-151, -y 152-196), 106 in contact.
- occlusion-fill f3e1f7a (not pushed): `stl_fill.jl --trajectory=CSV` (`read_trajectory`, `sphere_overlap`,
  `trajectory_steps`, `trajectory_section_frames`). Overlap = r - (field's signed distance at the centre; off the
  grid, the nearest unpressed crossing). The STL field is NOT truncated (max 33.6 mm) and its 5 mm margin puts
  centres off the grid while touching. Check before the runs (`path/check_overlap.jl`, .log): max 0.030 mm from the
  generator's mesh-based overlap (frame 168), contact flag equal on all 197 frames; 0.3 mm shifted controls fail.
  Tables get `phase` (col 2); section cut x = the snapshot's sphere centre (same as top[1] for the straight press).
  Memory: one phi per frame (197 x 1.7 MB), fine under the 8 GB cap.
- field.h5 read in Python (h5py) is (z, y, x) = (73, 76, 79): transpose(2, 1, 0) before indexing with x0
  (HDF5.jl in read_stl_field gives (x, y, z)).
- Runs (one session, 22:08-22:15, saved 4799-node mesh_a, --no-still), per press in run A (contact), full depth =
  first hold frame, residue = after the retract (|phi_unpressed| at the 1510 free nodes = surface_max there):
  - :curved: no fold, Bezier >= 0.100 all frames, worst ratio_14 0.015; full depth worst node 2.02 / 6.97 / 4.74*
    mm; after retract 4.74 / 4.74* / 7.03 mm, nodes > 1 mm 29 / 39 / 50; median 119-127 ms (B 114-116).
    (* = node 448, the top dent, 4.737 mm since frame 42.)
  - :straight: no fold, ratio_14 >= 0.070; after retract 4.80 / 4.80 / 7.79 mm; 79-126 ms (B ~78).
  - :matched: inside out at 14 points from frame 17 (803 element-frames, 57 elements, 220 of them in the moves),
    stops at frame 189 (quadrature); after the top retract 2.54 mm (9 nodes > 1 mm); 204-227 ms (B ~88).
  - Run B every mode: never follows (13.5-14.0 mm off at full depth), back to 0.29 / 0.30 / 0.43 mm after.
- **Finding: the dent stays after each retract with contact.** :curved after the top retract: 29 nodes > 1 mm off
  (8 > 3 mm), worst node 448 at (-3.2, 1.8, 56.8), 4.74 mm under the top, for the rest of the path. Of the 29: 6
  corners at v = 0.5 and 23 mid-nodes; after contact ends none moves > 0.0004 mm a frame (report/residue_v.py).
  The earlier 12-frame straight press ended 1.80 mm. Inferred, not traced: a v = 0.5 node takes its move from
  neighbours already on the surface. Proposed to the owner: a read-only trace at frame 45 first (page decision 1).
- Reviews (Level 1; opencode: Spike timed out, exit 3; code-task-reviewer, resumed after a usage-limit stop): both
  PASS. Generator minor: test 2 cannot catch an ignored `--dt` (default == fixture 0.1); proposed `--dt 0.25`, awaits
  the owner. stl_fill minor (no change): a CSV starting in a hold would list frame 0, never snapshotted.
- Report files: SSD `trajectory_d15_20261203/report/` (press_report.py/.txt, residue.py, residue_v.py, residue.log,
  runs_traj.sh/.log, free_nodes.txt, the ParaView pairs). Page v57 (#path-results).

## 2026-12-03 (before midnight) — The render with each edge mode; the owner's sticking rule planned

- **Owner (2026-12-03, night): "Do render first. And one more thing when the sphere leaves the material after
  indentation assume the material sticks to the indentor returning to the original state".** "Render" = hole-filling
  option C (the cylinder render, plain mesh). The sticking rule is new behaviour: planned on the page, awaits approval.
- occlusion-fill 58f1e7f (not pushed): render_fill.jl `--mesh=DIR` (read a saved step-0 mesh), `--no-conform`,
  `--edges=E`; `read_conform_mesh` (stl_fill.jl) moved to render_fill.jl as `read_saved_mesh(dir, phi, grid;
  elem_size, conform=true)`; stl_fill still conforms. Level 1 (opencode: no Spike model, exit 3; code-task-reviewer):
  PASS, no findings.
- Runs (23:46-23:50, SSD `carreau5_rigid_top_py_my/edges_plain_20261203/<mode>/`, plain mesh fill_text2/mesh, 3322
  nodes / 1905 Tet10, contacts: top 6-19, +y 48-61, -y 102-115, 5 N = 5 mm at k 1 N/mm, depth correction off):
  no fold in any mode/run (14 points, quadrature, Bezier). Median ms: matched 54.8 / 53.2 (A/B), straight 49.1 / 50.3,
  curved 84.6 / 74.6 (A: 28 frames > 100 ms; its first frame 352 ms, A runs first). Candidates inside the sphere
  (A): matched 3; straight 0 + 26 chord mid-nodes; curved 0 + 2. B (contact off): 54 / 14 / 14 inside. Camera fit
  p95 <= 0.030 mm. Half-seen max 594 (matched, mid-nodes counted) / 170 (corners); unseen max 18.
- Residue (report/residue_render.py, touched.py; |phi_step0| at the 1182 free nodes): before any contact 143-151
  nodes are > 0.5 mm off (plain mesh, not conformed), so count against the frame before each contact. After the top
  contact: 0 left in every mode. After +y / -y: 27-43 nodes > 0.5 mm (17-27 > 1 mm); 19-26 of them came within
  0.25 mm of the sphere (touched, up to 2.71 mm off), 6-17 never did (moved by the diffusion, up to 1.95 mm). Run B
  keeps its start count (matched) or +11 / +6 from frame 101 (straight / curved; not traced).
- render_fill's `inside_indentor` column is a COUNT of candidate nodes, not a depth.
- recon_text.h5 `probe_pose` is in metres (sphere centre = translation x 1e3); smearFEM's reader gives mm. Python
  sampling of a PerceptionStep field: origin = grid.x0 - grid.offset * delta (export.jl writes phi.bin + grid.txt;
  checked against `sample_field` to 2e-16).
- Sticking rule plan (page #stick, v61): held = candidates inside or within `touch` 0.25 mm of the indentor at the
  end of a contact step (corners under straight/curved); x0 = positions at contact onset; each step a held node no
  camera matches and not inside the indentor moves toward x0 along the segment as far as the indentor allows
  (0.25 mm samples + bisection, `_inside_probe`), fixed (v = 1) in the diffusion, replacing its probe match; let go at
  x0; pose used with contact on or off; NaN pose = wait. `StickState(; touch)` kept by the caller,
  `volume_update!(...; stick=nothing)`. Owner's choice asked: scope (1) touched only (recommended) or (2) every node
  the contact moved; 9 tests proposed. The dent trace (page decision) would be dropped if the rule is approved.

## 2026-12-04 (night, owner asleep) — The sticking rule built, tested, run; ParaView views for the 8 am meeting

- **Owner (2026-12-04): "the dough sticks to the sphere until it returns to the original state", "complete this
  without my input", "The plan is a go ... create the paraview visualization for the render. I need it for a meeting
  today at 8 am".** Scope (1) (touched nodes), touch 0.25 mm, the nine tests: as planned.
- occlusion-fill 51af5b8 (src/optimization/sticking.jl: `StickState`, `_stick_start!`, `_stick_moves`,
  `_segment_reach`, `_stick_update!`; volume_fill.jl: `_visibility_at` = `_corridor_visibility` + `_probe_matches!`,
  `_inside_probe` returns `distance`, `volume_update!(...; stick)` returns `stick = (; held, released, moved_max)`;
  63 new tests) and 52ff0ca (render_fill/stl_fill `--stick`; fill_view `--range`, `--sphere`). Not pushed.
- TDD change from the plan: a held node back at x0 stays pinned until the contact is over. Let go at once, the
  diffusion lifted it 0.135 mm past x0 while a neighbour was still rising (test 2).
- Checks: volume_fill_test 286/286; Pkg.test 98 571 + the 5 known failures. Mutations 5/5 caught (no moves, rule over
  cameras, touch = inside only, let go at x0, x0 kept), clean copy passes. **Run mutations in a copy** (`git archive
  HEAD | tar -x` + Manifest.toml): the first mutation run, in the worktree, was killed by its timeout and left
  sticking.jl mutated while runs that load the worktree were about to start. Level 1 (opencode: Spike timed out,
  exit 3; code-task-reviewer): PASS, 3 minor: the "inside the probe" filter in `_stick_moves` is reached by no test
  (deleting it leaves the stick tests green); no `:curved` + stick test; KDTree of the probe built 3x per step.
- **Gotcha: write_scene numbers series files from 1, step n is `fill_{n+1}.vtu`.** The 3 Dec SSD report scripts
  (render residue_render.py/touched.py, STL residue.py/residue_v.py) read fill_{n} as step n. Checked with
  check_mapping.py: nodes inside the sphere per step from the files vs run_A.csv `inside_indentor` (0): fixed reading
  0-2 (plain-sphere test vs the run's sampled probe), old reading 11-33 while the sphere goes in. Effect: counts left
  after each contact unchanged except -y matched 29 -> 28; touched split 19-26 -> 14-22 touched (untouched 7-22, worst
  1.97 mm); STL retract-end numbers unchanged (static frames). fill_view.py was always right (picks by time).
- Render runs (SSD `carreau5_rigid_top_py_my/stick_plain_20261204/<mode>/`, plain mesh, --no-conform, run A uses
  contact; depth correction off): no fold in any mode. Held per contact 7-12 corners (straight/curved), 34-49 nodes
  (matched); rule moves <= 1.0 mm/step (the sphere's speed); all let go at steps 20, 62, 116-117. Left > 0.5 mm after
  +y / -y (vs the step before contact; touched in brackets): matched 29 (22) -> 1 (0), 28 (21) -> 1 (0); straight
  27 (14) -> 2 (0), 43 (21) -> 0; curved 29 (15) -> 2 (1), 41 (21) -> 4 (4). Nodes > 0.5 mm from their place before
  the contact (all 3322): +y 84-207 -> 2-8, worst 3.10-3.74 -> 0.97-1.11 mm; top 42-60 -> 0.
- **:curved leaves touched mid-nodes up to 0.91 mm** (node 824 traced): matched on the sphere in contact (v = 1),
  unmatched after, and under owner's D1 keeps its chord offset, which the sphere gave it: ends 0.47 mm from its place.
  The rule holds corners only (as planned). Proposed: restore the offset at contact start (a) or hold mid-nodes (b).
- STL path, 15 mm (SSD `trajectory_d15_20261203/stick_20261204/<mode>/`): where the run gets there, 0 nodes > 0.5 mm
  after every retract (without: curved 43/70/92, straight 44/71/100, matched 20/47/stopped at 189). But **:straight
  folds at step 28 (top retract, element 2673) and :curved at 180 (-y retract, 1255/1897/2203)**; runs stop. Without
  the rule those steps were marginal (ratio_14 0.07 at 27; 0.017-0.043 at 177-181, 2 unresolved at 181). With it the
  held corners move up to 0.9 / 1.6 mm a step (sphere 0.75). Cause inferred, not traced. :matched with the rule runs
  all 196 (14-point folds from 17 as before; without it stopped at 189). Proposed: trace step 28 first, then likely
  cap a held node's move per step at the sphere's move.
- ParaView for the meeting (SSD `stick_plain_20261204/report/`): views.py (cut x = 90 through the sphere centre,
  move_since_0 0-5 mm, rows without/with, -y seen from -x), anim.py (GIFs, 4 fps), compare_state.py ->
  paraview/compare_stick.pvsm (two linked views, sphere as a .vtp time series sphere/sphere.pvd; open with
  `/opt/ParaView/bin/paraview --state=...`; load_state_check.py renders a step from the saved state). ParaView
  gotchas: `GetCell` on the fetched Tet10 grid segfaulted when the file did not exist (my fill_0 bug); a whole
  sphere with opacity hides the cut (only the ring); screenshot fonts scale unless `FontScaling="Do not scale fonts"`.
- Time per frame (:curved, run A, one run each, back to back, quiet machine): median 85.1 ms with the rule, 78.3
  without; but run B (the rule never acts) 83.9 vs 74.5, and 3 Dec's run without it 84.6: the rule's cost is below
  run-to-run spread. Measure it with repeats if it matters.
- Page v64 (1796341959-505d): #stick results on top (views per edge mode, 2 GIFs, the state's screenshot), the plan in
  a closed record; #render-edges table corrected; four new decisions on top (STL folds, :curved mid-nodes, the
  review's two tests, KDTree once per step); the dent-trace decision dropped (the rule acts on those nodes).

## 2026-12-10 — Where the folds come from: replay of all 196 steps, trace at step 20 (Claude Code)

- Owner: "continue with trace_fold", then "replay all steps from zero till end", then both follow-ups. STL path 15 mm, `:curved`, mesh_a, monitor + interior remesh on, no sticking rule (trace_fold ignores `stick`). `trace_fold.jl <...> all` = `replay_all`: one CSV row per step (monitor, remesh, inverted counts, surface normal cosines). Data in the session scratchpad only (replay_all.csv).
- **Step 180 is not where the fold starts:** the elements were already inverted before it (24 of 27 had a negative ratio before the step, the same after). First inverted element: **step 20** (1), 2 at steps 21-27, clean again steps 31-60, persistent from ~99 (11), peak 25 at 173, 18 at the end. Monitor trips on 127 of 196 steps (51 without contact); the remesh leaves unresolved elements on all of them, never zero.
- **The surface does not fold:** no face flips in a step except step 190; faces turned > 45° only at steps 13, 21, 40, 99, 100, 106, 160, 190; smallest cosine at step 20: 0.916.
- **Cause at step 20 (elements 411, 2673):** surface-layer tets, 3 surface corners + 1 interior apex, apex only 0.3-0.6 mm below the face's triangle (edges 5.6-10 mm) already BEFORE the step. The step pushes the three surface corners 0.3-0.8 mm onto the sphere; 2673's apex ends 0.36 mm on the wrong side (inverted). The surface is valid; the layer under it is a sliver.
- **Why the remesh does nothing:** `_remesh_interior` counts a round before it breaks when no node moved; `rounds = 1` means round 1 changed nothing. `_smooth_node!` moves the apex to the mean of its ring (16-17 corners, 8-9 of them surface nodes: target 2.2-3.4 mm TOWARD the surface layer), which lowers the worst corner quality of its 28-30 elements at ω = 1 and 0.5, so it is refused. Pushing the same node 1-2 mm along the face normal INTO the dough raises the worst quality of all its elements from -0.09 / 0.08 to 0.14-0.25 (2673 / 411; diag_remesh_step.jl). So the fold is repairable by interior moves; the smoothing rule is the wrong one for a node under a compressed layer.
- Not done: a better interior move (candidates along the inward surface normal, or maximising the worst quality of the node's elements), then re-run the replay; whether pushing the apex in only moves the sliver one layer down (steps after 20 will show). Awaits the owner's go.

## 2026-12-10 (later) — LP prototype for the interior move (JuMP + HiGHS), replay of all 196 steps (Claude Code)

- Owner: "prototype the LP with JuMP and HiGHS". `experiments/occlusion_fill/lp_untangle.jl`: `lp_move_node!` (maximise the smallest tet height over the node's corner tets, box ±2 mm; corner-tet det is affine in the node, three finite differences give it exactly; kept only if the worst corner mean ratio rises, as `_smooth_node!`), `use_lp_smoothing!()` swaps it in for `smearFEM._smooth_node!` via `Core.eval`. **Gotchas:** (1) JuMP/HiGHS conflict with the package's JSON 0.21 when stacked on its env, so they live in their own env `experiments/occlusion_fill/lp_env` (smearFEM developed + JuMP, HiGHS, CSV, DataFrames, HDF5, NearestNeighbors, Plots, WriteVTK); run with `--project=experiments/occlusion_fill/lp_env`; (2) a method swapped inside the same top-level statement is not seen by the calls in it (world age): the first run silently reproduced the Laplacian numbers; call through `Base.invokelatest`.
- Result (STL path 15 mm, `:curved`, mesh_a, no sticking rule; replay_all, same inputs as the Laplacian run): monitor trips 127 -> 25 steps; steps with an inverted element 126 -> 18; max inverted 25 -> 8; max unresolved 30 -> 10; worst 14-point ratio -0.884 -> -0.626; steps 98-164 fully clean. Still unresolved on 20 steps: 21, 85-97 (max 10 at 90), 165-181 (max 7 at 169). One surface face flips at step 190 as before.
- Time: median 155 ms/step (tripped steps 199, others 149, +~50 ms per tripped step for JuMP); first LP call compiles 3.8 s (step 19), step 2 10 s (all JIT). No baseline timing of the Laplacian run was recorded in the same table; compare before deciding on a low-level HiGHS or own solver.
- Not done: why the 20 steps still fail (kernel empty for the bad elements' interior corners? surface-made?), trace them with trace_fold at steps 21, 90, 169; the LP is not in src/ and not tested; option B untouched.
- **LP trace of steps 21, 90, 169** (`lp_untangle.jl <...> <N> curved`: raw step N on the state the LP built, then `lp_report`: per bad element and interior corner, the LP's best smallest height with the neighbours held, box ±6 mm). Every bad element has at least one interior corner with a valid place (t* > 0): the region is never empty, so fixed connectivity is not ruled out. But the moves are big (1.2-7.6 mm against ~6.7 mm elements) and some margins tiny (node 1946 at step 90: best 0.177 mm for its 40 elements), and a few corners are entangled with broken neighbours (node 1868: now -4.4 mm, best -0.26 mm alone). Surface normals fine (smallest cosine 0.66 at 21, 0.90 at 90, 0.80 at 169; no flips). Not yet looked at: the state AFTER the monitor's LP rounds at those steps (why the loop stops with elements left).
- **Steps 21, 90, 169 with the LP rounds on** (`lp_untangle.jl <...> monitored=N curved`; the monitor and LP on at step N too, then `lp_report` on the elements still bad):
  - Bad before the rounds -> unresolved after: 21: 5 -> 3; **90: 5 -> 10; 169: 2 -> 7: the rounds make it worse there.**
  - **Every unresolved element (20) has a valid straight corner tet** (0.06-0.72); the inversion is at the Tet10's 14 points (corners and mid-edges, not only quadrature). The LP sees only corner tets, so for all of them it reports "nothing to gain" (move 0-0.3 mm) or its move lowers the worst corner mean ratio and is refused.
  - Straightening the element's surface mid-nodes onto their chords makes 19 of 20 valid (= the corner tet value); straightening the interior mid-nodes changes nothing for them (already on chords). **The curved surface mid-nodes (`:curved`) invert them.** Exception: element 327 at step 90, fixed by straightening its interior mid-nodes (an interior mid-node off its chord, which the remesh only straightens next to a corner it moved).
  - Inferred, not traced: the rounds accept corner moves by corner-tet quality, which ignores the curved faces, so moving an apex can invert a neighbouring curved element (90 and 169 got worse).

## 2026-12-10 (afternoon) — Thinning replay; owner picks option 3a (local flips); `improve_slivers!` built (Claude Code)

- **Slivers are made by the press, not by Gmsh:** at t = 0 (mesh_a, conformed) no element is below corner quality 0.35 and the
  thinnest 3-surface-corner tet has apex height / face mean edge 0.33. Thinning replay (`experiments/occlusion_fill/thinning_replay.jl`,
  STL path 15 mm, `:curved`, monitor + Laplacian remesh): contact from step 7, element 411 1.40 -> 0.16 (step 17) -> 0.025 (step 20),
  ~0.1 per step; first tet through the surface at step 20 (2673), at most 3 through, steps 20-30; all back above 0.2 by step 34.
- **Owner (2026-12-10):** option 3 (change connectivity); 3a local flips first, 3b re-tetrahedralise only as fallback; "the internal
  connectivity is not assumed to be constant"; trigger 0.2. Plan `claud_docs/plans/2026-12-10-sliver-flips.md` rev 4 (three Level-1
  opencode rounds: 12, 9, 7 issues, all taken in), page a8a80eab (Sliver fix options), approved "go ahead".
- Library check: no Julia package does tet flips; Mmg (MMG_jll), TetGen, Stellar, Gmsh optimise are global, file-based, linear-tet
  and renumber nodes. Mmg is the 3b candidate.
- Code check: every solver cache is keyed by the mesh/model object (`_VOLUME_SYSTEMS`, `_SQUEEZE_PLATES`, `_SQUEEZE_SYSTEMS`):
  a stale entry after an in-place IEN change gives a BoundsError or a silently wrong K. `mesh_p` is derived once from the P2 corners.
- Built (occlusion-fill 9d5b4b7, 2f8a94e, e83db52, 3cb9f57, a9ca30e; not pushed): `improve_slivers!(mdl; threshold=0.2,
  flip_rounds=3, stick=nothing)` in `src/optimization/sliver_flips.jl`, a separate call after `volume_update!`; observed Tet10 only;
  2-3, 3-2, edge removal (rings 4-7) on interior faces/edges; accept = o·det > 0, same cavity boundary as 6-node faces, cavity volume
  from its boundary faces (`_chain_volume`; cannot fail when the chains match, kept as a round-off check), no duplicate edge, worst
  corner mean ratio rises, exact Bézier check; mid-nodes reused through a global edge map; compaction with `node_map`, `added`,
  `elem_map`; caches dropped; `_TOPOLOGY_CHANGED` makes a Stokes solve refuse a flipped mesh. `write_scene` takes one IEN per step.
  Drivers `--slivers=D`; `_TET_FACES6` is the 6-node face table (`_TET_FACES` in plotting.jl stays corners only).
- Tests: sliver_flips_test.jl 112/112; Pkg.test only the 9 known failures (Aqua 1, fit_model_3d gated 4 + NormalSearchCost 4).
  Mutations 6/6 caught (the boundary one only after T1b; the three cavity checks overlap, any one alone survives). Level-1 code
  review (opencode best-live): 5 minor, fixed in a9ca30e. Test files needing ReadVTK run only through Pkg.test or a scratch env.
- **Result (196 steps, `:curved`, mesh_a): flips fix the through-surface slivers, not the inversions.** Steps with a tet through the
  surface 123 -> 10; steps with an inverted element (14 points) 126 -> 114; thinnest ratio -0.689 -> -0.069; 40 flips (max 5/step),
  up to 9 slivers left; ms median 139 -> 143, p95 198 -> 502. Inferred, not traced: most remaining inversions are the curved
  surface mid-node kind (19 of 20 at steps 21/90/169 this morning).
- **Gotcha: mesh_a and mesh_b's observed.msh are byte-identical**, so the "second Gmsh mesh" check ran the same mesh twice.
  Not run: render_fill.jl / stl_fill.jl end to end, lp_untangle.jl (JuMP env).

## 2026-12-10 (evening) — Remaining inversions with flips on are NOT the curved mid-nodes (Claude Code)

- Owner: "Trace whether the remaining inversions come from the curved mid-nodes." `experiments/occlusion_fill/classify_inversions.jl`
  (2d40bf4, local; `straightened` moved into trace_fold.jl): replay as the `--slivers=0.2`, `:curved`, mesh_a run; every element
  inverted at the 14 points classed A corner tet inverted / B fixed by straightening its surface mid-nodes / C also its interior
  mid-nodes / D none. CSV columns `element` = index at that step, `id` = original element (through elem_map; indices shift after flips).
- 203 element-steps: A 187, B 8 (steps 83, 85, 169-171), C 7, D 1. Fixing every B clears 0 of the 114 steps.
- **One element does it: original element 327** (no boundary face or edge, a corner on the surface): class C at step 83, corner tet
  inverted from step 85 to the end (o·det -11 at 85, -251 at 89, -121 at 197). It is the only inverted element on 86 of the 114 steps.
  Neither the flips (surface-face tets only) nor the interior remesh repairs it. 327 is also this morning's exception (step 90 in the
  LP run, fixed there by straightening an interior mid-node). Not traced: what inverts its corners between steps 83 and 85.
- **Element 327 traced** (`experiments/occlusion_fill/trace_element.jl`, eabc1ff, local; CSV in the session scratchpad trace_327/):
  corner o·det per stage: step 83 start 165 -> fill 121 -> interior remesh 69 (the remesh moved interior corners 1868 0.90 mm, 1946
  1.88 mm and made it inverted at the 14 points through mid 2524); step 84 fill 20 -> remesh 22; **step 85 fill -29** (surface corner
  467 moves ~1.0 mm a step, the sphere's speed; reverting 467 alone makes the corner tet valid), remesh -11; step 86 -65. So it thins
  over steps like the surface slivers, but only one corner is on the surface, so `improve_slivers!` (surface-face tets) never looks at it.
  Afterwards (86, 90, 120) in bad set + unresolved; every Laplacian move of its interior corners (1868, 1946, 2012) is refused (327 is the
  limiting element). A single-corner grid search (±6-7 mm, 1.4 mm steps) finds valid places 2-5 mm away at steps 86 and 120 (best
  worst-of-elements +0.19..+0.27), at step 90 for 2012 (+0.14) but not 1868 (-0.20). Flips touched neighbours at steps 84 and 86, not 327.

## 2026-12-10 (late) — Rev 5: flip trigger over every element by the corner mean ratio (Claude Code)

- Owner: "consider all elements of the domain for the flip trigger"; "can't this be checked by the jacobian?"; "the jacobian should be
  the only metric that measures the mesh quality" (rule now in CLAUDE.md); approved rev 5 ("yes").
- occlusion-fill 2e90690 (local): `_slivers(X, IEN, o, threshold)` over every element on `_corner_quality` (the acceptance measure too),
  worst first; `_best_move` already tried all 4 faces / 6 edges of an interior tet. thinning_replay.jl reports the corner mean ratio
  (`--track=E1,E2`). Tests 141 in sliver_flips_test.jl (T15 interior sliver, T16 the 327 case, T17 trigger == `_corner_quality`;
  T4 assertion and T11 fixture adjusted for the new measure); Pkg.test only the 9 known failures; 2 mutations caught. Level 1
  (opencode best-live, second try; Spike's model drops out of `opencode models` now and then): PASS.
- mesh_a at t = 0: lowest corner mean ratio 0.347, so nothing fires on the clean mesh (the min-height draft flagged 4).
- **196 steps, :curved, mesh_a, --slivers=0.2: steps with an inverted element 114 -> 5** (element-steps A/B/C/D 187/8/7/1 -> 4/1/0/0);
  flips 44 (max 4/step); slivers left max 2; ms median / p95 130 / 480. Element 327 flipped at step 84 (worst 0.81), never inverts.
  Left: 1764 at step 87 (B), 2287 at steps 91-95 (A). Outputs: session scratchpad rev5_runs/. Not run: a second, different Gmsh mesh.

## 2026-12-11: the two inversions left after rev 5, traced (no code change)

`trace_element.jl` (eabc1ff), mesh_a, :curved, --slivers=0.2; logs in the session scratchpad trace_rem/. Both share interior corner 1946, next to surface nodes 463-467 (the 327 hot spot).
- **1810 (index 1764, step 87, class B):** the fill bends its curved surface face over steps 84-87 (worst14 0.71 -> 0.14, corner fine). At step 87 the interior remesh moves 1946 by 2.4 mm for another element, and this one goes to -0.18 at the 14 points (corner 0.54). Cause: `interior_remesh.jl` accepts a move by the worst *corner-tet* quality of the ring, so it cannot see the curved inversion it makes. The next step's fill undoes it.
- **2353 (index 2287, steps 91-95, class A):** the fill moves surface corners 463/466 (~0.6 mm/step), and the corner det J goes 56 -> 43 -> 20 -> -2.7 (steps 88-90). The surface then stops; the 14-point value flickers around 0 with interior mid-node 2142. The Laplacian move of 1946 worsens it (refused); a grid search finds positions 1.5 mm away (ring worst 0.17). The flips accept no move on steps 90-95 (why: not traced).
- Options put to the owner (page a8a80eab #trace): (1) remesh acceptance by the 14 points / Bezier bound (Jacobian rule); (2) remesh optimises the node position (maximise ring worst ratio) instead of only the Laplacian point; (3) trace why the flips refuse 2353.

## 2026-12-11 (later): Gmsh interior remesh built (uncommitted), second dough, graded-mesh trial

- `retetrahedralize_interior!` (src/optimization/gmsh_interior.jl) + `volume_update!(...; remesh=:gmsh, gmsh_threshold=0.2)`,
  shared `_replace_topology!` with the flips; test/gmsh_interior_test.jl 31/31; Pkg.test only the 9 known failures.
  Not committed, no Level-1 review yet. Gmsh in-process 21 ms on mesh_a (TetGen 9 ms but slivers; same time at equal quality).
  After a Gmsh error it finalize/initialize's Gmsh (conflicts with the `_GMSH_INITIALIZED` heap-corruption comment).
- Second dough (dough_20112026.stl): SSD stl_dough_20112026/ (field.h5, mesh_a 4850 nodes, trajectory_d15 199 frames,
  106 contact; defaults of make_indentor_run.py, 24 Nov parameters were not recorded). Inverted steps (none / flips /
  gmsh): 24 Nov 126 / 5 / 29, 20 Nov 185 / 0 / 39. Gmsh leaves only class B (thin tets under curved faces).
- Conform moves on the doughs: median 0.03 mm; the largest 5 % all within 2 mm of the table (the contact rim).
- Graded mesh (4 mm surface -> 10 mm inside, >= 6.667 within 3 mm of the table; scratch template, scratchpad graded/):
  1.5x nodes, worse everywhere: none 185 / 186, flips 24 / 88, gmsh 33 / 43, steps 2-3x slower; the first Gmsh remesh
  grows the interior 1.5x whatever its size cap (sizes extend from the 4 mm surface). Dropped.
- SOFA research report: smear-modules/reports/SOFA Framework fit for smearFEM.md (no replacement; contact baseline at most).

## 2026-12-14 — Force-controlled shear of the top plate (branch `features/force_controlled_shear`)

Source: the owner's handwritten Stokes notes (pages 14–18, "force formulation shear"), reviewed and
rewritten with corrections as `force_controlled_shear.md` (kept outside the repo). Branch made from
`features/volume_update` e0755ff, free of the occlusion-fill code (owner: "we can merge it later").

**Owner decisions:** `cParam` is 3 × n_steps (rows n, t1 = x, t2 = y); separate β_t (top) and β_b
(bottom); one unit response per plate direction (option A); force or velocity control chosen per
direction. Kept meaning (owner: "yes, keep that meaning"): a plain vector `cParam` = normal only, the
plate held tangentially, i.e. today's model. "Zero shear force" is NOT that: it frees the plate.

**Formulation (flat top plate).** Unknowns `[q_f; p; U_n; U_t1; U_t2]`. Rows 1–3 as before. Rows
4–5 are the slip-traction form of the plate's tangential balance,
`-β_t â_tiᵀ M_t C q_f + β_t â_tiᵀ M_t â_ti U_ti = F_ti`, with the mirror column `-β_t Cᵀ M_t â_ti`
in the fluid rows: the matrix stays symmetric (it is the Hessian of one dissipation functional).
t1 and t2 never mix on a flat plate, and `M_t â_n = 0` (P_t n = 0). A curved indentor couples them
through `-β_t ∫ n₁ n₂ dΓ` (not built).

**Code.**
- `scenarios.jl`: `SqueezeFlow.control::Vector{String}` (3), `cParam::Matrix` (3 × n), new
  `β_top` (empty = tied to β). `shear_active(scene)` (exported): a tangential direction is
  force-controlled or has a nonzero velocity.
- `squeeze_system.jl`: `nplate` = 3 under shear, else 1 (the old system, unchanged). The top slip
  and the plate coupling go to `nz_top`, the bottom slip to `nz_btm`; `dKdβ_top`/`dKdβ_btm` share
  `dKdβ`'s pattern. With β_top tied the assembly adds β·nz_slip exactly as before (bit-identical).
  `_prescribe_plate!(sys, d, rhs)` makes direction d velocity-controlled. Cache keyed by nplate.
- `simulate`: one unit response (and its β sensitivities) per driven direction, combined with the
  step's forces/velocities; sensitivities `[η, β]` when tied, `[η, β_top, β]` when separate;
  ∂/∂η by homogeneity, generalized (`_dsol_dη!`). 10th output `plate` (3 × n_steps displacement).
  A force-controlled tangential direction with β_top ≤ 0 throws (nothing holds the plate).
- `stokes_single_step_force` refuses a sheared scene.

**Checks.** Without shear `simulate`'s first seven outputs are bit-identical to e0755ff (force and
velocity control, sensitivities included; compared with a script on a worktree of e0755ff).
`test/squeeze_system_test.jl` 140 (75 + 65 new): the block matrix against the Section 7 system built
from `apply_boundary_conditions`/`assemble_system_A/B`; symmetry; `M_t â_n = 0`; tangential force
balance from the momentum rows (β_b ∫ u_t on the bottom = F_t); stiff slip limit; no slide without
shear force; unit-response combination = one direct solve; homogeneity in (η, β_t, β_b); mixed
control replays the force run in every combination; sensitivities vs finite differences at step 1.

**Finding (pre-existing, not changed):** the surface integrals use 2×2 Gauss points on 9-node Hex2
faces, so the top slip mass matrix is singular (rank 144 of 169 x-dofs on the 6-layer cylinder).
With a stiff top slip the nodal gap between fluid and plate levels off at ~2 % (25 hourglass modes
the slip layer does not see), while the slip traction itself vanishes like 1/β_t. The bottom slip
has always had the same property. 3×3 points would fix it but change every result; for the owner.

**Not done yet:** `fit_model` with the 3-parameter θ (it still sees `[η, β]` without β_top).

## 2026-12-14 (later) — The top plate in the 3D animations

Owner: "the indentor is also in the visuals, in this case the top plate". `plate_frames(X0, top_nodes,
plate; overhang=0.25, thickness=nothing)` (plotting.jl, exported) gives the plate's lower-face centre per
frame (n_steps + 1, from `simulate`'s `plate`), a square half-width (0.5 + overhang) × specimen width and a
thickness (5 % of the width); `animate_fields(...; plate)` → `_animate_3d` draws it as a translucent slab
with dark edges (`_draw_plate!`) and widens the axis limits to hold the plate over the whole run.
`simulate` passes it whenever ANIMATE is on, with or without shear (without shear it only moves down).
The plate follows `plate`, not the top nodes: under slip they trail it.
**Found and fixed:** the side-surface GIF (`Results/images/surface3D_grid.gif`) drew three dots on every
branch since it was added: `surface_pts_3D` holds one point per ROW (nside × 3) and `_animate_3d` reads
one per column. Transposed at the call; `simulate`'s returned `surface_pts_3D` is unchanged.
The 2D camera-projection GIFs do not show the plate (not asked).
Same day, owner: "plot the bottom plate as well". `bottom_plate_frame(X0, bottom_nodes; overhang, thickness)`
(exported): a fixed slab whose upper face is the specimen's bottom face, sized as the top plate; the slabs
carry `below` (top false, bottom true). `animate_fields`/`_animate_3d` take one plate or a vector; `simulate`
passes both.

Same day, owner: "add the plates to the 2D projection GIFs too". `project_contours(...; plate=nothing)`: with
ANIMATE it projects both slabs (`_slab_corners`, `back_project` as the contours, `_hull_2d` silhouette + the
12 edges) per view and frame and `_animate_2d(...; plates_2d)` draws them behind the points. Without `plate`
the top plate follows the top face's height (exact without shear); `write_sim_data` passes simulate's `plate`.
**Forward run with shear (owner asked to see it):** cylinder r 25 h 40, Hex2, η 100, β_b 100, β_t 20, Fn −9.5 N,
Fx 30 N, Fy −15 N, 1 s in 10 steps: plate z −0.827 mm, x 8.82, y −4.41; top face trails the plate by ~0.8/0.4 mm
(slip); bottom face 0.18 mm in x; volume +0.10 %. Squeeze alone with the same slip: z −0.544 mm. Step 1 is identical
with and without shear (−0.05512 mm: decoupled on the symmetric start, M_t â_n = 0); later steps sink up to 2× faster
as the column tilts: coupling through the geometry only.

## 2026-12-14 (later) — verification of the force-controlled shear (branch features/force_controlled_shear)

New tests in test/squeeze_system_test.jl (185 checks, all pass, ~2 min): zero shear [F;0;0] = vector F on the
structured hex (positions 1e-12; ∂/∂β_t + ∂/∂β_b = tied ∂/∂β to 1e-8); energy (F·U = viscous + top slip + bottom slip
dissipation, 1e-10, each > 0); simple shear of a thin block vs U = τ(1/β_t + h/η + 1/β_b) (error first order in h/L:
L/h 4 → 5.2 %, 8 → 2.2 %, extrapolated ~0); 90° rotation and x-mirror of the force map the run (1e-12, sensitivities
1e-10); code paths under shear (repeatable, prediction-only, per-step η/β_top histories = scalars, contour sensitivities
of a 45° view vs FD 1e-5, UMFPACK = Pardiso).
Scripts only (scratch, not kept):
- Tet P2/P1 Gmsh (2555 nodes): FD after step 1 ≤ 1.4e-8 for η, β_t, β_b; mixed-control replays 7e-12; UMFPACK 2e-11.
  Zero shear on this unsymmetric mesh: the free plate slides ≤ 3.9e-6 mm/step (vs 0.0515 sinking), positions 7e-7,
  sensitivities ≤ 7.5e-4 from the plate-held vector run (held vs free plate, a mesh effect).
- Convergence (cylinder r 25 h 40, β_b 100, β_t 20, F = [-9518.61, 30000, -15000], 1 s): mesh ne 4/6/8/10 changes
  z 5.1e-3 / 2.3e-3 / 1.3e-3 mm (order ~1.3), x 2.5e-2 / 9.5e-3 / 4.9e-3; dt 0.2/0.1/0.05/0.025 first order, dt 0.1 is
  ~3.6 % off the extrapolated sinking: the time step dominates the mesh error.
- **Frozen-geometry sensitivities degrade fast under shear** (FD of whole runs, same case, ne 6, dt 0.1), rel. error after
  1 / 10 / 25 steps: no shear η 1e-8 / 1.2 % / 3.2 %, β_t 0.9 % / 2.4 %, β_b 1.7 % / 4.6 %; with shear η 3.5 % / 9.5 %,
  β_t 12 % / 40 %, β_b 3.1 % / 11 %. The tilting column is what the frozen geometry misses. Matters for the 3-parameter
  fit (short windows, or FD / geometry-consistent sensitivities) — owner's decision.
- **Drift explained (2026-12-14, later):** no bug. Decomposition (scratch drift.jl, cylinder shear case, 10 steps):
  each step's ∂v/∂θ inside the run matches one-step FD at that step's deformed shape to ≤ 8e-8; adding ∂v/∂X·S
  (directional FD of node positions) to the recursion S_{k+1} = S_k + dt(∂v/∂θ + ∂v/∂X·S_k) recovers whole-run FD to
  ≤ 2.5e-8. So the error is exactly the frozen-geometry term. Large under shear because (1) the column tilts 22 % in
  1 s and the tilt drives the sinking (η's vertical geometric part 8.3 mm vs 0.18 without shear), (2) under force
  control β_t barely moves the specimen (θ·|∂X/∂θ| η 247, β_b 8.8, β_t 1.9 mm): the plate force fixes the fluid's
  shear stress, β_t mostly sets the plate's slide over the fluid, and the plate position is not in gradList. Thin wide
  block (80×80×10, same stresses, 19 % strain): 1.3 / 4.0 / 0.4 %. Shape data identifies β_t weakly; plate sensitivities
  (already in the solve) would be needed for a fit with the measured plate pose. Write-up: Section 9.9 of the
  formulation document (force_controlled_shear.md, outside the repo).

## 2026-12-14 (late) — exact sensitivities (owner: "Exact shape term"; "test this heavily I need a full report")

- `simulate` adds ∂v/∂X·S each step by default: `src/solver/shape_sensitivity.jl` computes (∂K/∂X·W)x matrix-free
  (volume: δdetJ = detJ trG, δ∇N = −Gᵀ∇N, δ∇v = −∇v G; slip faces: δ|t1×t2| only; top-plate rows −β_t∫s), threaded,
  all parameters in one pass; then one `_lagged_solve!` per parameter on the step's factorization (own extrapolation
  history). `frozen_geometry=true` = the old approximation, bit-identical to 86d9f04 (4 cases, all 10 outputs).
- Checks: shape product vs central FD of assembled K 4.4e-10…2.5e-9; whole-run FD ≤ 1e-7 in 12 cases (hex and Gmsh tet,
  force/velocity/mixed, tied/separate β, bulk viscosity, time-varying forces, 25 steps; frozen 0.7 %…40 %).
- Timing (cloud container, 4 cores, ms/step, none/frozen/exact): hex squeeze 13.2/18.7/30.9, hex shear 46.9/80.9/105.1,
  tet squeeze 11.0/16.7/28.1, tet shear 40.6/82.4/110.7.
- Tests: squeeze_system 260 (new testset "exact sensitivities over a whole run"). Pkg.test 98422/98432: the known
  Aqua(1), fit_model φ_s (4; now η 89, β 6043) and observed-mesh (4) failures, plus the Tet1 cap-area check once
  (2639.9 < 2642.1; passed on a rerun: Gmsh run-to-run variation, no solver involved).
- Assumes flat plates (global tangential directions); the curved indentor needs δP_t too.
- Report: exact_sensitivities_report.{md,pdf} (outside the repo, /home/user in the cloud session).

## 2026-12-15 — three-parameter fit (owner: "Start 3-parameter fit")

- `_set_params!(model, scene, θ)` (smearOptimize.jl) replaces every `model.η = …; scene.β = …` pair in GN, GN-Tikhonov,
  LM and both line searches; `_θ_str` for logs; `_warn_ill_conditioned` uses the weakest slip diagonal; `_val_check`
  bounds every index ≥ 2 as a slip. A 2-parameter θ now EMPTIES `scene.β_top` (before: left as it was).
- Synthetic fits (cylinder r 25 h 40, Hex Q2 ne 6, 1 s at dt 0.1, θ_gt [100, 50, 150] from [70, 80, 110], 3D side
  nodes): noise-free gn/lm recover to ≤ 1.3e-8 (shear 20 N / −10 N, and squeeze only), 6–9 iterations, 4–17 s.
  σ = 0.05 mm, seeds 1–5, lm: shear η ≤ 1.0e-3, β_top 3.1–10 %, β_b 0.5–6.1 %; squeeze only η ≤ 4.4e-3, β_top
  1.9–15 %, β_b 1.6–55 % (seed 4: β_b 233). Hessian κ ~1e4 (raw parameter scales), the fit still converges.
- Tests: fit_model_3d_test.jl new testset (24 checks, ~35 s): gn and lm, shear and squeeze, 2-parameter tie on a
  β_top scene, estimate_window with 3 parameters, a 4-vector throws. tikhonov + stokes_optimization + cost_functions
  93993/93993. The φ_s testset still fails as known (η 89.2, β 6043).

## 2026-12-15 (later) — three-parameter fit on paper-1 style 2D contours (owner: "the 2d contour projection")

Script: scratch `p1_fit3.jl` (not committed). Paper-1 synthetic setup from features/tet_mesh write_gt_stokes/pipeline:
Hex2 cylinder r 25 h 40, truth on Gmsh ne 16 (24717 velocity nodes), F = 9.813e3·0.97, 5 s at dt 0.1, camera
get_camera_matrix(), obj_pose [150, 0, 20], view 0°, contours in pixels (~815 × 700 px), start 0.7·θ_gt, :gn, exact
sensitivities (default). θ = [η, β₂ top, β₁ bottom]; "2p" = the old tied fit started at 0.7·[η, β₁].
- Same mesh (truth and fit ne 6), θ_gt [100, 50, 150]: 3p exact (≤ 4e-10); 2p η 0.24 %, β 80.7 (misspecified).
- Truth ne 16, fit ne 6: slips diverge, also on paper 1's own case [100, 100, 100] with the 2p fit (β 11136, η 1.4 %);
  3p [108, 7381, 8.5]. Cost floor ~12.4. Mesh error of ne 6 dominates the slips; η stays within 1.4–8 %.
  **WRONG DIAGNOSIS, corrected the same day (owner: "this says something is wrong with the gradients"):** the gradients are
  right (analytic = central FD to 1e-6 along the whole fit path, scratch `grad_check.jl`) and the mesh is not the cause.
  The script used the RAW hull points of the ne 16 truth as observations (196 points, gaps up to 73 px along the straight
  sides), so `ClosestPointCost` measured distance to the nearest sparse point: a floor of 13.4 already at t = 0 that more
  bulging lowers, so the cost fell monotonically toward no-slip. Paper 1's code observes `contour_data` = `obs_border_pts`
  = `fit_curve` (cubic spline through the hull points, sampled 1:0.1:len). With that (or any densified contour) the floor is
  0.03 and the truth is the minimum. Noise-free ne 16 → ne 6, θ_gt [100, 100, 100], spline obs: 3p [99.95, 105.1, 107.1],
  2p [99.97, 106.2]. **Synthetic 2D observations must go through `fit_curve`, as paper 1 does.** The ne 16 → ne 10 rows
  above used raw points too and should be rerun.
- Truth ne 16, fit ne 10, θ_gt [100, 50, 150]: noise-free 3p [101.8, 53.3, 160.0] (1.8 / 6.5 / 6.6 %); 2p [102.3, 94.3].
  σ 1 px (3 seeds): 3p η ≤ 0.9 %, β₂ 6.6–11 %, β₁ 1.3–6.6 %; 2p η ≤ 1.5 %, β 87–89. σ 2 px: 3p η ≤ 1.4 %, β₂ 1.5–7 %,
  β₁ 2.1–7 %; 2p β 81–90. Fits 12–16 iterations, ~2 min each (3p), ~1.5 min (2p).

## 2026-12-15 (evening) — paper-1 Class A replicated on paper 1's OWN ground truth (4TU dataset)

Owner: "replicate the experiments on paper 1 with input force [0 0 cparam]" and "download data from
https://data.4tu.nl/datasets/46ad260b-c6ee-4fdc-8b8c-9f13aae55c9b". Only the needed members were pulled out of the zips
with HTTP range requests (scratch `tools/remote_zip.py`; SMEAR_ground_truth.zip is 16.6 GB):
`ground_truth/sim_data/Stokes/force/constant/Hex2_16/cylinder/{1..6}/data/{sim_params.jld2, h.csv,
sim_data/view_1/contour_data/000..050.csv, sim_data/node_points/000.csv}` and paper 1's estimates
`experiments/sim_data/optimization/.../cylinder/{1..6}/Hex2_6/simtime_5.0/noise_*/dt_0.1/gn/view_1/data/{η,β,eta_est,beta_est}.csv`.
Three set-up facts every replication needs (each one alone ruins the fit):
1. **Camera: use `sim_params["camera_matrix"]` = [2396.43 0 1004.29; 0 2405.65 757.03; 0 0 1], NOT `get_camera_matrix()`**
   (that is a generic sensor model, f 2317, centre (1024, 768): 4 % smaller and 20/12 px off). With it the projection of the
   ne 6 model matches paper 1's frames 1–50 to 0.3 px in width; physics agrees (h at 5 s 37.519 vs 37.513).
   Pose: the stored 4×4 and the vector [150, 0, 20] give the same projection.
2. **Skip frame 0: `fit_model(...; outliers=[1])`, as paper 1's pipeline (`outlier_frames = Int[1]`).** Paper 1's GT
   contour at t = 0 is corrupted in all six cases (spline through mis-ordered hull points, loops through the interior; curve
   length / hull perimeter 2.53; frames 1–50 are clean, ratio < 1.05). It costs ~547 and wrecks the relative stop rule.
3. Observations are the dense `fit_curve` spline (1301 points/frame), not raw hull points (see the entry above).
GT mesh is 4096 Hex2 elements, 40953 nodes (today's Gmsh ne 16 is 2832/24717). Forces per case: −8341.05, −9126.09,
−9371.415, −9518.61, −9714.87, −9813.0 (β 0.01, 10, 50, 100, 500, 1000).
Noise-free, fit ne 6, start 0.7·θ_gt, :gn, force [−F; 0; 0] (scratch `p1_4tu.jl`), η / β (2p) vs paper 1's published:
I 99.994 / 0.008 (100.06 / 0.001); II 99.970 / 10.003 (99.97 / 10.007); III 99.763 / 50.98 (99.76 / 51.01);
IV 99.642 / 105.07 (99.64 / 105.15); V 99.491 / 633.97 (99.49 / 634.94); VI 99.496 / 1304.9 (99.49 / 1315.7).
Costs 0.035–0.038 (paper 0.035 on IV). 3p [η, β_top, β_b]: I 99.98 / 0.005 / 0.0001; II 99.97 / 9.99 / 10.02;
III 99.76 / 50.90 / 51.06; IV 99.64 / 104.8 / 105.3; V 99.49 / 625.7 / 637.2; VI 99.50 / 1237.8 / 1326.8.

## 2026-12-15 (night) — paper-1 Class A replication: identity and noisy comparison (owner: "how identical")

Report: `/home/user/paper1_replication_report.md` (outside the repo). Ground truth and paper 1's results from 4TU.
- Noise-free, paper 1's starts (η₀ 70; β₀ 0.7β, or 10 / 50 at the slip limits) and `frozen_geometry=true`: every
  iterate of all 6 cases matches paper 1's saved η.csv / β.csv / cost_iter.csv (η ≤ 7e-10, β ≤ 2e-8, cost ≤ 8e-9
  relative; same iteration counts; start cost to 1e-9). Vector cParam and [−F; 0; 0] bit-identical. Exact
  sensitivities: different path, same end to ≤ 0.1 % in β except VI (1301 vs 1316).
- Noisy (10 draws per cell, σ 0.5–2, my draws): η agrees everywhere. β agrees at σ 0.5 (I–V) and for V at every σ.
  II–IV at σ ≥ 1 are low against paper 1 in all 9 cells (Welch t −2.0…−4.4; like paper 1 at ~1.4σ). Not the
  sensitivities (frozen refit on the same draws: means within 1 %), not the start (same for II–IV), not the noise
  law or θ reuse (paper 1 rebinds θ). Open: paper 1's draws vs an earlier code version for its noisy runs (zip dates:
  4TU answered 429). VI σ 0.5 high (1100 vs 908): likely my start 700 vs paper 1's 50 on a flat cost.
- 3 params: equal slips recovered at σ 0.5; at higher σ β_top low, β_b high (VI σ 2: 133 / 565).
Scripts and CSVs: scratchpad p1_identity.jl/.csv, p1_4tu.jl, p1_4tu_v2.jl (FROZEN, P1START), p1_4tu_noise_{a..d}.csv,
p1_frozen_{a,b}.csv (not committed).

## 2026-12-15 (night) — paper-1 rendered, physical, Classes B–E replicated on the 4TU data (force [−F; 0; 0])

Report: `/home/user/paper1_replication_other_classes.md` (outside the repo). Frozen 2p reproduces paper 1 to ≤ 4e-8
on Classes B (β ≥ 10), C view 0°, D.I (paper's 6 windows), E.I, physical trials 3–5; free-slip β (< 0.1) drifts by round-off
(B1, trials 2, 5); physical trial 1 differs from window 2 (ill-conditioned, 18 iterations). **Paper 1's Class C views
5°–45° used the unrotated contour sensitivities (back_project bug, fixed 2026-10-14):** with the old line restored
(script `OLDGRAD=1`) they match to ≤ 9e-8; corrected fits differ by up to 7 % in η and 15× in β. Class A rendered: close,
not identical (paper used older code, 20-iteration cap; start cost differs 3–4e-4). Exact sensitivities: η within ~1 %
(synthetic), β moves along flat directions; E.I windows 2–5 β 9.4–9.9 (truth 10; paper 0.45–593). 3p: β_top runs high
(thousands), β_b near the 2p value: β_top not identifiable from squeeze-only contours. D.I beyond 30 s diverges (not traced).
Class C rerun (same night, owner's "Rerun Class C views"): heights recomputed as paper 1's pipeline (est_h one bulk run with
per-window estimates; pred_h chained k-1 → k); reproduces paper 1's saved est_h/pred_h to ≤ 3e-9 mm from its own estimates.
Corrected gradient (frozen = paper's method): 15°/30°/45° η error 9.6→8.9, 10.6→9.1, 7.0→4.3 %; est_h error −12…−43 %,
pred_h −10…−31 %; lower cost. 5°: negligible change (window 4 path differs, cost 18.80 vs 18.60). Exact ≈ corrected frozen
(≤ ~1 %). Files: /home/user/paper1_classC_corrected/, report §5 of /home/user/paper1_replication_other_classes.md.
Figures for every paper-1 experiment (same night, owner: "Need plots for all runs replicate all experiments in paper 1"):
`/home/user/paper1_replication_plots/` (A_direct_noisefree, A_noise, A_rendered, B/C/DE/P_windows, height_errors.csv, README).
Heights recomputed as paper 1 (scratch `p1_heights2.jl`) reproduce paper 1's saved est_h/pred_h to ≤ 8e-9 mm for all 18 multi-window runs.
D.II/D.III not replicable: the 4TU appendices zip has only Carreau/2 surface nodes + sim_params, no contours, nothing for Carreau/3.
Class A β_gt is 0.01, 10, 50, 100, 500, 1000 (cases I–VI); the rendered table in the replication report had them shifted, fixed.

## 2026-12-17 (late night) — round-off stop ported to features/force_controlled_shear
- Owner: "Port to shear branch". Cherry-picked bef34ad's code and test (squeeze `_lagged_solve!` + testset "shear near
  no-slip (β 1e8)"), with `_backward_error`/`_ROUNDOFF` moved to elastic_system.jl with the row floor (eps × max row scale)
  and the elastic `_refined_solve!` stop, as on features/probe_node_release ee4064a. No probe code on this branch.
- Tests: squeeze_system 263, linear_elasticity 62, volume_correspondences 11.
## 2026-12-16 — rigid probe of arbitrary shape and its sensitivities (branch features/probe)

Owner: "From the initial look the math looks fine. Once the document is finished start implementing this should go in a
different branch features/probe"; then "Convert all docs to ADT notation and then do the sensitivity".
- Formulation: /home/user/probe_arbitrary_surface.pdf (multiplier form, ADT notation: B = divergence, [A Bᵀ; B 0]).
  The code keeps its own orientation (its B is ADT's Bᵀ). All probe documents in /home/user converted the same day.
- Forward (48d446e): src/solver/probe.jl, probe_system.jl, `simulate_probe`; test/probe_test.jl.
- Sensitivities (src/solver/probe_sensitivity.jl): the shape term from the start (owner's standing "exact" rule). Only
  dz is needed, so one solve per parameter, not three for dZ (the report's eq. dZ): dZ u_p = M0⁻¹(dG u_p - dM0 z).
  dC u_p comes from products (M0 symmetric). The contact derivative uses unit-β_c slip blocks, so β_c = 0 is allowed.
  The moment derivative includes (dX_k - dx_p) × f_k; frozen mode drops every geometric term (also in dM).
- Verification (scratch psens/fd.jl, flat.jl): FD central 1e-5 relative, positions/x_p/u_p/M ≤ 1.5e-7 in force,
  velocity, mixed and 8-step runs; dF under force control ≤ 1e-10 (prescribed); flat probe vs simulate's exact
  sensitivities ≤ 2.6e-9 (squeeze tied, velocity tied, shear, mixed). Frozen vs exact after 8 steps: 0.5–1.5 % in
  positions, 10–25 % in the moment.
- Timing (4 threads, this container): ne 6 (2197 nodes) 170 → 216 ms/step, ne 10 (9261) 1.0 → 1.2 s/step.
- Not done: Basset immersed-sphere test, convergence of C, UMFPACK path and Tet mesh for the probe, contact-set updates.
- Later the same day (owner: "Both" = the extra tests and the probe in fit_model): UMFPACK = Pardiso on a step with the
  geometric terms on (1e-14); Tet P2/P1 Gmsh (2555 nodes): flat probe = simulate 3.5e-12 (positions), 1e-9
  (sensitivities), sphere FD ≤ 2.4e-7; indent_mesh! keeps the worst mean ratio at 0.395. Convergence of C: the contact
  set is quantized to whole faces (see CLAUDE.md); covering the top face, C_zz 19495 → 19470 (ne 4 → 16), fitted order
  1.13 (C_xx 1.35), C_∞ ≈ 19460. Scripts: scratch psens/tet.jl, conv.jl, conv_full.jl.
- The probe in the fits (same day, "Both"): `SqueezeFlow` has a 10th field `probe` (nothing = the top plate) holding a
  `ProbeContact(probe; x_p, faces)` (exported, mutable). `_simulate_contours` and `predict_window` then call
  `_simulate_probe` (= `simulate_probe(...; sensitivities=true)`; μ_list = the probe's vertical displacement per step,
  as the plate's v·dt), which records the end position and faces; `estimate_window` commits them with the mesh
  (`_commit_probe!`: x_p ← end, faces kept), so window k+1 starts with the probe on the committed mesh. `simulate_probe`
  returns `faces`. Noise-free synthetic fits (sphere R 50 at x_p = [1, 0.5, h+47], force [−5000; 800 | −600; −300]):
  3D side nodes, 2 parameters (gn, lm) and 3 (gn, lm) recover θ exactly in 6 iterations (ne 6, 5 steps, 11–12 s);
  2D camera contours (view 0°, 3 parameters, lm) too; two windows of 5 steps = one 10-step run to 2e-14 (mesh, probe,
  force), both windows recover θ. A flat `ProbeContact` fits with the plate's iterates (costs 1e-6, θ 1e-7). Tests:
  probe_test.jl "fits with a probe" (12 checks, ne 4, 3 + 3 steps, ~1 min). Scripts: scratch psens/fitprobe.jl,
  window2.jl.
- Immersed sphere (same day, task "Basset"): the handoff's plan (exact unbounded field on a box, traction on one wall,
  pressure fixed) needs inhomogeneous Dirichlet data and a traction load, neither in ProbeSystem. Done instead in a
  concentric spherical container (R 5, b 25, wall fixed): ψ = sin²θ f, f = A r⁴ + B r² + C r + D/r, f(b) = f'(b) = 0,
  f(R) = −R²/2, η(6AR + 6D/R⁴) = β_c(f'(R)/R + 1), drag −8πηC; matches Haberman (no slip) to 3e-11 and Basset as
  b → ∞. Mesh: test/data/probe/sphere_shell.geo (OCC BooleanDifference, Threshold field h_in → 5 h_in, curved P2
  faces), read with `_get_mesh_data` (groups Top = sphere, Bottom = wall); scene built by hand (C_uc without the wall's
  dofs, q blocks spzeros). C_zz/c − 1 (ℓ_c/R 0, 0.1, 1, ∞): h 2.0 (2941 nodes) 1.39e-2, 8.5e-3, 5.8e-3, 9.0e-3; 1.4
  (7601) 3.84e-3, 2.47e-3, 1.63e-3, 2.39e-3; 1.0 (18553) 1.13e-3, 7.4e-4, 5.1e-4, 7.3e-4; 0.7 (50193) 3.08e-4,
  1.99e-4, 1.29e-4, 1.90e-4: order ~3.6, always positive. The closed container leaves the pressure constant free but
  the matrix is not singular (∫N_a n dΓ ∦ n_a on the discrete surface): Pardiso = UMFPACK on C to 1.4e-11, same mean
  pressure, residuals ≤ 1.4e-12; no pin. Test "immersed sphere" (13 checks, h 2 and 1.4, ~35 s, Gmsh API path as on
  CI: no CLI in this container). Report appendix C.2 updated ("As implemented"). Scripts: scratch basset/.

## 2026-12-17 — contact set from the probe's level set (branch features/probe; owner: "negative sdf point projected on the surface of the probe and force applied", "every iteration", "read notes on volume update with surface fill", "review it critically")

- Plan with the fill lessons, the design, a 15-item critical review and the measured results:
  `claud_docs/plans/2026-12-17-probe-contact-update.md` (Section 6 = what was built and measured).
- Before (fixed face set): contact nodes drift OUT by 2.6e-5–1.6e-4 mm over 30 steps; nodes off the faces go IN
  (ellipsoid 19 nodes from step 1, up to 1.95 mm by step 30; R 16.7 20 nodes, 0.18 mm); R 16.7 at 2 mm refused ("no
  contact face", footprint < one face).
- Built: fixed pattern with one λ per candidate (inactive: λλ = 1, couplings 0, G row 0), `_update_contact!` after each
  Euler move (join at φ/|∇φ| < −1e-9 L, project every active node, `_closest_point` J into dX, re-analyse on growth),
  non-candidate inside → error, `_check_folds`. Bilateral, no release (owner's fill rule "sticks … until it returns" is
  NOT built here). `contact_update=false` restores the fixed set exactly.
- Fold-rule gotcha: the structured cylinder generator's Hex27 corner elements (2·ne²) have det J < 0 along one vertical
  corner edge of nodes before any motion (min/max −0.09; element 186 at ne 6: −0.52 at points 3, 12, 21). A ratio test
  fired at step 30 of the R 50 run. Rule kept: only points with the element's sign at the start count.
- Mesh bug found by the side-face test: `_get_gmsh_cylinder` read the "Lateral" group and never stored it, so
  `IEN_sides` was the constructor default `Matrix{Int}(undef, 4, 1)` (garbage) on every cylinder. Fixed (stored; default
  0 × 0). Only the probe reads `IEN_sides`. `MeshgridCuboid` has front/back/left/right instead; the pool reads those.
- Numbers (ne 6, dt 0.1): no node inside in any update run; R 16.7 at 12 kN: 12 + 8 nodes join at steps 17–18, |u_z|
  1.56 → 1.28 mm/s once, < 1 %/step otherwise (no sawtooth); FD with 7 entries (ellipsoid, mixed control) ≤ 4e-7,
  same history at ±ε; two windows = one run 1e-12; flat probe on = off 1e-12; Gmsh Tet side area 2πrh to 1e-3; 6 mm
  sphere 2 mm into the wall: 1 → 6 nodes, M = 0; force control from one touching node refused (C singular).
- Volume: R 16.7 −1.14e-2 % with the update vs −8.0e-4 % without; ellipsoid −1.10e-2 % vs −5.5e-3 %.
- Scripts: scratch contact/ (smoke.jl, fd_entry.jl, saw.jl, saw2.jl, side.jl, fold186.jl, startdet.jl).

## 2026-12-17 (later) — signs of the contact multipliers λ (owner: "check the lambda signs", "be critical … if this is the real cause")

- Hex27 runs (sphere R 50/R 16.7 with rings joining, ellipsoid sliding, sideways force, flat): no tensile λ in any step.
  Tet10 runs (Gmsh ne 6): λ > 0 at 12–15 % of contact node-steps, ALL at face vertex nodes (never mid-nodes), every step,
  the same nodes: flat probe up to 0.1× median |λ| (0.8 % of the force), sphere R 50 up to 0.6–0.7×.
- First explanation (3-point edge-midpoint surface rule: vertex shape functions vanish at all its points, so the slip
  mass has zero vertex rows) was WRONG as the cause. Checks (scratch lamsign/cause.jl, where.jl): (1) an exact 6-point
  (Dunavant degree 4) surface rule leaves them (flat 364–400 node-steps vs 370–390; sphere 70–110 vs 85–110); (2) at
  β_c = β_b = 1 (slip negligible) they are there too (370); (3) slip acts only through β P̂ M P̂, tangential, so it
  adds nothing to the normal reaction. Cause: λ_k is a consistent NODAL force, and on a 6-node triangle a smooth pressure
  gives the vertex nodes ∫p N_vertex = (A/180)(6p₁ − p₂ − p₃ − 4p_m23) per face, exactly 0 for uniform p (∫N_vertex = 0
  exactly; the 3-point rule gets this right), either sign otherwise. 9-node quads have ∫N_corner = A/36 > 0, hence no
  tensile λ on Hex. (Known for contact with quadratic tets in general; Abaqus' C3D10M exists for it — background
  knowledge, not checked here.)
- Recovered pressure p = M⁻¹λ with an exactly integrated face mass (6-point rule, computed outside the solver):
  flat probe compressive at every node in every step (0 of 2690). Sphere R 50 (footprint ~2 elements across, 14 of 71
  contact nodes in no full face): tensile at 4–9 outer nodes (ρ/ρmax 0.54–0.80) up to +5× median, the SAME nodes with
  a straight push and with sliding, so not trailing-edge separation. NOT settled between (a) a recovery artefact where
  the contact edge cuts faces and (b) real edge tension because the bilateral set (from indent_mesh!, never released)
  is larger than the compressive footprint (adhesive/JKR-like edge). Hex R 50 runs show no tensile λ (argues for a),
  but their footprint differs. Discriminating tests not run: refine ne 6 → 10/16; traction from −p n + 2η ε(u)n
  evaluated on the contact faces instead of M⁻¹λ.
- Consequences: a release rule must not use raw λ_k on Tet meshes; M⁻¹λ fixes the sign where whole faces are in
  contact but not at a contact edge resolved by few elements. The rank-deficient slip mass (Tet vertex rows zero; Hex
  2×2 on 9 nodes) is a separate, real defect of the slip term; it changes the solution somewhat at high β (tensile
  count 390 → 310 at β 1e4) and its effect on results is unmeasured.
- Owner, 2026-12-17: the release rule is NOT the focus; it goes on a separate branch later. Scenarios are designed so
  that release does not matter (contact set only grows: push in, no retraction or lift-off phase). The sphere
  edge-tension tests (refinement, stress-based traction) are parked with it.

## 2026-12-17: squeeze flow with the top plate as a level-set probe (contact picked at t = 0, fixed)

Owner: "instead of assigning the contact boundary on the top at t=0 use the level set approach to assign the contact.
Do not update the contact afterwards", 5 s, dt aligned with TFEM (2.5e-3, 2000 steps), height and free surface as in
forward_convergence.jl. Script `experiments/stokes/levelset_contact_squeeze.jl` (plan page e90cdb32): A = `simulate`
(plate, contact = IEN_top), B = `simulate_probe(..., FlatProbe(); contact_update=false)` with no faces/nodes given, so
the start set is every candidate with |φ|/|∇φ| ≤ 1e-9 L; both on the Gmsh Tet P2/P1 cylinder nz 6 (r 25, h 40),
η = β = 100, F = 9518.61, constant viscosity; compared with each other at every step and with TFEM (h every step,
r(z) at its 21 `free_curve` instants, `get_r`/`get_r_curves` of forward_convergence.jl).
Results (SSD `Data/experiments/sim_data/levelset_contact_squeeze/Tet2_nz6/`, 8.4 GB, mostly VTK and per-step CSVs):
- Level-set start set = the top-face nodes exactly (269 = 269, none only on one side): rim nodes are on φ = 0 but no
  side face has all its nodes there, so the contact faces are the top faces.
- B vs A: δh ≤ 9.8e-13, δr ≤ 3.1e-13, largest node distance at 5 s 3.0e-11 mm (round-off).
- vs TFEM at 5 s: δh 4.277e-4, δr 6.290e-4, identical for A and B; h 37.51 mm (TFEM).
- Time: plate 48 ms/step, level-set probe 52 ms/step (2000 steps each, VTK writing excluded).
Gotcha: get_r at t = 0 gives r = R at every level, so an r(z) plot there zooms into round-off; the plots use 1.25/2.5/5 s.
## 2026-12-17 (afternoon) — surface quadrature verified; node release on `features/probe_node_release`

### Surface rule (owner: "The 3-point surface rule is still a real defect ultrathink verify this")
Scripts: scratch `quadver/` (lib.jl swaps `get_surface_basis_functions` for an exact rule: Tri Dunavant 6-point,
Quad 3×3; rank.jl; sim.jl = one force step of `simulate`, r 25, h 40, η 100, F −9518.61, β_top = β).
- Theory: Ciarlet's quadrature condition for P_k / Q_k is exactness on P_{2k-2} = P_2; both the Tri 3-point (edge
  midpoints) and the Quad 2×2 rule meet it, so at FIXED β the energy-norm order is not lost (the slip term only has to
  stay positive on the viscous kernel, the in-plane rigid modes, and it does). The defect is β-robustness.
- Global rank of the assembled scalar slip mass (top and bottom faces): Tet10 Gmsh ne 4/6/10: null space 41/74/179 =
  EVERY face-vertex node (null-space weight 1.00 on vertices), exact rule: none. Hex27 structured ne 4/6/10: null 17/25/41
  = nodes − 4·faces = 4ne+1, spread over corners/edges (centres 0.08); exact rule: none. No negative eigenvalues.
- No-slip limit β = 1e8: bottom vertex u_t RMS / side u_r: Tet code rule 0.20, 0.15, 0.11, 0.093, 0.075, 0.065
  (ne 4…14; ~h^0.9), exact 8e-7; Hex code 0.040 → 0.0078 (ne 4…12), exact 5e-7. Mid nodes stick with either rule.
- Code vs exact rule, plate velocity U (side u_r), Tet: β 1: ≤ 8e-6 (6e-5). β 100: 1.1e-3 → 1.0e-5 (6e-3 → 4e-4),
  ~h^2.5, below the discretization error. β 1e4: 1.4e-2, 9.3e-3, 6.5e-3, 5.1e-3, 3.9e-3, 3.3e-3 (3.5e-2 → 7.2e-3),
  ~h^1.2, still falling; β 1e8 alike. Hex: ≤ 2.3e-3 (6.6e-3) at β 100, ≤ 1.1e-3 (4.1e-3) at 1e4 (slow decay),
  7e-4 → 8e-5 (h²) at 1e8; both Hex families extrapolate to the same limits (1e-4 in U).
- Caveat that matters for a fix: on COARSE Tet meshes at high β the code rule is CLOSER to the fine exact reference
  (ne 6, β 1e4: U 0.22 % vs 1.1 %; u_r 1.3 % vs 3.4 %): the free vertices offset the coarse mesh's no-slip stiffness.
  Switching to the exact rule fixes the no-slip limit and the order but makes ne ≤ 10 Tet results move by ~1 % at high β.
  The two Tet families' 3-level extrapolations differ by 0.2 % (non-nested Gmsh meshes: unreliable), so it is not
  proven that the code rule converges to the same limit; the difference was still falling at ne 14.
- Not changed: one line in `get_surface_basis_functions` (Tri 6, Quad 3) would do it, but it moves every result
  (owner's decision). `get_quadrature(:Tri, 6)` now exists (added on features/probe_node_release).

### Node release (owner: "put the code for release rule in to features/probe_node_release")
Branch from `features/level_set_contact` dba8366. Design (mine, documented in the docstring; owner said not the focus):
lagged like joins; criterion = recovered pressure, not λ_k; release_tol relative to max|p| (0.05); released nodes are
not projected and cannot rejoin in the same update; set change → `_reanalyse!` (a 0 → 1 diagonal as well).
Measured (scratch `release/`): Hex flat and sphere R50, push 3 / pull 3 (velocity): no release on the push, all nodes
(169 / 81) at the first pull step, then F = 0 and v = 0 exactly. Tet flat: 39 vertex λ > 0 each push step, 0 released;
the pull releases all 269 (230 had λ > 0). Tet sphere R50 straight push, tol 1e-6: 1 node released per step from step 4
with 5 rejoins (chatter); tol 0.01 every other step; tol ≥ 0.05 none (also sliding [x 0.3, y −0.1]). F_z changed 0.2 %
(straight) and 0.8 % (sliding) with tol 1e-6. Hex: never released on a push. Stokes is instantaneous: reversing u_p
flips every traction, so a pure pull releases the whole set in one step; partial release needs a mixed motion.
Tests "node release" (56): exact face mass (area, SPD, ∫N_vertex = 0 on a straight Tri6 face: rim faces are curved in
plane, ∫N_vertex ≈ ±0.003 A there), uniform/linear p recovered to 1e-12 (Hex top), pull/push on Hex flat and sphere,
force control after letting go throws, Tet vertex λ do not release, default tol keeps the Tet sphere push clean, FD with
a release (ellipsoid, all 3 θ, ≤ 1e-5, same history at ±ε), two windows = one run split before and after the release
(model rebuilt per split: `update_model!` moves the reset state). Full probe file 388/388 (3m37s), fem_test 13/13.

## 2026-12-17 (evening) — surface rule decided by testing: keep Tri 3-point / Quad 2×2
Owner: "decide the best approach by testing". Scratch `quadver/` run10.jl (10 force steps, F −9518.61, observables:
compression 40 − h_end and the side profile r(ζ) − 25 by degree-6 least squares at 16 levels), shear.jl (one step,
F = [−9518.61, 3000, 0]: U_n, U_t), analyse10.jl / robust.jl / an8.jl / anshear.jl. Reference: per-rule Richardson
limit from the three finest meshes (Tet ne 14/18/22, Hex 10/12/16), error vs their mean; the ranking was also checked
against each rule's own limit (same result). Tet limits of the two rules agree to 4e-4 (compression, β 1e4), 1e-3
(β 1e8), 5e-3 (bulge): both converge to the same answer.
Relative errors, code / exact rule:
- Tet compression β 1e4: ne 4 1.2e-2/2.6e-2, ne 6 8.4e-3/1.8e-2, ne 10 4.4e-3/9.6e-3, ne 14 2.7e-3/6.0e-3,
  ne 22 1.3e-3/3.0e-3; bulge ne 6 1.8e-2/3.1e-2, ne 22 7.4e-3/9.5e-3. β 1e8 alike (bulge ne 22 8.9e-3/9.7e-3: the
  exact rule converges faster in the bulge and would cross beyond ne ~25). β 100: compression equal, bulge exact
  slightly better from ne 6 (8.8e-3/8.7e-3 at ne 6, 2.5e-3/2.2e-3 at ne 22).
- Tet shear β 1e4: U_t ne 6 7.0e-3/1.8e-2, ne 22 4.6e-4/2.2e-3; U_n alike; β 100 equal (≤ 10 %).
- Hex (structured, first order from the rim): code ≤ exact everywhere, differences ≤ 30 % of the error.
Decision: keep the current rule (no code change). Why it wins: the rank-deficient slip mass relaxes the coarse mesh's
over-stiff (locking-like) no-slip, like reduced integration; the free vertex slip at β → ∞ is a local artefact.
Separate finding: with a tangential plate force, `simulate` fails at β = 1e8 with EITHER rule ("lagged solve did not
converge", refinement residual ~1e-8 > 1e-9; Tet ne 4 and 6); β = 1e6 works. Penalty conditioning, not the rule.

## 2026-12-17 (night) — shear failure at β 1e8 fixed (owner: "fix the shear failure at β 1e8")
Diagnosis (scratch quadver/diag8.jl, Tet ne 4, F [−9518.61, 3000, 0]): after the direct solve and 5 refinement rounds
‖r‖/‖b‖ oscillates 1.5e-9 … 4.5e-8 for the plate unit loads, while the normwise backward error is ~1e-19 and the
componentwise ~5e-16: the solve is backward stable, the stopping test (‖r‖ ≤ 1e-9 ‖b‖) is unreachable (K diagonal
6.4e2 … 2.0e11). Not the surface rule (failed with the exact rule too), not Pardiso scaling (iparm 11/13 already on).
Fix: `_backward_error` in squeeze_system.jl; `_lagged_solve!` treats z (w) as converged when the residual test passes
OR ω ≤ 64 eps (only evaluated when the residual test fails). Results (fix8.jl, 3 steps): Hex/Tet ne 4/6, β 1e4 … 1e12
all run; U_n, U_t at 1e7 and 1e8 equal to ≤ 1e-7; 1e12 drifts 2e-4 in U_t (round-off); max |dX/dβ| falls 100× per
decade (∝ 1/β², the slip-length limit). squeeze_system 263/263, stokes 3770/3770. `_probe_solve!` stops after
max_rounds without error and `_refined_solve!` (elastic) was not changed.

## 2026-12-17 (late night) — the round-off stop in the probe and elastic loops (features/probe_node_release)
- Owner: "yes" to testing both other refinement loops at β 1e8 and giving them the same stop.
- Measured (flat probe, shear cp [-9518.61, 3000, 0], force, β = β_top): Hex β 1e8 stalls at rel. residual 5.3e-10
  (tol 1e-12), 5 rounds, returned silently; Tet reaches 1e-12. Elastic `simulate` (Hex ne 3, force and displacement,
  sensitivities) runs at β 0.5 … 1e12 without a stall.
- Oettli-Prager ω read 1.0 in every probe solve, even converged ones: rows with one off-diagonal entry pin an unknown to
  zero, so (|K||x|+|b|)_i equals |r_i| ~ 1e-17. Fix: floor each row's scale at eps × max scale (rows far below it are
  measured normwise). Loosens the squeeze test only, so its runs stay as before.
- `_backward_error`/`_ROUNDOFF` moved to elastic_system.jl (shared helpers there). Probe loop: stop on residual OR ω ≤
  64 eps, else throw "probe solve did not converge" after max_rounds (was silent). Elastic: `while r > tol·nb && ω > 64 eps`.
- After: probe Hex/Tet β 1e4 … 1e12 all run; U at 1e7 vs 1e8 agree to 5e-7; 1e12 drifts ~1e-3 in U_x (as squeeze 2e-4).
- Tests: linear_elasticity 62, probe 391 (new "shear near no-slip (β 1e8)", 3), squeeze_system 263.

## 2026-12-17 (late): flat probe vs top plate, paper-1 slips, force [c, c, c]
Script `/home/user/flat_probe_vs_plate/compare.jl ne out.csv 1 βs [fixed]` (not committed). 50 steps, relative diffs:
ne 6, all six β (0.01-1000): pos ≤ 1.2e-10, vel ≤ 1.4e-10, F ≤ 1e-12, dX/dη ≤ 1.9e-7, dX/dβ ≤ 1.8e-8 (169 nodes).
ne 16 (1089 nodes): β 0.01, 10 with the contact update ≤ 1.2e-10; β 50-1000 FAIL with the update: side nodes join the
contact (structured MeshgridCylinder has no IEN_sides, so they carry the normal constraint without slip) and element
4096 folds at steps 37-49. With `contact_update=false` (the plate's fixed set): pos ≤ 1.9e-10 (≤ 1.9e-8 mm), vel
≤ 1.1e-10, F ≤ 3.1e-12, dX/dη ≤ 8.5e-10, dX/dβ ≤ 2.8e-8. ~280 s per run for each solver.

## 2026-12-17 (night): structured side faces; the ne 16 fold is not a contact problem
- Owner: "add side faces to the structured cylinder too". `_cuboid_side_faces` (mesh_structured.jl) builds the cube
  grid's four lateral face sets in IEN_top's node order, wound outward; `_meshgrid_cylinder` passes them as
  `IEN_sides` ((p+1)^2 × 4ne^2; checked: r = 25 to 4e-15, 64/64, 36/36, 144/144 outward for ne 4/3/6, p 2/1/2).
  Probe tests 391/391 (the release recovery test drops the side faces explicitly, as it assumed). a2e4751.
- The fold was NOT caused by missing side faces: the structured mesh with side faces folds element 4096 at steps 37
  (β 1000) and 49 (β 50) exactly as before; the Gmsh cylinder (side faces since 5094d5f) folds at β 100/500/1000
  (steps 40-48), passes β 50 (1.4e-10 vs the plate, 749 contact nodes).
- Diagnostic (scratchpad fold/fold.jl, ne 16 β 1000, 36 steps): NO node joins the contact before the fold
  (njoin 0, projection 0 every step), the probe run is the plate run. det J at element 4096's top corner node
  (check point 21 = (1, -1, 1)) falls linearly 0.99 → 0.014 of its start value by step 36, while the side nodes
  rise to 0.03 mm below the plate: the side surface rolls onto the plate under the tangential force (c ≈ 9.8e3 in
  x and y, as large as paper 1's vertical one) and the rim corner element flattens. The plate solver has no fold
  check and goes on with an inverted element; the probe throws. The fixed-contact runs (no fold check) agree with
  the plate to 1.9e-10 over all 50 steps, inverted element included.
- So: Lagrangian mesh limit of the scenario (rollover at the rim), not a contact-set bug. Needs a smaller tangential
  force, a shorter run, or remeshing; not decided (owner).
- Owner: "Smaller sideways force". compare.jl takes TSCALE (sideways rows x, y = TSCALE × c; vertical stays paper 1's
  -F_ext(β)). TSCALE 0.5, ne 16 structured (side faces), contact update on, sensitivities on, 50 steps: all six β
  run through, no fold, no side node joins (1089 = top nodes). Probe vs plate: positions ≤ 2.5e-10 (≤ 2.1e-8 mm),
  velocity ≤ 9.1e-11, force ≤ 1.9e-12, dX/dη ≤ 6.5e-8, dX/dβ ≤ 5.1e-8. Travel x = y ≈ -6.3 … -8.2 mm, z ≈ -2.8 mm
  (β ≥ 10); β 0.01 slides 2059 mm (almost free slip: nothing resists the sideways force). 180-300 s plate, 240-350 s
  probe. Results: /home/user/flat_probe_vs_plate/ne16_t05.csv.

## 2026-12-17 (later): step 2 of the flat-probe ladder, paper-1 slips, growing contact set

Owner: test systematically, flat probe first, then curved; plate runs from `single_simulation.jl` under paper 1's slips;
dt 0.1; 20 s ("might make sense"), fixed set first; then the update. `single_simulation.jl paper1_slip [T]` (new;
`PAPER1_SLIP` = paper 1's six (β, F), the cylinder `const_vel` takes β, F_ext, sim_time, t_steps, filepath keywords, old
defaults) writes `sim_experiments/.../force/constant/paper1_slip/Tet2_nz6/simtime_<T>/beta_<β>/`.
`levelset_contact_squeeze.jl [--simtime=T] [--fixed] [--force]` rebuilds each case from the plate run's sim_params and
writes `experiments/sim_data/levelset_contact_squeeze/Tet2_nz6/paper1_slip/simtime_<T>/beta_<β>/{levelset,comparison}_
{update,fixed}` + `summary_<update|fixed>.csv`; per step: δh, δr, largest node distance, contact count, projection, each
run's highest non-contact node minus the plate ("clearance"). Step 1's folders were renamed `levelset_fixed`,
`comparison_fixed`. The stopped 5 s plate runs (β 0.01, 10) are in ~/to_delete.
- 20 s, fixed and update (identical: no node joins): B vs A δh ≤ 5.9e-11, δr ≤ 6.4e-9 (β 0.01), node distance ≤ 2.8e-9 mm;
  h(20 s) 31.2-31.8 mm (78-79 %); closest non-contact node 1.39 (β 1000) … 1.82 mm (β 0.01) below the plate: low slip
  bulges toward the plate. β 100 vs TFEM at 5 s with dt 0.1: δh 3.44e-4 (4.28e-4 at dt 2.5e-3: part of the TFEM gap is
  time error and partly cancels), δr 6.25e-4, A = B to 9 digits.
- 60 s (β 500, 1000): plate and fixed set agree (≤ 2.4e-9 mm) and let nodes THROUGH the plate: first at 56.9 s
  (β 500, h 23.18) and 54.9 s (β 1000, h 23.44); +0.107 / +0.181 mm at 60 s. The update run STOPS at β 500 step 429
  (42.9 s): `_check_folds` "element 1375 folded … check point 3". The plate and fixed runs invert there at the same step,
  element and point (fold_scan, 14-point check); β 1000 from 41.0 s. Element 1375 is the rim tet (three corners on the
  top face, the fourth at r 29.5 on the bulge below); point 3 = corner node 8 (r 27.2, on the top face). Through 60 s
  every inversion is at nodes (47 points / 35 elements β 500, 61 / 39 β 1000), NONE at the 4 quadrature points: by the
  owner's definition no fold. The probe's check (10 nodes + 4 Gauss points) is stricter than "fold" and stops the run
  ~12-14 s before any node reaches the plate. Decision for the owner: check quadrature points only (node-only
  inversions counted), or a finer mesh at the rim.

## 2026-12-17 (evening): the probe's fold check = the owner's fold; nodes join on the 60 s low-slip squeeze

Owner: "go with a" (stop only on a fold in the owner's sense, count node-only inversions), and: when J < 0 the rule
should be remesh. `_check_folds` (probe_system.jl) now throws only on det J changing sign at a quadrature point
(`_fold_check_nodes(shape, order)`: Tet10 points 11-14 of `_fold_check_gradients`, Hex27 28-35, P1 tet its one
point) or a non-finite node; elements inverted at a node only are counted and `simulate_probe` returns
`node_inversions` per step (elements next to the contact; 0 without the update). Test "fold check: a Tet10 inverted
at a corner only" moves a mid-node past the quarter point (det J < 0 at the corner, Gauss points > 0). Probe tests
328/339: the 11 failures are the immersed-sphere drag checks (lines 657-664), which fail the same way on a clean
export of HEAD (321/332): pre-existing on this machine; the notes say they passed elsewhere (sphere_shell.geo meshed
by the system Gmsh 4.12 here, gmsh_jll 4.15 there: inferred, not checked).
60 s, β 500 / 1000, contact update on (levelset_contact_squeeze.jl --simtime=60.0):
- Node-only inversions from 42.9 / 41.0 s (rim elements), 17 / 19 elements at 60 s; no fold.
- Nodes join from 57.0 / 55.0 s (plate run's first crossing 56.9 / 54.9 s): 269 -> 274 / 277; projections <= 2.9e-3 mm
  (a node joins the step after it enters); joined nodes 625, 645, 790, 955, 1123 (+629, 959, 1121 at β 1000).
- No node off the contact set above the plate (clearance max -0.000 mm); the plate run's go through by 0.107 / 0.181.
- B vs A at 60 s: δh 7.2e-5 / 1.7e-4 (h 22.687 vs 22.686, 22.610 vs 22.607), δr 1.5e-4 / 1.8e-3 at the end (max
  2.4e-3 / 3.3e-3), largest node distance 0.105 / 0.178 mm, i.e. the plate run's penetration. Before the first join
  B = A to round-off.
- Gotcha fixed in the script: the level-set run's clearance must leave out the contact set OF THAT STEP
  (`contact_joined_after.csv`), not the final set, or it follows the next-highest node before the joins.
Remesh (owner's rule): trigger on node-only inversions or a Jacobian floor, before a fold. occlusion-fill has the
monitor (`_bad_elements`: 14-point inversion or mean ratio < floor) and two remeshers (interior smoothing, Gmsh
re-tetrahedralisation), fill path only; the rim tet 1375 has all four corners on the boundary, which neither moves.
Forward-model remesh = the separate plan the owner asked for on 2026-12-15; not started.
- GIFs (2026-12-17, owner: "3x faster", "can't see the contact points updating", "make it play in 10 s"):
  `contact_gif`/`contact_gifs` (0a18299) draw the boundary edges, both plates, the start set (orange) and the joined
  nodes (red, larger) in a 3D view and from above; title t, contact count, node-only inversions. 10 s per run:
  20 fps, every 3rd step (201 frames, 10.05 s by ffprobe). GIF delays are whole hundredths of a second and many
  players slow delays < 2 down to 10, so speed comes from striding frames, not from fps. Files:
  `.../paper1_slip/simtime_60.0/beta_{500.0,1000.0}/comparison_update/contact.gif` (7.3-7.5 MB). The plate runs'
  own GIFs (write_sim_data) play at 10 fps = real time at dt 0.1 (3D) and 5 fps (2D camera view).

## 2026-12-17 (night): faster GIFs of `simulate`; contact.pvd for ParaView

- **GIFs were the slow part of long runs**, not the solver: an 80 s plate run (800 steps) solved in ~30 s and took
  ~18 min for its four GIFs. `dpi=:400` on every animation series made each frame ~2000 x 2000 px (0.44 s/frame,
  49-114 MB per GIF), one frame per step. Owner's go: `dpi` dropped from the animation series (500 x 500 px,
  ~0.13 s/frame measured alone) and `animate_fields(...; max_frames=200)` (`_gif_frames`: stride ceil(n/200), last
  step kept, fps raised so a strided GIF plays ~10 s; runs <= 200 steps unchanged). 5 s at dt 2.5e-3 (2001 steps):
  183 frames, 10.2 s, 2-4 MB, all four GIFs in 80 s. Static plots (lines 22-37 of plotting.jl) keep dpi 400.
  Test: stokes_test.jl testset "GIF frames" (6).
- **`contact_vtk`** (levelset_contact_squeeze.jl) writes `levelset_*/data/vtkFiles/contact.pvd`: side + top nodes as
  vertices with `in_contact`, `joined`, `joined_after_step`; time = step index like geometry/pressure.pvd. Checked in
  pvbatch on beta 1000, 60 s: 277 in contact, 8 joined at the last step. ParaView 5.13: `ColorBy(rep, None)` raises
  "invalid association string 'NONE'"; use `rep.ColorArrayName = [None, ""]`.
- **80 s, beta 500/1000 (growing set, dt 0.1):** no quadrature-point fold; contact 269 -> 296/298; nothing off the set
  above the plate (the plate run: up to 0.66/0.75 mm through); B vs A at 80 s dh 1.6e-3/2.2e-3, dr 1.1e-2/1.2e-2, node
  distance 0.67/0.78 mm; node-only inversions 33/38 (first at 42.9/41.0 s); 85/71 ms per step. contact.pvd written.
- **Free side nodes go through the TABLE** (its contact set is the fixed bottom nodes, in both runs): first below z = 0
  at ~55 s; at 80 s 31/35 nodes, deepest -0.76/-0.88 mm (plate runs 31/34, -0.74/-0.85). The table needs the growing
  set too before long or high-slip runs are trusted near the bottom rim. Not built.
- Owner, same evening: no GIFs and no arrows for the fields; pressure and velocity are viewed in ParaView
  (pressure.pvd, velocity.pvd, contact.pvd of each run). Next: probes of other shapes (plan first).

## 2026-12-17 (night) — probe + level set + force control checked; shape/size demo runs

- level_set_contact at origin 8e23855 + cherry-pick of c6185d5 (refinement round-off stop): probe 342/342,
  squeeze_system 263/263, stokes 3770/3770 (+ GIF frames 6/6).
- Whole-run FD with force control and contact joins (scratch fd_force.jl): A sphere z force, joins at 18-19: X ≤ 2.1e-8;
  B force in x, y, z: X ≤ 1.5e-8, M ≤ 1.2e-7; C Gmsh Tet, joins at 3-17: X ≤ 1.8e-8, F ≤ 6.9e-7. Force rows reproduce
  the prescribed force to 1.5e-11.
- Bug: write_stokes_scene reused node_list from step 1 for every velocity_i.vtu (geometry/pressure series right). Fixed.
- probe_sizes.jl results (nz 6): flat 200 steps 8.27 mm 269 nodes; R50 163/10.41/35→168; R25 145/11.59/35→89;
  R12.5 126/12.87/35→48; 30x15x15 183/12.06/76→104; 20x20x10 155/11.37/35→110; 15x15x30 126/12.62/35→49;
  R25 off x 10: 136/11.72/40→92, held-x reaction Fx ≈ −1230 (13 % of Fz). No folds, 0 node inversions.
- Not on this branch: the structured cylinder's side faces (a2e4751, features/probe_node_release only).

## 2026-12-18 — probe stress test (meshes × probes × forces × paper-1 slips)

- Pkg.test on level_set_contact (9380ee8 tree): 98 798 pass, 9 fail: Aqua stale deps + fit_model_3d on φ_s (4), both
  known; mesh_observed 4 (lines 286, 465, 500, 501) also fail on 0fdd4e1 here (5 there): Gmsh in-process API in this
  container (no gmsh CLI), meshes differ between calls. perception_link 50/50.
- Free-top Stokes model: mesh_from_field Tet2 → MeshgridCylinder with IEN_top 6×0, IEN_sides = IEN_free, side_nodes =
  free nodes off the table; set_boundary_cond pins z == max as "top", which _probe_dofs frees again: works unchanged.
- Driver bug found on the way: surface_height tested sd at z = 0, which is ON a flat-bottomed shape's table plane (0, not
  < 0): no column compression, surface nodes moved 5 mm alone → interior mid-node inside the probe at step 1.
- Results: /home/user/probe_stress/README.md. All 220 runs ok; FD X ≤ 5.3e-7 except (β_c 1000, β_b 0.01) where the
  error scales as 1/h (FD round-off). β_c 0.01 on blob_dome sideways: probe slides down the flank, travel 26-53 mm,
  ≤ 27 node inversions, volume +0.4…2.4 % (no release). Gmsh blob meshes differ between processes (mktempdir).
## 2026-12-14 (night): stage A built and replayed: the stiffening does not reduce inverted steps

- Built (plan claud_docs/plans/2026-12-14-stiffened-interior-solve.md, owner-approved, decision S = (c) :shape):
  6fdb0f0 `_stiffening_scale` + `elem_scale` in `_assemble!` + `volume_update!(...; stiffen, stiffen_measure)` +
  `curve_floor=nothing`; a4ad4ba Level-1 fixes (Tet4-guard test could not fail: the monitor throws the same "10-node";
  one-element scale locality; measure checked before χ=0); e0af5ce drivers (`--stiffen --measure --no-limit --nu`,
  columns scale_max/n_capped/fill_ms; the driver recomputes the factors at step-start nodes). Pkg.test: 9 known only.
  Mutation "scale on the squeeze path" is caught only by linear_elasticity_test.jl, not the new tests.
- Replays (SSD stl_dough_*/stiffen_20261214/<tag>/, script run_replays.sh + summarize.py in the 24 Nov dir, HEAD
  e0af5ce, one deterministic run per setting): STL 15 mm (24 Nov trajectory_d15_20261203, 196 rows; 20 Nov
  trajectory_d15, 198 rows), :curved, --remesh=gmsh at 0.2, no flips. Inverted steps (14 points) 24 Nov / 20 Nov:
  limiter off χ=0,1,2,3: 169,169,169,170 / 59,58,61,62. Limiter on χ=0: 29 / 39 (= the 11 Dec Gmsh numbers);
  limiter on χ=2: 29 / 41. :global χ=2: 169 / 56. ν=0.45 χ=2: 171 / 59. χ=2 repeated 3x: identical counts
  (deterministic). Total inverted elements move a little with χ (24 Nov 726, 729, 732, 742; 20 Nov 203, 198, 210, 210).
  Remeshes: limiter off 176-177 / 71-76, on 105-106 / 69-70.
- Fill ms (median over steps 3+, contact and non-contact together): 24 Nov 252-282 (p95 344-437), 20 Nov 105-120
  (p95 329-409); 20 Nov contact steps ~246 ms vs non-contact ~95. Recorded budget (median < 60, p95 < 100 ms,
  [not decided]) is missed on both doughs. The 3 Dec :curved figure (111-126 ms) had no Gmsh trigger and the limiter on;
  why the fill is now ~2x slower is not traced.
- Classification: in every run (all with the Gmsh remesh) every inverted element is class B (A/C/D = 0, already at
  χ=0). Class B = straightening the surface mid-nodes makes the element valid; corner det J > 0 by definition (medians
  ~100 on 24 Nov, ~155 on 20 Nov; range 3.7-3435). That the interior solve cannot fix them (surface nodes prescribed)
  is reasoning, not measured. Without Gmsh (11 Dec) a class-A element did occur.
- n_capped is near the previous step's inverted count (e.g. 24 Nov χ=2: 193/195 steps; 101-196 of 195-197 across
  runs), but this is built in: both come from the same 14-point quality (r <= 0 gives the cap). Elements with
  0 < r < 1 also get factors (10-100 at r 0.1-0.3, χ=2); their distribution is not recorded.
- Limiter on vs off: 169 -> 29, 59 -> 39 inverted steps, but remesh counts change too; a correlation across two
  settings, not a controlled test of the mechanism. Stages B (substeps) and C (barrier) act on the interior; given
  class B only, they are not expected to help (not tested). Open for the owner: drop the stiffening (default 0),
  keep the limiter, stage D (class-B mid-node rule / curved interior mid-nodes / accept), the fill time.

## 2026-12-18 — Integration: occlusion-fill (f5cfd99) and probe_node_release merged into features/integration

- Reference runs (`experiments/integration/reference_runs.jl`, compare with `compare_reference.jl`): two runs of the line
  agree exactly (also from different Gmsh folders). After both merges every output the line had is bit-identical, in all
  6 cases including `:cyl_hex` (expected to change with the structured side faces: it did not). The only differences are
  the new `released` outputs, which `compare_reference` prints as "Inf" because the key is missing on the old side.
- `Pkg.test()` on this machine: line 99145 pass / 5 fail / 1 error; occlusion-fill tip 98832 / 9 fail; integration after
  both merges 99790 / 9 fail / 1 error. Failures are the union of the baselines: Aqua stale deps, 4 gated-cost and 4
  `NormalSearchCost` fits on φ_s fields, immersed-sphere drag (a probe solve that does not converge, this machine).
- Merge resolutions: `_assert_topology_unchanged(mdl)` (squeeze_system.jl) now also guards `simulate_probe`;
  `simulate_probe` returns both `node_inversions` and `released`; `release=false` is the default.

## 2026-12-18 — Integration Task 4: contact output in src/io (one writer for plate and probe runs)

- `src/fem/meshes/mesh_faces.jl` now holds `_TET_EDGES`, `_TET_FACES6`, `_HEX_FACE_CORNERS`, `_element_faces`,
  `_boundary_faces` (also as `(IEN, shape, order)`); `_tet_boundary_paths` uses it. `_TET_FACES` stays until Task 5.
- `src/io/contact_output.jl`: `contact_join_steps`, `contact_surface` (the pool's faces with every node in contact, VTK
  order by nearest edge midpoint), `write_contact_series` (contact.pvd faces, contact_nodes.pvd points).
- Found: on `:cyl_tet`, `:cyl_hex`, `:blob_dome` the pool faces are already in VTK order (0 reordered), so the
  mid-node sorting is tested on scrambled faces.
- `Pkg.test`: 103958 pass, 9 fail, 1 error = the same baseline set. Reference runs exact against the Task 3 merge.

## 2026-12-18 — Integration Task 5: experiment glue on the shared writer

- New `experiments/stokes/paper1_cases.jl` (`PAPER1`, `PAPER1_SLIP`, `f_ext` = lookup) and `probe_runs.jl`
  (`run_until_fold`, `write_probe_run`, `contact_gif`, `contact_surface_gif`); `setup` in probe_meshes.jl replaces
  probe_sizes' `build_case` (keywords `control`, `centre`, `nz`). Levelset script keeps its h.csv/node_points extras on
  top of `write_probe_run`; `_complete_levelset` keys on `vtkFiles/contact_nodes.pvd`. `_TET_FACES` is gone.
- A/B (Task 4 commit vs now, 3 probe sizes + stress cyl_tet/box_hex/blob_dome, 3 steps): 65 CSVs identical (run_s
  dropped); the only difference is slip.csv rows with βc = 50: `f_ext(50)` is now 9371.415 (the 4TU value in
  PAPER1_SLIP), the old formula gave 9371.414999999999 (1 ulp), travel/drift change ≤ 7e-15.
- Levelset smoke (1 s, old-format folder from the Task 4 script): reran, errors.csv identical to the old run.
- Viewing the `ReadVTK` test file alone needs a project with ReadVTK (it is a test extra): `--project=<env with it>`.
- Owner decision 2026-12-18: the `f_ext(β)` lookup stays; the 1-ulp change in stress/slip.csv at βc = 50 is accepted (the one exception to "A/B identical").
- `move_to_trash(path)` (src/io/io.jl, exported, test/move_to_trash_test.jl) replaces `rm(dir; recursive=true)` on stale case folders in `run_levelset` and `probe_sizes.main`: moves to `~/to_delete/<path relative to ~>`, timestamp suffix (and counter) if the target exists.
  D8 (owner): always a rename on the same disk: a path on another disk (the SSD behind `SMEAR-DataFiles`, realpath) goes to
  `<mount root>/to_delete/<path relative to the root>`, e.g. `/media/soshala/ZX20/to_delete/SMEAR-DataFiles/...`; it throws
  rather than copy across disks. Pure part: `trash_target`; test does a real move on `/media/soshala/ZX20` when mounted
  (leaves `scratch_t7_test_<pid>` in that to_delete for the owner).

## 2026-12-18 — Integration Task 6: one set of ParaView views

- `contact_surface_view.py` shows `probe.pvd` (translucent blue, oblique view) instead of the plate box at the contact
  nodes' height; `probe_view.py` and `probe_render.py` take the red points from `contact_nodes.pvd` (no `in_contact`).
- Checked on a sphere probe case and a 1 s levelset case (10 steps each): contact.pvd entries = contact_count.csv rows =
  frames; contact_nodes points per entry = the csv column; last title 39 / 269 = last row.
- `probe_render.py` needs a recent VTK: pip/apt vtk 9.1 fails to parse some WriteVTK raw-appended .vtu files
  ("not well-formed"), so run it with `/opt/ParaView/bin/pvpython probe_render.py ...` (vtk 9.3).
- Review fixes 2026-12-18: `contact_vtks` passes `pos3D[1:end-1]` (was n+1 entries); `with_slip` (probe_meshes.jl) puts `DEFAULT_SLIP` back after `stress_main`'s slip/fd cases; `move_to_trash` refuses `home` and a trash inside the path;
  WriteVTK cannot write an empty array, so a step without contact nodes/faces has no `joined` field and `contact_surface_view.py` tolerates that.

- `Pkg.test()` on features/integration (0e7941d tree): 103997 pass, 9 fail, 1 error (the union of the baselines: Aqua stale deps, 4 gated + 4 `NormalSearchCost` fits on φ_s fields, immersed-sphere drag error).
- claud_docs/CLAUDE.md: new top section "Current state: the integrated line" (Task 7 step 1); older per-branch statements corrected (node release, output paths, merged status).

## 2026-12-18 — gripper letters "X MAS" (branch features/gripper_letters)

- Spec/plan: claud_docs/specs/2026-12-18-gripper-letters-design.md, claud_docs/plans/2026-12-18-gripper-letters.md;
  ledger .superpowers/sdd/2026-12-18-gripper-letters/progress.md (all rulings).
- Spike (plant elem 3, Δ 0.5, /home/user/gripper_letters/spike/spike.csv): (a) centred pinch d 6: 12 steps, no
  trigger, volume −0.09 %, 45 s, |F| ≈ 1.48e4 kg·mm/s² per finger; (b) θ 153.4° from a corner onto a face, d 4:
  8 steps, no fold, node-only inversions ≤ 3, corner/face indentation 4.33/3.67 mm, 24 s.
- Remesh while deforming (remesh.jl): conform remesh keeps the volume (+0.19 % over three remeshes at Δ 0.5, IoU
  0.999); plain remesh shrinks 1.3 %; a volume offset drifts the outline (off). body_field: narrow band, threaded,
  2 s at Δ 1, 11 s at Δ 0.5.
- Found in the runs: (1) a cube-sized letter is unreachable: incompressible material keeps the shadow's area, the X
  smoke run executed 0 pinches (best gain 0.003) → letters scaled to the shadow's area; (2) a finger reaching below
  the table overran the second row of table nodes → all sliding table nodes are candidates (library); (3) after a
  remesh a straight interior edge across the finger's rounded corner put a mid-node inside it → interior nodes kept
  0.5 mm off, an overrun remeshes the segment; (4) on the coarse planner model, re-pinching a dent overruns interior
  nodes after every remesh (4 mm elements vs the 2 mm finger edge) → evaluate allows 4 remeshes, sculpt excludes and
  re-plans an action that fails on the plant.
- Gmsh in-process API (no CLI here): a new field mesh on every call, also in one folder; compare shapes, not nodes.

## 2026-12-18 (later) — probe solver speed-up (owner: "Speed up probe solver")

Profiled a 12-step plant pinch (cube elem 3 / Δ 0.5, ~60k unknowns, nnz 5.2M, 4-core Xeon 2.1 GHz, Pardiso):
- `_probe_system` build 8.7–10.9 s per call: 9 s of it dynamic dispatch on line 188 (`_nz_index` per element entry).
  `np = mdl.mesh_p.nNodes` is untyped (abstract mesh field), so `n`, `K` and every lookup were `Any`. Typed `red`, `nf`,
  `node_dofs`, `np`, `ru`, `rp`, `K`; views in the pattern loop; the element position loop threaded. 8.7 → 1.9 s (planner
  4.1 → 1.0 s); every field of the built system equal to the old one (`isequal` and same type, both meshes).
- Pieces at 60k: symbolic analysis + factorization 1.7 s, factorization alone 0.65 s; parallel METIS (iparm 2 = 3) no
  faster; no matching 1.5 s. Profile after the build fix: the analysis was ~55 % of a planner pinch, because a node
  joining the contact re-analyses (matching uses the values) and nodes join most steps.
- `reuse_analysis=true`: a kept analysis on the plain K gave Pardiso 16 perturbed pivots at every join (the analysis
  saw the inactive multiplier rows as identity rows); analysing a copy with every inactive candidate's row active
  (diagonal 0, coupled −1/√nfree to its free components) leaves 0–4; a perturbed pivot re-analyses. Finger box (6 steps):
  3 → 2 analyses; planner pinch 8 steps: 1 analysis, 7.6 → 5.4 s; plant 21.7 s (was 28.7). Differences 5e-14 mm / 3e-14
  relative force.
- `_far_from_probe`: φ ≥ |y| − |half| for the rounded box (exact SDF, body inside that ball), |y| − R for the sphere; flat
  and ellipsoid never skip. Bit-identical.
- Left: numeric factorization 0.65 s/step at 60k (53 % of a plant pinch), the build 15 %, the analysis 9 %. Lagging the
  factorization would not pay: a solve is ~63 ms and a step makes 7 refined solves (main + 3N unit responses).
Tests: probe_fingers 38 + 8 + 57 (far-node skip, reuse_analysis), probe 342, probe_stress 354, squeeze_system 263,
gripper_letters 62, all exit 0.

## 2026-12-18 (evening) — X MAS finished

- Owner: "What would make it finish quickly?" → "Yes": M, A, S restarted as three parallel processes with K = 6 and
  one remesh per candidate (`xmas.jl out L 6 1 10`); X kept from the first run (K 12, max 4 remeshes).
- Results (combined raster): X 7 pinches 0.596 → 0.799, M 3 → 0.824, A 9 → 0.859, S 3 → 0.800. Output
  `/home/user/gripper_letters/` (README overview, xmas.png, xmas.gif, per-letter folders with topview/paraview GIFs,
  plan.csv, ParaView series).
- The first combined run died silently at 13:21 in Gmsh meshing (no error; container restart suspected). A first
  parallel A process stopped logging and ignored SIGTERM (kill -9). The second A looked silent too, but a SIGUSR1
  stack dump (`kill -USR1 <pid>` prints a trace + 1 s profile to stderr) showed it inside the plant pinch: the start of
  its log had been overwritten, it was not hung.
- Owner: GIFs must not cycle, they stop on the final state: `gif(...; loop=-1)`, Pillow saves without `loop`
  (clear `frame.info`, else the NETSCAPE loop block is copied back); `gif_once.py` fixes existing files.
- Prediction quality: A's plant IoU follows the coarse planner's prediction to within 0.007 on every pinch
  (plan.csv iou_pred vs iou_plant).

## 2026-12-18 (night) — X-MAS v2: dash, finer planner, cylinder fingers

- Owner: "x is fine can MAS be improved? and can we add a - as well so it will be x-mas"; then "would a cylindrical
  gripper be better" → "Test cylinder fingers"; "time how long … per letter"; motions committed ("Yes", on
  features/gripper_letters).
- First finer-grid S (K 8, no per-angle cap, 1 remesh): 5 of the top 8 candidates were θ 22.5 at neighbouring s, the
  second round's repeat pinches failed on the remesh limit, stopped after 1 pinch at 0.757. Fix: `per_angle` 2 and 2
  remeshes per candidate.
- Crashes on the way: the rounded finger prisms (many cells) broke the per-finger cell data `[1, 2]` after sculpting
  (M, S, S-cyl lost); A's planner remesh failed in Gmsh (no table face) outside any try. Fixed: per-cell ids, planner
  remesh retried at 0.8Δ then the letter ends, `history.jls` written first.
- Times (from cube to final, 4–5 runs sharing 4 cores): X 88 min (first planner), M 15.5, A v1 17, S v1 14; v2 dash 67,
  A 62, S box 43, S cyl 36 min.
- Box vs cylinder on S (same planner): cylinder 0.819 in 12 pinches (cap hit while still improving), box 0.804 in 7.

## 2026-12-22 — merged line tested (features/integration_gripper)

- `Pkg.test()` on bc18127: 104,328 pass, 13 fail, 0 errors, 31.5 min (4 threads, cloud container). Failures: Aqua stale
  deps (1), φ_s fits (8), observed-mesh node-for-node comparisons (4: mesh_observed_test.jl 286, 465, 500, 501). The 4
  also fail on unmerged integration 605a0e7 in this container: Gmsh's in-process API (no CLI here) meshes differently
  per call. The immersed-sphere error of integration's list did not occur (probe 404/404).
- Smoke runs (outputs under a scratch SMEAR_DATA_DIR): probe_sizes 3 cases 1 s ok (force 1e-16); probe_stress 3 steps
  220/220 ok (force ≤ 4e-13, |dV| ≤ 7e-5); single_simulation paper1_slip 1 s + levelset squeeze: flat probe = plate to
  1e-12 (β 0.01/10/50); the β 100 TFEM comparison needs the 4TU reference (not in the container). Replay of
  results/M/plan.csv: IoU 0.793/0.794/0.815 merged vs 0.793/0.797/0.814 on unmerged gripper_letters (recorded
  0.793/0.801/0.824): Gmsh noise, not the merge.
- Stokes `simulate`, paper-1 Hex Q2 (2,197 nodes), 50 steps: 61 ms/step, 67 with exact sensitivities (this Xeon).

## 2026-12-23 — blob + sphere probe through the real render and perception chain

Owner: "test in a more generalized shape … render in blender with the cameras". Choices: blob + sphere, full
pipeline with SAM masks, full v6 size. `experiments/stokes/render_blob/` (blob_run.jl, evaluate.py, README with
every step and the numbers). blob_lumpy, R 15 sphere, force control, 50 steps; rendered with smear-rendering
`indentor-render` (CPU, ~7.5 h for 4 × 51 frames); perception `sam-box`, `--mask-kernel 30 --table-margin 10`.
Crossings vs the FE surface: median 0.01 mm, p95 1.8–2.1 mm at every step, 11–12 % over 1 mm, all outside
(mean signed +0.3 mm), on undercuts near the table and on the +x side. Camera 1 has NO depth on any render with
this rig: it is 150 mm away and smear-rendering zeroes depth < 200 mm (depth_range.py, owner 2026-10-15).
The 100 px mask kernel cuts the blob's lobes. `reconstruct_bag.py --help` crashes (a % in a help string).
A session restart killed the render at camera 4: rendered it alone with a one-camera sim_params and moved it in
as cam_003 (pose equal to 0). Data: /home/user/blob_render/ (container only).

## 2026-12-24 — blob render with camera 1's depth (near limit 100 mm)

Owner: "Lower depth limit". smear-rendering `src/depth_range.py` DEPTH_MIN_MM 200 → 100, LOCAL in the clone
/home/user/soshalaw/smear-rendering (not pushed: no push access set up). Camera 1 re-rendered alone (2 h 25 min),
cameras 2–4 reused. Camera 1's depth is exact (median 0.000 mm to the FE surface). Totals get worse (median
0.01 → 0.03 mm, p95 ~2.0 → ~2.3 mm), but only through ~1000 crossings it adds on the +x face and ±y flanks,
about 1 mm outside; at the old crossings the error is unchanged. Cause of that 1 mm not tested (camera 1's own
projective TSDF vs averaging with the others' grazing views; reconstruct_bag.py cannot select cameras).
render_blob/README.md and results_depth100/.
