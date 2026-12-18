# Gripper letters "X MAS" Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A two-finger gripper pinches four 40 mm cubes into X, M, A, S, each pinch chosen by an FE-model planner,
with GIFs, ParaView series and a combined "X MAS" picture for a presentation.

**Architecture:** Library: a rounded-cuboid finger probe and an N-probe generalisation of the level-set contact solver
(`ProbeSystem`) with a velocity-controlled entry point `simulate_probes`; N = 1 stays bit-identical. Experiments:
field-meshed models, finger placement and pinch runs, top-view outline and IoU, remeshing from the deformed shape, a
greedy planner (kinematic pre-score → FE evaluation on a coarse model → execution on a finer plant), views and the
driver.

**Tech Stack:** Julia 1.11 (smearFEM, Pardiso/UMFPACK, Gmsh via `mesh_from_field`, WriteVTK, Plots), Python 3 + pip
`vtk` offscreen for the 3D render (as `probe_render.py`).

**Spec:** `claud_docs/specs/2026-12-18-gripper-letters-design.md` (read it first; ⓒ there = values this plan uses).

## Global Constraints

- Branch `features/gripper_letters`; commit after every task; push with retries; messages end with the session's
  Co-Authored-By / Claude-Session lines.
- `simulate_probe` and `simulate` outputs stay bit-identical; `test/probe_test.jl`, `test/probe_stress_test.jl` (354)
  and `test/squeeze_system_test.jl` pass unchanged after every library task.
- Lines ≤ 110 characters; docstrings on exported functions; `@info`/`@warn`, no `println` in `src/`.
- Do not delete functions in `src/fem/meshes/`.
- Physical values (spec): cube 40 mm, η = 100, β_c = 100, β_b = 1; fingers 10 wide × 5 thick, z ∈ [−5, 60], edge
  radius 2; 0.5 mm per step, d ∈ {2, 4, 6}, finger gap ≥ 8 mm; plant elem 3 mm (field Δ 0.5), planner elem 4 mm
  (field Δ 1.0); raster 0.25 mm; IoU translation search ±4 mm; K = 12; stop at gain < 0.005 or 10 pinches; plant
  remesh while deforming when an element at the contact folds (quadrature point) or its worst mean ratio < 0.15.
- Forces in kg·mm/s². Results go to `/home/user/gripper_letters/`.
- Run Julia as `julia -O3 --threads=auto --project ...`; tests as `julia --project -e 'include("test/<file>.jl")'`.

## Review Focus

1. A candidate line that misses the material (offset beyond the outline) → `place_fingers` returns `nothing`, the
   planner skips it (test in Task 5).
2. Closing that would bring the fingers within 8 mm → d is clipped, never a crash or finger overlap (test in Task 5).
3. Material rising to within 1 mm of the finger tops → clear error, not silent contact with the finger's top face
   (test in Task 5).
4. A node inside both fingers → `ErrorException` naming the node (test in Task 3).
5. The cube slides away from the origin over several pinches → the outline raster follows the body (bbox + margin),
   so a drift never clips the shadow (test in Task 6).

---

### Task 1: Rounded-cuboid finger probe

**Files:**
- Modify: `src/solver/probe.jl`, `src/smearFEM.jl` (export `RoundedBoxProbe`)
- Test: `test/probe_fingers_test.jl` (new; added to `test/runtests.jl` after `probe_stress_test.jl`)

**Interfaces:**
- Produces: `RoundedBoxProbe(half::AbstractVector, radius::Real; yaw::Real=0.0)` with fields `half::Vector{Float64}`
  (half sizes in the finger frame: x = closing axis, y = width, z = height), `radius::Float64`, `yaw::Float64`,
  `R::Matrix{Float64}` (rotation about z by yaw). Methods `probe_level_set`, `probe_gradient`, `probe_hessian`,
  `_closest_point` (returns `(z, J)`), `_probe_size` (= maximum(half)). Throws `ArgumentError` unless
  `radius >= 0 && all(half .>= radius)` (equal = fully rounded side, needed by the spike's radius-2.5 fallback).

- [ ] **Step 1: Write the failing tests** (testset "rounded box finger")

```julia
f = RoundedBoxProbe([2.5, 5.0, 32.5], 2.0; yaw=deg2rad(30))
pts = [f.R * p for p in ([3.0, 0.0, 0.0], [3.0, 4.5, 0.0], [3.1, 5.5, 33.0], [0.2, 0.1, 0.0], [-2.0, 4.0, 30.0])]
for y in pts
    g = probe_gradient(f, y)
    @test norm(g) ≈ 1 atol=1e-12
    @test g ≈ fd_gradient(y -> probe_level_set(f, y), y) atol=1e-6           # central differences, h = 1e-6
    @test probe_hessian(f, y) ≈ fd_jacobian(y -> probe_gradient(f, y), y) atol=1e-5
    z, J = smearFEM._closest_point(f, y)
    @test abs(probe_level_set(f, z)) <= 1e-12
    @test J ≈ fd_jacobian(y -> smearFEM._closest_point(f, y)[1], y) atol=1e-5
end
@test probe_level_set(f, f.R * [3.0, 0.0, 0.0]) ≈ 0.5                       # face
@test probe_level_set(f, f.R * [3.5, 6.0, 0.0]) ≈ 3sqrt(2) - 2 atol=1e-12       # edge: q = (3, 3, ·)
@test probe_level_set(f, [0.0, 0.0, 0.0]) ≈ -2.5                            # centre: nearest face
@test_throws ArgumentError RoundedBoxProbe([2.0, 5.0, 30.0], 2.5)
```

(`fd_gradient` / `fd_jacobian`: small central-difference helpers at the top of the test file. The sample points
avoid region boundaries, where φ is not twice differentiable.)

- [ ] **Step 2: Run, expect FAIL** — `julia --project -e 'include("test/probe_fingers_test.jl")'`: "RoundedBoxProbe
  not defined".
- [ ] **Step 3: Implement** in `src/solver/probe.jl`, in the finger frame p = Rᵀy, b = half, q = |p| − (b − r),
  S = diag(sign.(p)) (sign 0 → +1), A = {i : q_i > 0}, o = max.(q, 0):
  - A empty: φ = max(q) − r, ∇ = S e_k (k = argmax q), H = 0.
  - else: φ = |o| − r, ∇ = S o/|o|, H = S (P_A − ô ôᵀ) S / |o| with P_A the projector on A (H = 0 when |A| = 1).
  - map back: ∇φ = R ∇, H = R H Rᵀ. Closest point (exact SDF): z = y − φ ∇φ, J = I − ∇φ∇φᵀ − φ H.
- [ ] **Step 4: Run, expect PASS.**
- [ ] **Step 5: Commit** — `feat(probe): rounded-cuboid finger probe`.

### Task 2: N probes in `ProbeSystem` (N = 1 bit-identical)

**Files:**
- Modify: `src/solver/probe_system.jl`
- Test: `test/probe_fingers_test.jl`; A/B script `/tmp/claude-0/s/755775517163/scratchpad/gripper/ab_probe.jl`

**Interfaces:**
- Consumes: the existing `ProbeSystem` internals.
- Produces (all internal, `_`-prefixed):
  - `ProbeSystem` gains `nprobe::Int` and `owner::Vector{Int}` (per candidate, 0 = not in contact); `G` is n × 3N,
    `ESE` 3N × 3N (block diagonal), `Z` n × 3N.
  - `_probe_system(mdl, scene, cnodes, active; nprobe=1, owner=Int.(active), table=false)`.
  - `_assemble_probe_system!(sys, mdl, cache, probes::AbstractVector{<:AbstractProbe}, x_ps::AbstractVector, η, β_b,
    β_c)`; the existing single-probe method calls it with `[probe], [x_p]`.
  - `_probe_nodal_forces(sys, v, λ, u_ps::AbstractMatrix)` (3 × N, each node uses its owner's column); the vector
    method wraps it.
  - `_update_contact!(sys, X, probes::AbstractVector, x_ps::AbstractVector, tolL)`: an inactive candidate inside
    exactly one probe joins it (owner set), inside two → `ErrorException("node $node is inside fingers $i and $j")`;
    projection onto the owner. The single-probe method (with `dX`, `dxp`) stays and is the N = 1 case.
  - `_set_contact_faces!`: a contact face needs all its nodes active AND one owner.
  - `_probe_unit_responses!` solves 3N columns.

- [ ] **Step 1: Record the A/B reference before any edit.** Script runs, on `features/gripper_letters` HEAD: the
  probe_stress setup cases (cyl_tet, sphere_R25, z_xy10, 3 steps), (box_hex, ellipsoid, z_x10, 3 steps) and the blob
  sensitivity case (blob_dome, sphere_R25, n = 4, `sensitivities=true`), and writes `hash` of every output field to
  `ab_before.txt`.
- [ ] **Step 2: Write the failing test** (testset "probe system with two probes", structured Hex box 40³, nz 4):
  `sys = PR._probe_system(model, scene, cands, falses(n); nprobe=2)`; `@test size(sys.G, 2) == 6`;
  `@test size(sys.ESE) == (6, 6)`.
- [ ] **Step 3: Run, expect FAIL** (unknown keyword `nprobe`).
- [ ] **Step 4: Implement** the interfaces above. Keep the N = 1 arithmetic in the same order (loops over pairs,
  candidates and columns unchanged), so results are bit-identical.
- [ ] **Step 5: Run the new test, `test/probe_test.jl`, `test/probe_stress_test.jl`: expect PASS (332, 354).** Run
  the A/B script again into `ab_after.txt`; `diff ab_before.txt ab_after.txt` must be empty.
- [ ] **Step 6: Commit** — `refactor(probe): ProbeSystem with N probes (one probe bit-identical)`.

### Task 3: Table-edge contact and `simulate_probes`

**Files:**
- Modify: `src/solver/probe_system.jl`, `src/smearFEM.jl` (export `simulate_probes`)
- Test: `test/probe_fingers_test.jl`

**Interfaces:**
- Consumes: Task 1 `RoundedBoxProbe`, Task 2 N-probe internals.
- Produces:
  - `_contact_candidates(mdl, node_dofs; table=false)`: with `table=true` also the pool / side nodes whose x and y
    velocities are unknowns and whose z is eliminated (the table rim). After projection such a node's z is set back to
    its value and `|Δz| > 1e-9` throws.
  - `simulate_probes(mdl::Stokes, scene::SqueezeFlow, probes::AbstractVector{<:AbstractProbe},
    x_ps::AbstractVector{<:AbstractVector}; probe_velocity::AbstractVector{<:AbstractMatrix}, table_contact=true,
    on_fold=:error, stop_quality=0.0) -> NamedTuple` with `pos3D`, `velocity`, `pressure`, `probe_position` (3 × N × (n+1)),
    `probe_velocity` (3 × N × n), `force` (3 × N × n: each probe's force on the material, the sign of
    `simulate_probe`'s `force`), `contact_history` (per step: `Vector{Vector{Int}}`, one list per probe), `projection`,
    `node_inversions`, `volume`, `contact_nodes` (one list per probe), `steps_done::Int`, `folded::Bool`.
    n = `size(probe_velocity[1], 2)`, dt = `scene.t_steps`, η = `mdl.η[1]`, β_b = `scene.β[1]`, β_c = `scene.β_top[1]`
    (else β). Starts with `reset_model!(mdl)` like `simulate_probe` (so a model can be re-run from its stored
    initial state). Per step: assemble, factorise, ONE solve `M0 z = G u` (u = all probe velocities stacked), no unit
    responses. Start set per probe = candidates with |φ|/|∇φ| ≤ tolL; an empty one → `ArgumentError`. `on_fold=:stop`:
    the step whose fold check throws (`ErrorException` containing "folded") is discarded and the run returns what it
    has (`folded = true`); `:error` rethrows. `stop_quality > 0`: after each step's fold check, if any element next
    to the contact has a node-only inversion or a worst mean ratio (14-point Tet10 measure, as `mesh_quality`) below
    `stop_quality`, the step is KEPT and the run returns (`stopped = true`). Both flags in the output. No
    sensitivities.

- [ ] **Step 1: Write the failing tests** (testset "simulate_probes"):
  - one probe: `simulate_probes(model, scene, [sphere], [xs]; probe_velocity=[u], table_contact=false)` vs
    `simulate_probe(model, scene, sphere; x_p=xs)` with velocity control u (3 steps, cyl_tet setup):
    `@test maximum(abs, r2.pos3D[end] - r1.pos3D[end]) <= 1e-10 * 40`, forces to `1e-9 * maximum(abs, r1.force)`.
  - centred pinch on the structured Hex box (`def_problem(Cuboid(40.0, 40.0, 40.0), 4, 100.0, :Hex, 2, 3, :Hex, 1,
    1, :Hex, 2, 1.0, zeros(3, 4), ["velocity", "velocity", "velocity"], "constant", 2.0, 0.5; GMESH_MESH=false, β_top=[100.0])`, a
    mirror-symmetric mesh; xc = the box's centre x) with two `RoundedBoxProbe([2.5, 5.0, 32.5], 2.0)` touching its
    x faces (x_p = (xc ∓ (20 + 2.5), yc, 27.5)), velocities ±1 mm/s along x, 4 steps of 0.5 s:
    `@test r.force[1, 1, end] ≈ -r.force[1, 2, end] rtol=1e-6`; the final nodes mirrored about x = xc match their
    mirror partners within 1e-8 mm; `@test abs(r.volume[end] / r.volume[1] - 1) < 1e-3`; every table-rim node in
    contact has z == 0; every active node is on its finger (|φ|/|∇φ| ≤ 1e-9 · 32.5).
  - two overlapping probes (same x_p) → `@test_throws ErrorException` once a node is inside both.
- [ ] **Step 2: Run, expect FAIL** (`simulate_probes` not defined).
- [ ] **Step 3: Implement.** The loop mirrors `simulate_probe` (assembly, contact update, fold check, volume) with the
  N-probe internals; table candidates via `table=table_contact`.
- [ ] **Step 4: Run new tests + probe_test + probe_stress_test: PASS.**
- [ ] **Step 5: Commit** — `feat(probe): simulate_probes, several velocity-driven probes and table-rim contact`.

### Task 4: Field models shared by the stress test and the gripper

**Files:**
- Create: `experiments/stokes/field_models.jl`
- Modify: `experiments/stokes/probe_meshes.jl` (include it; `_blob_field`, `blob_stokes`, `probe_scene` become thin
  callers or are moved)
- Create: `experiments/stokes/gripper/gripper.jl` (only `cube_model` and `pinch_scene` in this task)
- Test: `test/gripper_letters_test.jl` (new; added to `runtests.jl` after `probe_fingers_test.jl`)

**Interfaces:**
- Produces:
  - `sd_field(sd; Δ=1.0, tz=3.0, μ=3.0, depth=7.0, half=40.0, ztop=48.0) -> (phi, grid, tz)` (= today's
    `_blob_field`, `half` and `ztop` the grid's reach).
  - `field_stokes(phi, grid, tz; elem_size, η) -> Stokes` (= today's `blob_stokes` body).
  - `probe_scene(mdl, β, cp, control, dt; βc=β) -> SqueezeFlow` (moved unchanged).
  - `cube_model(; L=40.0, elem_size=3.0, η=100.0, Δ=0.5) -> Stokes` (box SDF max(|x|−L/2, |y|−L/2, −z, z−L)).
  - `pinch_scene(mdl, n_steps; β_b=1.0, β_c=100.0, dt=0.5) -> SqueezeFlow` (velocity control rows, zeros).

- [ ] **Step 1: Write the failing test** (testset "cube model"): `m = cube_model(elem_size=5.0, Δ=1.0)`;
  `@test mesh_volume(m, StokesBasisCache(m)) ≈ 64000 rtol=0.01`; `@test all(m.mesh_x.NodeList[3, :] .>= 0)`;
  `@test !isempty(m.mesh_u.IEN_sides)`.
- [ ] **Step 2: Run, expect FAIL.**
- [ ] **Step 3: Implement** (move code, no behaviour change for the stress test).
- [ ] **Step 4: Run the new test and `test/probe_stress_test.jl` (354): PASS.**
- [ ] **Step 5: Commit** — `refactor(experiments): field models shared by the stress test and the gripper`.

### Task 5: Gripper actions, finger placement, pinch runs; spike (gate)

**Files:**
- Modify: `experiments/stokes/gripper/gripper.jl`
- Create: `experiments/stokes/gripper/spike.jl`
- Test: `test/gripper_letters_test.jl`

**Interfaces:**
- Consumes: `RoundedBoxProbe`, `simulate_probes`, `cube_model`, `pinch_scene`.
- Produces:
  - `Base.@kwdef struct Gripper; width=10.0; thickness=5.0; zlo=-5.0; zhi=60.0; radius=2.0; min_gap=8.0;
    step=0.5; β_c=100.0; β_b=1.0; end`
  - `struct PinchAction; θ::Float64; s::Float64; d::Float64; end` (θ in degrees; s relative to `centre`)
  - `finger_probe(g::Gripper, θ) -> RoundedBoxProbe` (half = (thickness/2, width/2, (zhi−zlo)/2), yaw θ).
  - `place_fingers(mdl, g, a, centre::AbstractVector) -> Union{Nothing, NamedTuple{(:xA, :xB, :d)}}`: e = (cos θ,
    sin θ, 0), line point c = centre + s e⊥; finger A on the −e side, B on the +e side, z of x_p = (zlo + zhi)/2;
    each placed by bisection on t (finger at c ± t e) to min over candidates of φ/|∇φ| = 0 within 1e-9·L (start far
    outside the bbox); `nothing` if a finger reaches the line point without touching (line misses the material);
    d clipped to (|xB − xA| − thickness − min_gap)/2 (≥ 0; 0 → `nothing`).
  - `commit_shape!(mdl, X)`: the shape X becomes the model's current and initial state in all three meshes
    (pressure nodes via `smearFEM._move_pressure_nodes!`), so the next pinch starts from it.
  - `run_pinch(mdl, g, a, centre; on_fold=:stop) -> Union{Nothing, NamedTuple}` with `res` (simulate_probes output),
    `xA`, `xB`, `d_done` (= steps_done × step), `action`. n_steps = round(d / step); velocities ±(step/dt) e.
    Throws `ErrorException("material within 1 mm of the finger top")` if any node z > zhi − 1 before or after the
    run. It does not commit the shape (the caller does). In this task it runs one `simulate_probes` call; Task 7 adds
    the remesh loop.
  - `spike.jl` `main(; out)`: (a) centred pinch θ = 0, d = 6, plant mesh (elem 3, Δ 0.5); (b) corner-vs-face pinch
    θ = 153.43° (line from the corner (−20, 20) to the face midpoint (20, 0)), d = 4. Writes `spike.csv`: indentation
    per finger (δ = the body's volume-centroid shift along e: finger A indents d − δ, B d + δ), node_inversions max,
    volume change, folded, wall time.

- [ ] **Step 1: Write the failing tests** (coarse cube elem 5, Δ 1):
  - `p = place_fingers(m, Gripper(), PinchAction(0, 0, 4), [0, 0])`; `@test p.xA[1] ≈ -(20 + 2.5) atol=0.6`
    (bevel/discretisation), `@test p.xB[1] ≈ 20 + 2.5 atol=0.6`, `@test p.d == 4`.
  - `@test place_fingers(m, Gripper(), PinchAction(0, 30, 4), [0, 0]) === nothing` (line misses the cube).
  - `@test place_fingers(m, Gripper(), PinchAction(0, 0, 50), [0, 0]).d ≈ (45 - 5 - 8) / 2 atol=1.2` (clipped).
  - `r = run_pinch(m, Gripper(), PinchAction(0, 0, 2), [0, 0])`; `@test r.d_done == 2`; `@test !r.res.folded`;
    finger A's x moved by +2 and B's by −2.
  - `@test_throws ErrorException run_pinch(m, Gripper(zhi=40.5), PinchAction(0, 0, 2), [0, 0])` (material at the top).
  - after `commit_shape!(m, r.res.pos3D[end])`, `place_fingers(m, Gripper(), PinchAction(0, 0, 4), [0, 0]).xA[1] >
    -(20 + 2.5) + 1.5` (the next pinch starts in the notch).
- [ ] **Step 2: Run, expect FAIL.**
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run, expect PASS.**
- [ ] **Step 5: Run the spike** `julia -O3 --threads=auto --project experiments/stokes/gripper/spike.jl` →
  `/home/user/gripper_letters/spike/spike.csv`. Record (with `stop_quality=0.15`, no remesh yet) the closing at which the trigger fires
  and the asymmetry ratio of (b) (corner indentation / face indentation) in the commit message.
- [ ] **Step 6: Commit** — `feat(gripper): finger placement, pinch runs and the spike`.

### Task 6: Outline, letter masks and the match

**Files:**
- Create: `experiments/stokes/gripper/outline.jl`
- Test: `test/gripper_letters_test.jl`

**Interfaces:**
- Produces:
  - `struct Raster; x0::Float64; y0::Float64; h::Float64; nx::Int; ny::Int; end`;
    `body_raster(X; h=0.25, margin=6.0) -> Raster` (bbox of X in xy + margin).
  - `shadow(mdl, X, raster) -> BitMatrix` (union of `mesh_u.IEN_sides` faces, each Tri6 split into 4 linear
    triangles through its mid-nodes, projected on xy; pixel centres inside any triangle).
  - `const LETTERS` — Dict of `:X, :M, :A, :S` → removal polygons (vertex lists, mm, 40 mm square at the origin) exactly
    as in the spec's table.
  - `letter_mask(name, raster; shift=(0.0, 0.0)) -> BitMatrix` (square minus the removal polygons).
  - `mask_centroid(mask, raster) -> Vector{Float64}`.
  - `match_score(sh::BitMatrix, target, raster; search=4.0, step=0.5) -> (iou::Float64, shift::NTuple{2,Float64})`;
    `target` is a letter `Symbol` or a `BitMatrix` on the same raster (shifted by whole pixels then).

- [ ] **Step 1: Write the failing tests** (coarse cube elem 5):
  - `r = body_raster(m.mesh_x.NodeList)`; `sh = shadow(m, m.mesh_x.NodeList, r)`;
    `@test count(sh) * r.h^2 ≈ 1600 rtol=0.02`.
  - `@test match_score(sh, sh, r)[1] == 1.0`.
  - `t = letter_mask(:X, r; shift=(2.0, -1.5))`; `@test match_score(t, :X, r)[2] == (2.0, -1.5)`.
  - areas: `count(letter_mask(L, r)) * r.h^2 ≈ A rtol=0.01` for (X, 1024), (M, 1288), (A, 1176), (S, 1320).
  - drift (Review Focus 5): X shifted by (+30, 0) → `body_raster` follows, shadow area unchanged (rtol 1e-9).
- [ ] **Step 2: Run, expect FAIL.**  **Step 3: Implement.**  **Step 4: Run, expect PASS.**
- [ ] **Step 5: Commit** — `feat(gripper): top-view outline, letter masks and IoU match`.

### Task 7: Remeshing from the deformed shape

**Files:**
- Create: `experiments/stokes/gripper/remesh.jl`
- Test: `test/gripper_letters_test.jl`

**Interfaces:**
- Consumes: `field_stokes`, the band-field convention of `sd_field` (NaN beyond μ outside / depth inside, table at tz).
- Produces:
  - `body_field(mdl, X; Δ=0.5, μ=3.0, depth=7.0, tz=3.0, margin=8.0) -> (phi, grid, tz)`: inside = pixel centre in any
    of the 8 linear sub-tets of a Tet10 (corner/mid-node split), via a loop over sub-tets and their grid bbox;
    |distance| to the free surface's linear sub-triangles (4 per Tri6 of `IEN_sides`; the table plane is sealed by
    the mesher) for points in the band only (bin triangles in cells of μ + depth); sign from the inside flag.
  - `remesh(mdl, X; elem_size, Δ, η=mdl.η[1]) -> Stokes` (= `field_stokes(body_field(...)...)`).
  - Remeshing while deforming (spec component 4): `run_pinch(mdl, g, a, centre; elem_size, Δ, stop_quality=0.15,
    max_remesh=20)` loops: `simulate_probes(...; on_fold=:stop, stop_quality)` → if stopped or folded with closing
    left: `commit_shape!`, `remesh`, back each finger off along ∓e until it just touches (bisection as
    `place_fingers`), continue with the remaining distance (+ the back-off). Returns the concatenated frames, the final
    model (`model`, possibly new), `remeshes::Int`, `d_done`. More than `max_remesh` → error.

- [ ] **Step 1: Write the failing tests:** cube elem 5 → `remesh(m, X; elem_size=4.0, Δ=1.0)`: volume within 1 % of
  64000, shadow IoU ≥ 0.98 against the original's; after `run_pinch(..., PinchAction(0, 0, 4))` on elem 5:
  remeshed volume within 1 % of the pinched mesh's, shadow IoU ≥ 0.97. Remeshing while deforming: a pinch with
  `stop_quality=0.9` (forces early stops) reaches `d_done == d`, `remeshes >= 1`, the final fingers' positions differ
  from the start by d (within the back-off total), and the end shadow's IoU with the no-remesh run's is ≥ 0.95.
- [ ] **Step 2: Run, expect FAIL.**  **Step 3: Implement.**  **Step 4: Run, expect PASS.**
- [ ] **Step 5: Commit** — `feat(gripper): remesh a deformed body through its signed distance field`.

### Task 8: Planner and closed loop

**Files:**
- Create: `experiments/stokes/gripper/planner.jl`
- Test: `test/gripper_letters_test.jl`

**Interfaces:**
- Consumes: Tasks 4–7.
- Produces:
  - `candidates(sh, raster, centre; θs=0:22.5:157.5, ds=(2.0, 4.0, 6.0), s_step=4.0) -> Vector{PinchAction}`: s over
    the shadow's extent along e⊥, every 4 mm.
  - `prescore(a, sh, target_mask, raster, g, centre) -> Float64`: for each finger, the band of half-width
    `g.width/2` around the line, from the shadow's first pixel along ±e inward by d; score = (pixels in the band ∩
    shadow ∩ ¬target − pixels in the band ∩ target) × h².
  - `evaluate(model, a, g, centre, target, raster) -> NamedTuple` (`iou`, `res`, `ok::Bool`; folds/errors → ok
    false).
  - `plan_pinch(plant, Xplant, target, g; planner_elem=4.0, Δ=1.0, K=12) -> (best, log)`: remesh the plant's shape
    at planner resolution once, pre-score all candidates, evaluate the top K on that one model (each run starts
    from its stored state, `simulate_probes` resets it), return the best predicted
    IoU and a log row per evaluated candidate (`θ, s, d, prescore, rank_pre, iou_pred, ok`).
  - `sculpt(letter; plant_elem=3.0, plant_Δ=0.5, planner_elem=4.0, max_pinches=10, min_gain=0.005, g=Gripper(),
    out) -> history` (Vector of per-pinch NamedTuples: action, predicted and achieved IoU, forces, res, the plant
    model of that pinch). After each executed pinch the plant is `run_pinch`'s final model with `commit_shape!`
    (remeshing happens inside `run_pinch`, for the plant and the planner's candidates alike).
- [ ] **Step 1: Write the failing smoke test** (coarse: plant elem 5, planner elem 5, Δ 1): target = shadow of the
  coarse cube after `run_pinch(PinchAction(0, 0, 4))`; `best, log = plan_pinch(cube, X, target, Gripper(); K=6,
  planner_elem=5.0)`; `@test best.θ == 0 && abs(best.s) <= 4 && best.d == 4`; `@test maximum(r.iou_pred for r in log if r.ok) >= 0.95`.
- [ ] **Step 2: Run, expect FAIL.**  **Step 3: Implement.**  **Step 4: Run, expect PASS.**
- [ ] **Step 5: Commit** — `feat(gripper): FE planner, one pinch at a time, closed loop on a finer plant`.

### Task 9: Views, driver and the X MAS runs

**Files:**
- Create: `experiments/stokes/gripper/views.jl`, `experiments/stokes/gripper/xmas.jl`,
  `experiments/stokes/gripper/gripper_render.py`

**Interfaces:**
- Consumes: `sculpt` history.
- Produces:
  - `write_letter_series(dir, history, g)`: `data/vtkFiles/geometry_<k>.vtu` (Tet10 Lagrange, point data v),
    `geometry.pvd`, `fingers_<k>.vtu` + `fingers.pvd` (the two fingers per frame as hexahedra of their bounding
    boxes; the 2 mm rounding is not drawn), frames numbered over all pinches; `plan.csv`
    (per pinch: θ, s, d, prescore, iou_pred, iou_plant, |F_A|, |F_B|, steps, folded, remeshed).
  - `topview_gif(file, history, letter, g)`: per frame the shadow (grey), the matched target outline (red dashed),
    the two finger rectangles (blue), pinch number and IoU; 20 fps.
  - `xmas_figure(out, histories)`: `xmas.png` (four final shadows, X — gap — M A S) and `xmas.gif` (letters advance
    pinch by pinch together).
  - `gripper_render.py <letter dir>`: as `probe_render.py` (vtk offscreen): mesh coloured by |v| with edges, fingers
    translucent blue, view from above at 35°; `paraview_view.gif`, `paraview_end.png`.
  - `xmas.jl main(; out="/home/user/gripper_letters", letters=(:X, :M, :A, :S))` runs `sculpt` per letter, writes all
    of the above and `README.md` (set-up, per-letter final IoU, pinch tables, run times, the spike numbers).
- [ ] **Step 1: Smoke run** `xmas.jl` on :X with coarse settings (`plant_elem=5, planner_elem=5, max_pinches=2`) to
  `/tmp/claude-0/s/755775517163/scratchpad/gripper/smoke`; check every file exists and the GIFs open.
- [ ] **Step 2: Full run** of all four letters (background, ~30–60 min); check README numbers against `plan.csv`.
- [ ] **Step 3: Render** `python3 gripper_render.py /home/user/gripper_letters/<L>` for each letter.
- [ ] **Step 4: Commit** — `feat(gripper): X MAS driver, views and renders`.

### Task 10: Notes, suites, push

- [ ] **Step 1:** Run `test/probe_fingers_test.jl`, `test/gripper_letters_test.jl`, `test/probe_test.jl`,
  `test/probe_stress_test.jl`, `test/squeeze_system_test.jl`; all PASS (record counts).
- [ ] **Step 2:** `claud_docs/CLAUDE.md` section "Gripper letters (2026-12-18)"; `claud_docs/memory.md` entry with the
  spike numbers, final IoUs, run times and limits seen.
- [ ] **Step 3:** Commit and push `features/gripper_letters` (retry up to 4× with backoff).
