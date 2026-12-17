# Contact-set update from the probe's level set — plan and critical review

2026-12-17, branch `features/probe`. Owner: "Contact set update. This should be done based on the implicit
representation of the geometry of the probe. If any node lies inside the probe ie negative sdf point projected on
the surface of the probe and force applied", "This is done every iteration", "Read notes on volume update with
surface fill before going on with this", "once plan is made review it critically".

Reading of "every iteration": every time step of `simulate_probe` (so every forward run of a fit, every GN
iteration included). Not "once per GN iteration with a fixed set inside the run".

## 1. What the code does today (measured)

`simulate_probe` keeps one contact set for the whole run: the top faces whose nodes ALL lie on the probe at the start
(`contact_faces`), one multiplier per node of those faces. Scratch `contact/drift.jl` (ne 6 Hex27 cylinder r 25 h 40,
η = β = 100, β_c = 80, probe pushed down at 1 mm/s for 30 steps of 0.1 s):

| Probe | contact nodes | gap of contact nodes after 30 steps | free nodes inside the probe |
|---|---|---|---|
| sphere R 50, 3 mm deep | 81 | 2.6e-5 mm (always outward) | none (closest 0.41 mm outside) |
| sphere R 16.7, 4 mm deep, ne 6 | 25 | 1.3e-4 mm | 20 at step 30, up to 0.18 mm deep |
| same, ne 10 | 81 | 1.6e-4 mm | none yet (closest 0.20 mm outside) |
| ellipsoid (35, 25, 20) off axis | 35 | 5.2e-5 mm | **19 from step 1** (0.06 mm), 51 at step 30, up to 1.95 mm deep |
| sphere R 16.7, 2 mm deep, ne 6 | — | — | run refused: no face lies fully on the probe |

Findings:
- Contact nodes drift OFF the probe, outward, by the forward-Euler chord error (tangential slide s per step leaves a
  gap ≈ s²/2R): small, but it grows linearly with the run.
- The face rule leaves nodes that `indent_mesh!` put ON the probe without a multiplier when their faces are not all on
  it (the off-axis ellipsoid: 19 nodes). They are inside the probe after the first step and go deeper every step: the
  existing curved-probe runs already let material pass through the probe.
- A small probe on a coarse mesh (the owner's 16.7 mm indenter, footprint 8 mm wide, elements 8.3 mm) has no contact
  face at all and cannot run.

## 2. Lessons from the volume-fill notes (memory.md 2026-12-01 … 12-04) and what they mean here

| Fill lesson | Here |
|---|---|
| Inside test needs a tolerance: a node put exactly on the surface came back "inside" by round-off and used up the push-out rounds | Activation test φ/|∇φ| < -tol·L (tol 1e-9, L the probe's size). A projected node is already active, so it is never re-tested. |
| Folds came from P2 mid-nodes placed on their own (edge caps folded by one mid-node; a corner held inside the sphere while its mid-node and the other corner went onto it) | There every surface node was PLACED independently, moves up to 5 mm, and the guard held some nodes inside the probe. Here every node moves with one FE velocity field (as in the squeeze, which never folded) and the projection only removes the step's penetration (≤ 0.06 mm per step measured, ~1 % of an element). Every node inside is projected the same step, so no node is held inside. Still: a fold check after each projection (det J at every element node and Gauss point against the run's start), failing loudly. No guard, no halving: a fold here means dt or the mesh is wrong. |
| Corner normals from ∂V/∂x vanish on flat P2 faces | Not used: the normals come from the probe's level set at each node. |
| "the dough sticks to the sphere until it returns to the original state" (owner, for the fill) | The multiplier is bilateral, so contact here sticks: no release. Release (tension λ > 0, or the fill's "back at the start position") is the owner's decision, not built. |
| A test fixture that never exercises a change lets a broken change pass | Tests must have nodes entering mid-run, and be checked to fail with the update switched off. |

## 3. Design

**Candidates.** Boundary nodes that can touch the probe: the nodes of the top faces (`IEN_top`), of the side faces
(`IEN_sides`, where the mesh has them) and `side_nodes`, keeping only nodes whose three velocity components are all
free (this drops the table nodes, u_z = 0). Contact faces are taken from the pool [IEN_top IEN_sides].

**Active set A** (nodes with a multiplier). Start: `nodes` if given, else the nodes of `faces` if given, else every
candidate on the probe (|φ|/|∇φ| ≤ tol·L). With the update on, a node (candidate or not) inside the probe at the start
is an error ("fit the mesh with indent_mesh! first").

**Each step** (forward Euler as now): solve with A; move X and x_p; then the update:
1. Every inactive candidate with φ/|∇φ| < -tol·L joins A (sticking: A only grows).
2. Any other node inside the probe (table, interior) → error: the probe went through the mesh or reached the table.
3. Every node of A moves to its closest point on the probe surface (this both places the new nodes and removes the
   outward drift of the old ones).
4. If A grew: contact faces = pool faces with every node in A (they carry the slip; a node of A on no such face carries
   only its multiplier), and the factorization is re-analysed (see review item 6).
5. Fold check of the elements touching nodes of A.

**System on a fixed pattern.** One multiplier unknown per CANDIDATE, so the pattern never changes: an inactive
candidate's row is K[λ_k, λ_k] = 1 with no coupling and G row 0 (λ_k = 0); an active one has the -n_k couplings and
a zero diagonal. The slip pairs, face mass and positions are recomputed only when A grows (pairs of nodes on one
boundary face are always inside the element pattern). No rebuild, the sensitivity work arrays keep their size
(except the face mass derivative, resized).

**Closest point.** Flat: z = (y₁, y₂, 0), J = diag(1, 1, 0). Sphere: z = R y/|y|, J = (R/|y|)(I - ŷŷᵀ). Any other
level set (ellipsoid): Newton on [z + t∇φ(z) - y; φ(z)] = 0 from the radial guess; J = A⁻¹ - A⁻¹ggᵀA⁻¹/(gᵀA⁻¹g),
A = I + tH(z), g = ∇φ(z); error if Newton does not converge.

**Sensitivities.** A projected node: X_k ← x_p + z(X_k - x_p), so dX_k ← dx_p + J (dX_k - dx_p). Inactive candidates
contribute nothing (normals 0, λ 0). Exact for the discrete map at a fixed activation history.

**API.** `simulate_probe(...; faces=nothing, nodes=nothing, contact_update=true)`; `contact_update=false` is
today's fixed set (no projection). New outputs `contact_history` (the active nodes of each step's solve; the order of
that step's `contact_pressure`) and `projection` (largest projection move per step, mm); `contact_nodes` and `faces`
are the set after the run, which `estimate_window` commits (`ProbeContact` gains `nodes`). `indent_mesh!` and
`contact_faces` unchanged; their docstrings lose "the contact set stays fixed".

**Tests.**
1. Closest point: on the surface, along the normal, J against finite differences, inside and outside points, three
   shapes.
2. Flat probe: update on = update off = `simulate` (no node enters; the projection is a no-op to round-off).
3. Entry: off-axis ellipsoid and the R 16.7 sphere: no node inside the probe at any step, A grows, the active nodes on
   the probe to 1e-9·L, power balance F·u_p = dissipation at a step with isolated active nodes. With the update off the
   same runs leave nodes inside (the test can fail).
4. Sensitivities: whole-run central differences with nodes entering mid-run (the ±ε runs must have the same history),
   force and mixed control, three parameters.
5. Two windows = one run with entries in both windows.
6. A node inside at the start → ArgumentError; a table node reached → error.
7. Side faces: the pool's face mass over the whole top and side of a Gmsh Tet cylinder = its area.
8. The fold check on a hand-inverted element.
Existing tests that compare `contact_nodes` with the start faces change; every identity and finite-difference check
should hold as it is.

## 4. Critical review

1. **The discrete run is discontinuous in θ where the activation step changes.** A node that enters one step later
   moves one step with the free-surface velocity instead of the constrained one; projection removes the normal part
   of the difference, not the tangential part: a jump of order dt·Δv_t (estimated ~0.01 mm at 1 mm/s, dt 0.1; not
   measured). The sensitivities are exact only at a fixed history, so the fit's cost has small steps the gradient
   does not see. GN/LM line searches can stall on one. Inherent to node-wise activation (a penalty or smoothed contact
   would avoid it, at the price of a different formulation). Action: measure the jump in the build; report it;
   finite-difference tests must hold the history fixed.
2. **Activation is one step late.** The step in which a node enters solves without it, so under force control the
   probe meets one step's less resistance, then a ring of nodes (structured meshes are axisymmetric: 20 nodes at once
   in the R 16.7 run) joins together and C jumps: expect a sawtooth in u_p and F_n. Re-solving the step after
   activation does not help: at the step's start those nodes are outside, and a bilateral constraint on a node with a
   gap holds it off the probe. Action: measure the sawtooth; dt·|u_p| small against the element size is the user's
   lever; say so in the docstring.
3. **No release.** Bilateral contact pulls material along when the probe retracts (λ > 0, tension). Fine for pressing
   (every run so far); wrong for unloading unless the dough really sticks. Action: owner's decision; λ > 0 is visible
   in `contact_pressure`.
4. **Slip is still face-quantized.** A node of A on no fully active face has no tangential traction, so the rim of a
   growing footprint slips freely and C steps when a face completes. The normal constraint is node-wise (finer).
   Partial faces have no exact integral from nodal data. Action: document; accept.
5. **Side contact on structured meshes has no slip** (they have no IEN_sides). Action: warn once when a node off the
   top faces joins A on a mesh without side faces.
6. **Pardiso fixes its pivoting at the symbolic analysis**, done once per pattern with the values of the first step.
   With the fixed pattern a λ diagonal switches 1 → 0 when its node joins: the analysis's matching no longer fits, and
   `_probe_solve!` gives up silently after 5 refinement rounds. Action (found in this review): re-analyse when A
   grows (one analysis per change step, ~one factorization's cost); the same for UMFPACK (fresh `lu`).
7. **Projection changes the volume of an incompressible material.** An entering node's sliver inside the probe is
   deleted; an active node's drift away from the probe (into the material) is undone, which gives volume back.
   Action: report the volume change against the run without the update.
8. **The projection of active nodes goes beyond the request** (the owner asked for nodes inside). Active nodes drift
   outward, never inside, so the request alone would leave the gap to grow. Kept: it costs nothing and keeps Γ_c on the
   probe, but it changes today's curved-probe results by ~1e-4 mm. Flag it.
9. **`faces` changes meaning with the update on:** a user subset of faces is only the start; nodes outside it join when
   they enter. `contact_update=false` keeps the old meaning exactly.
10. **`contact_pressure` alignment changes** from `contact_nodes` to `contact_history[it]`. With the update off they
    are the same, so old callers of the fixed set see no change.
11. **The fold check covers only elements touching the contact.** A fold elsewhere (the Euler step) stays unchecked, as
    today.
12. **Side faces from Gmsh**: IEN_sides' node order is assumed to match the surface basis, as IEN_top's does. Test 7
    checks the face mass before the pool relies on it.
13. **The initial-inside error** blocks a start with the probe overlapping a flat-topped mesh. That is intended:
    projecting a 3 mm overlap onto surface nodes alone is exactly the fill's independent placement that folded edges.
14. **Rebuilding the system on each change instead** (reusing `_probe_system` as it is) was considered: simpler code,
    but the pattern build is ~1.4 M (ne 6) to ~6.5 M (ne 10) COO entries plus a fresh symbolic analysis and new
    sensitivity work arrays at every change step, and rings of nodes enter every few steps. The fixed pattern wins.
15. **Cost per step**: one level-set test per node, a projection per active node, the fold check (~10⁴ 3×3 determinants)
    and, on change steps, a re-analysis. Small against the ~170 ms factorization step (ne 6), except change steps.

## 5. Not in this build

Release rule (owner); partial-face slip; smoothed/penalty contact; activation before contact (a touch tolerance, as
the fill's 0.25 mm): with a bilateral multiplier it would hold nodes off the probe.

## 6. Built (2026-12-17) — results

As designed in Section 3. Measured on the structured ne 6 cylinder (r 25, h 40), β_c 80, dt 0.1, unless noted.

- **Entry runs, update on:** no node inside the probe at any step (worst −1e-14 mm), active nodes on the probe to
  round-off. Sphere R 16.7 at 4 mm, 1 mm/s: 25 → 45 nodes; ellipsoid off-axis: 54 → 70; R 16.7 at 2 mm: 9 → 25
  (the old face rule had no face there and refused the run). Projection ≤ 0.044 mm (≤ one step's motion).
  Without the update the same runs end with nodes 0.18 mm (R 16.7) to 1.1 mm (ellipsoid) inside the probe.
- **Activation jump, no sawtooth:** R 16.7 pushed with 12 kN: 12 nodes join at step 17, 8 at step 18; |u_z| drops
  1.56 → 1.28 mm/s at the first, then changes < 1 % a step again. Nodes never leave (no release), so no sawtooth.
  At 6 kN nothing joins in 30 steps (nearest free node 0.19 mm off at the end).
- **Sensitivities with entries:** whole-run central differences agree to ≤ 4e-8 (positions), ≤ 4e-7 (moment) on the
  ellipsoid in mixed control while 7 nodes join over 8 steps; the contact history is the same at ±ε (the derivative
  holds the discrete set fixed; a step of θ that moves an entry to another step makes the run jump).
- **Two windows = one run** with entries in both: positions and forces to 1e-12.
- **Flat probe:** update on = off to 1e-12 (no node ever enters; projection ≤ 1e-12 h).
- **Fold check:** the structured cylinder's Hex27 elements have det J < 0 along one corner edge before any motion
  (2·ne² elements, −0.09 of their largest det J; element 186 at ne 6 −0.52 at 3 points). The first rule (ratio to the
  start) fired on such a point turning positive at step 30 of the R 50 run. Kept rule: a point valid at the start that
  changes sign. A hand-inverted element throws.
- **Side faces (review item 12):** the Gmsh cylinder mesher read the "Lateral" faces and dropped them, so `IEN_sides`
  kept its default, an uninitialised 4 × 1 matrix (the structured cylinder too). Fixed: the Gmsh cylinder stores them,
  the default is 0 × 0, and the pool also reads a cuboid's front/back/left/right faces (`MeshgridCuboid` has no
  `IEN_sides`; the first build would have thrown on a cuboid). Top area π r² and side area 2π r h to 1e-3 on the Gmsh
  Tet cylinder. A 6 mm sphere pushed 2 mm into its wall at mid-height: 1 → 6 nodes, none inside, no contact face yet
  (footprint < one face), M = 0. Under force control the one-node start is refused (C singular tangentially), as meant.
- **Volume:** the update removes a little more volume when nodes join (R 16.7: −1.1e-2 % vs −8e-4 % without; the
  ellipsoid −1.1e-2 % vs −5.5e-3 %).
- Tests: `test/probe_test.jl` "contact set update" (137 checks; the file 332, ~2.8 min).
