# Gripper letters "X MAS" — design

2026-12-18. Status: written, awaiting the owner's approval. Branch `features/gripper_letters` (from
`features/level_set_contact` 598b060).

## Intent and why

A demo showing that the FE model can control a manipulator. A parallel-jaw robot gripper pinches cubes of
viscous material into the letters X, M, A, S, one cube per letter. Before every pinch, a planner uses the FE model to
choose where to put the gripper, at which angle and how far to close it. The result has to read as letters in the xy
plane (the outline seen from above). The demo is the story "the model is in the loop and picks the moves", not
hand-tuned motions replayed.

Owner's words (2026-12-18): "consider the indentors as flat cuboids this mimics the two fingers of a robot gripper";
"β_c = 100, β_table = 1"; "The two probes pinch the material"; "I need the letters in the xy plane"; "A. A cut-out
seen from above"; A without a hole is fine; "consider this as a demo showing how the fem model could be used for
controlling a manipulator to make letters"; planning approach 1 chosen ("plan 1 is good").

## Decided

| Item | Decision | Source |
|---|---|---|
| Indenters | two flat cuboid fingers of a parallel gripper, opposed and parallel | owner |
| Slip | fingers β_c = 100, table β_b = 1 | owner |
| Motion | fingers move only in the xy plane; they pinch (close toward each other) | owner |
| Letters | X, M, A, S, each from its own cube; the outline seen from above is the letter | owner |
| A | solid (no hole): pinching cannot make one | owner (accepted) |
| Retract | each pinch is its own run from the shape the last one left: opening the gripper = ending the run (Stokes stops when the load does, so no release rule is needed) | owner (accepted) |
| z-bulge | irrelevant: incompressible material rising is fine, only the xy outline counts | owner |
| Control | approach 1: the FE model plans one pinch at a time (below) | owner |

## Goals, non-goals, anti-goals

Goals
- Four final shapes that read as X, M, A, S from above, with each pinch chosen by the planner from FE predictions.
- A presentation package: per-letter top-view GIF (outline, target letter, fingers), 3D GIF with the fingers drawn,
  ParaView series with the fingers as surfaces (as in the volume-fill views), a combined "X MAS" picture and GIF, and a
  per-pinch table (action, predicted and achieved match, finger forces).
- Closed loop: the cube that "really" deforms (the plant) is a finer mesh than the planner's model; the planner sees
  its prediction miss and corrects on the next pinch.

Non-goals
- Sensitivities with two fingers (the single-probe sensitivities stay as they are; two fingers raise an error).
- Contact release, finger rotation or vertical finger motion during a pinch, real time, a hole in A.
- Gradient-based planning (approach 2) — a later add-on, if any.

Anti-goals (a failure even if it runs)
- Hand-picked pinch sequences presented as planned.
- Any change in the existing single-probe or plate results: `simulate_probe` and `simulate` stay bit-identical
  (probe tests 332, stress test 354, squeeze_system tests must pass unchanged).
- Letters that only an informed viewer can read.

## Approaches (picked: 1)

1. **Plan with the FE model, one pinch at a time (picked).** An action is (gripper angle θ, line position, closing
   distance d). Before each pinch, a cheap kinematic estimate ranks many candidate actions; the FE model simulates the
   best K on the current shape and the one whose predicted outline matches the letter best is executed on the plant.
   Shows "the model controls the manipulator" directly; needs no new derivatives.
2. Gradient-based optimisation of the pinch sequence: needs derivatives of the outline with respect to the action
   (not available; non-smooth when the contact set changes). Most elegant, riskiest for a demo.
3. Hand-designed sequences, FE only simulating: quickest, but the model controls nothing (fails the intent).

Also rejected: a 2D plane-flow model (fast, but in-plane incompressibility pushes the material sideways instead of up,
and the owner asked for a cube).

## Physical set-up (builder may tune within the stated ranges; my calls, marked ⓒ)

- Cube 40 × 40 × 40 mm on the table z = 0, centred at the origin ⓒ (paper 1's height). η = 100 (paper 1), β_c = 100,
  β_b = 1, free top and sides.
- Fingers ⓒ: rounded cuboids, 10 mm wide (along the contact face), 5 mm thick (along the closing axis), from z = −5 to
  z = 60 (through the table plane and well above any bulge), edges rounded with r = 2 mm (a sharp box has no normal at
  its edges and the contact projection would misbehave there). Contact face normal = the closing axis.
- Action ⓒ: angle θ of the closing axis e = (cos θ, sin θ, 0) in [0°, 180°); line offset s: the line through the
  current outline's centroid along e, shifted by s along e⊥; closing d per finger. Each finger is first placed where
  it just touches the material along the line (closest candidate node at distance 0 within the contact tolerance; the
  touching nodes are the start set, so no face is snapped onto the finger by projection in step 1; self-centring jaws:
  the pre-contact slide of the object is not modelled), then both close by d at equal and opposite speed. All finger velocity
  components are prescribed (velocity control): ±v e in xy, 0 along e⊥, 0 in z.
- Step ⓒ: 0.5 mm of finger travel per step (dt 0.5 s at 1 mm/s; Stokes has no time scale besides the geometry
  update). d ∈ {2, 4, 6} mm per pinch ⓒ. The fingers never come closer than 8 mm (no pinch-through, no finger overlap).
- Why a pinch is asymmetric at all: both fingers move at the same speed relative to the gripper, but the table is
  slippery (β_b = 1), so the cube slides until the two finger forces nearly balance. A finger on a thin lobe or corner
  then sinks in further than one on a broad face. The planner exploits this; the spike (below) measures how much.

## Target letters ⓒ (40 mm square centred at the origin; notches ≤ ~14 mm deep, ≥ 10 mm wide = finger width)

Stylised to what flat fingers can make (owner can change them; they live in one table in the code):

```
 X: square minus four V-notches at the side midpoints, depth 12, opening 24
    X = square − {y > |x|+8} − {y < −|x|−8} − {x > |y|+8} − {x < −|y|−8}           area 1024 (start IoU 0.64)
 M: square minus a top V-notch (−10,20)(0,8)(10,20) and a bottom slot x∈[−6,6], y∈[−20,−6] with a pointed end at
    (0,−2)                                                                         area 1288 (start IoU 0.81)
 A: square minus the top corners (−20,20)(−20,0)(−6,20) and mirror, minus a base slot x∈[−6,6], y∈[−20,−8]
                                                                                   area 1176 (start IoU 0.74)
 S: square minus a right notch x∈[6,20], y∈[0,10] and a left notch x∈[−20,−6], y∈[−10,0]
                                                                                   area 1320 (start IoU 0.83)

   X            M            A            S
 ██  ██      ███  ███       ████       ██████
 ███ ███     ████████      ██████      ███
   ███       ████████     ████████     ██████
 ███ ███     ███  ███     ███  ███        ███
 ██  ██      ███  ███     ███  ███     ██████
```

## Components

1. **Rounded-cuboid finger** `RoundedBoxProbe(half_sizes, radius; yaw=0)` in `src/solver/probe.jl`: exact signed
   distance, gradient, Hessian, closest point and its Jacobian, size; the AbstractProbe interface the solver already
   uses. Exported.
2. **Several probes in one solve** (`src/solver/probe_system.jl`): generalise `ProbeSystem` from one probe to N
   (unknowns stay z = [a_0; p; λ], one multiplier per candidate; each active candidate has an owner probe; unit
   responses 3N; slip only on faces whose nodes are all active on the SAME probe; a candidate joins the probe it is
   inside; a node inside two probes is an error). N = 1 must be bit-identical to today. New entry point
   `simulate_probes(mdl, scene, probes, x_ps; probe_velocity, ...)`: velocity control only (3 × n_steps per probe), no
   sensitivities, start set per probe = candidates on it (each must touch at least one node), returns per-probe
   forces, positions and contact histories plus what `simulate_probe` returns. Exported.
3. **Table-edge contact** (opt-in, `table_contact=true`, used by `simulate_probes`): the table nodes on the free
   boundary become contact candidates with their x, y velocities (z stays 0). Needed because the fingers reach below
   the table plane and would otherwise sweep over the cube's bottom edge, which today throws ("cannot be in contact").
   Off by default: existing runs unchanged.
4. **Remeshing from the deformed shape** (experiments): deformed mesh → narrow-band signed distance on a grid (inside
   test by linear sub-tets through the mid-nodes, 8 per Tet10, since the deformed P2 edges are curved; distance to the
   boundary's linear sub-triangles, 4 per Tri6) → the perception-like band field of `_blob_field` → `mesh_from_field` → Stokes
   model (the `blob_stokes` construction). Serves two uses: the planner's coarse model of the plant's current shape
   (every pinch) and **remeshing while deforming** (owner, 2026-12-18: "the pipeline should be able to remesh while
   deforming if elements fold"): during any pinch, plant or planner candidate, the run pauses at the first step where
   an element next to the contact folds (det J changes sign at a quadrature point; the owner's fold, 2026-12-17) or
   its worst mean ratio drops below 0.15 ⓒ (before a fold at
   a quadrature point), the reached shape is remeshed, each finger is backed off along its axis to just touch the new
   surface (the new boundary can sit up to ~Δ/2 off the finger), and the pinch continues with the remaining closing
   distance. A fold that still happens is handled the same way from the last good step. Found 2026-12-18: the forward
   Stokes model has no remesh yet (memory.md 2026-12-17: "not started"); `occlusion-fill`'s monitor and interior
   remeshers serve the elastic volume update only and keep the surface, while pinch folds are surface elements at the
   finger edges, so this full remesh is new. The initial cube comes through the same path (box signed distance), so
   every model has the same boundary sets (free surface = contact pool, table = bottom).
5. **Outline and match** (experiments): top-view shadow = union of the boundary faces projected on xy, rasterised at
   0.25 mm ⓒ; match = IoU with the letter mask, maximised over translations of the target within ±4 mm ⓒ (the cube
   slides on the table; no rotation search in v1, the rotation drift is reported).
6. **Planner** (experiments): candidates θ ∈ {0, 22.5, …, 157.5}°, s on a 4 mm grid across the outline, d ∈ {2,4,6}
   (≈ 8 × 9 × 3 ≈ 200) ⓒ. Kinematic pre-score per candidate from the shadow alone: area of the fingers' sweep that
   removes excess material minus the area that removes letter. The best K = 12 ⓒ go to the FE model (planner mesh,
   elem 4 mm ⓒ); a candidate that folds or fails is infeasible. Execute the best predicted IoU on the plant (elem 3 mm
   ⓒ); stop when no candidate improves the predicted IoU by ≥ 0.005 or after 10 pinches ⓒ. Log both scores of every
   evaluated candidate (where the FE model overrules the kinematic ranking is part of the story).
7. **Driver and views** (experiments): `xmas.jl` runs the four letters; `gripper_render.py` (vtk offscreen, as
   probe_render.py) draws the 3D GIF with the fingers; top-view GIFs with Plots; ParaView series with a finger
   surface series (`fingers.pvd`); `xmas.png`/`xmas.gif` and a README in the output folder.

## Order of work and decision gates

1. Finger shape + N-probe solver + table contact, with tests (below).
2. **Spike (gate):** one centred pinch on the cube at plant resolution (no remesh yet): where the quality trigger
   fires, notch depth and shape vs d, lateral bulge, run time; one corner-versus-face pinch to measure the asymmetry. If the plant folds before d = 4 mm, revisit
   finger rounding, step size or element size, and stop to ask the owner if that does not fix it; otherwise go on and
   report the spike's numbers with the results.
3. Outline/match, letter masks, remeshing, with tests.
4. Planner and closed loop; then the four letters, views, README.
5. Notes (CLAUDE.md, memory.md), commit and push per step.

## Tests

- Finger: φ, ∇φ, H and the closest point against brute force / finite differences, yaw equivariance, |∇φ| = 1.
- N probes: one probe through `simulate_probes` = `simulate_probe` under velocity control (1e-12); a centred pinch on
  a symmetric mesh is mirror-symmetric, F_A = −F_B mirrored, the centroid does not move; volume change small; table
  contact nodes stay on z = 0; every active node on its finger. Existing probe (332), stress (354) and squeeze_system
  suites unchanged.
- Outline/match: cube → 40 × 40 square (area within the raster error), IoU(self) = 1, a known shift recovered.
- Remesh: cube volume within 1 %, shadow IoU ≥ 0.98 against the analytic square; remesh of a pinched cube: volume
  within 1 %, shadow IoU ≥ 0.97 against before.
- Planner smoke test: target = the plant's own result of one known pinch; the planner finds an action within one grid
  step of it and reaches IoU ≥ 0.95 in ≤ 2 pinches.

## Constraints and risks

- Folds at the finger edges on deep pinches: remeshing while deforming (component 4), rounded edges, 0.5 mm steps.
- Reachability: one-sided notches (A's base slot) rely on the asymmetry above; greedy planning may stall in a local
  optimum. Mitigation: a 2-step look-ahead over the top 3 when no single pinch helps (add only if needed). The letters
  may stay rough; the IoU is reported honestly.
- Remeshing smooths the shape (field spacing 0.5 mm for the plant ⓒ, 1 mm for the planner ⓒ; marching cubes bevels
  edges by about one voxel): the plant remeshes only on its trigger.
- Run time ⓒ estimates: planner candidate ~3 s (≈ 6.5 k nodes, 12 steps), 12 candidates ≈ 40 s per pinch; plant pinch
  ≈ 15–30 s; ≈ 8 pinches × 4 letters ≈ 30–40 min in all. Serial; parallel candidates later if needed (Pardiso and
  Gmsh threading make it risky).
- Gmsh runs in-process here (no CLI): its mesh can depend on the folder; each remesh uses a fresh temp folder.
- Forces are in kg·mm/s².
- Output folder ⓒ: `/home/user/gripper_letters/` (outside the repo, as the stress-test results), one folder per letter.

## Left to the builder

Code layout inside `experiments/stokes/gripper/`, how candidates are generated within the stated grids, the exact
kinematic pre-score formula, plotting style, file formats of the logs, and the remesh's distance algorithm (as long as
the remesh tests pass).
