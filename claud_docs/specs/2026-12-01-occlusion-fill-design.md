# Filling occluded surface at the volume update — design

2026-12-01. Status: approved by the owner (2026-12-01: "I think we have everything now"); builder check done, its
questions answered here or by the owner. Built on branch `occlusion-fill`.
**Revised 2026-12-01 (later), owner, after the illustration** (artifact "Occlusion fill"): camera matching along the
node's normal instead of the patch, a partial-observation patch instead of patch growth (§2); the indentor only while
in contact, push-out included (§3). The probe's own matching (patch test) is left as it is until it has been tested
(owner: "Let's leave as is and see how things test out").
Conversation: Claude Code session of 2026-11-30/12-01 (owner's notes on a visibility parameter, then the decisions
quoted below).

## Intent

The indentor, its shaft and other objects (a hand, the robot) hide parts of the material surface from the
cameras. At each window start the volume update moves the FE-predicted mesh onto the observed surface. Today a
hidden surface node is traction-free there: the pseudo-elastic solve places it. This design replaces that with an
explicit fill: every free-surface node gets a visibility v from the data, seen nodes move onto the observation,
nodes on the edge of a hidden region are blended by diffusion so the surface stays smooth, and nodes with no
information keep the FE prediction. The indentor counts as an observer while the force says it touches the
material.

Why (owner): "this is the solution for handling occlusions by the indentor and other objects."

## What is decided today (handoff) and what this changes

| Today (handoff) | With this design |
|---|---|
| §2.4 item 3: external occluders (shaft, handle, operator) → left undefined | hidden surface is filled at the volume update (v rule below) |
| §2.5 case 3: under the probe, window-start material minus the probe; gaps wider than τ between the window-start surface and the probe stay | the probe is an observed surface during contact: gap nodes within the patch are pulled onto it (owner's question, 2026-12-01) |
| §2.6 / `volume_update.jl`: unobserved surface nodes traction-free; interior by a compressible pseudo-elastic solve | every free-surface node gets its displacement from steps 2–3 (v = 0 nodes held at the prediction); the interior by a Poisson solve, the pseudo-elastic one kept for comparison until it can be phased out |
| §2.6: estimation cost excludes unobserved surface | unchanged: the cost still uses only gated pairs (the v = 1 camera nodes) |

The handoff (§2.4, §2.5, §2.6) is updated once the owner approves this document.

## Goals, non-goals, anti-goals

- **Goals:** a smooth, closed FE surface after every volume update, whatever hides part of it; the indentor's
  contact enters as an observation; hidden regions keep the model's prediction where nothing is known.
- **Non-goals:** filling holes in perception's field φ_s (perception is unchanged); using filled nodes in the
  estimation cost; the FE forward model's own probe contact (the indentation model is separate work); the
  initial mesh at t = 0 (`mesh_from_field` keeps its own closing).
- **Anti-goals:** made-up surface that is presented or scored as measured; a step (kink) in the surface at a
  hole's edge; anything shape-specific (no rim/side/top node sets: the framework is for arbitrary shapes as the
  cameras see them).

## Approaches considered

Literature (both read 2026-12-01, `SMEAR-Notes/Literature/Research_Papers/mesh_manipulation/`):
- Davis, Marschner, Garr, Levoy, "Filling holes in complex surfaces using volumetric diffusion", 3DPVT 2002:
  blur a signed distance field and composite the observed values back with a confidence weight w_s each
  iteration (d_i = w_s d_s + (1 − w_s) d̂_i); shown equivalent to the heat equation; computation limited to a band
  near holes; seen-empty space as a weak second source (α) stops wrong bridges.
- Guo, Li, Weng, Zhuang, "Filling holes in complex surfaces using oriented voxel diffusion", ICMLC 2006: carry
  each voxel's distance along its own direction, d₂ = d₁ + (P₂ − P₁)·(−v₁), i.e. extend the tangent plane into
  the hole; keeps a right-angle corner sharp where Davis rounds it.

Ways of building it:
1. **(A, chosen by the owner) Everything on the FE side.** v from the patch test against the field's crossings;
   the probe surface at its measured pose as a second observed surface while in contact; diffusion of the
   displacement over the FE surface mesh; then `volume_update!`. The probe part gives the same geometry as §2.5
   case 3 (window-start material minus the probe), computed on the window-start FE mesh directly (inferred, not
   tested).
2. **(B) Indentor through perception's combined field (§2.5).** The patch test runs on the crossings of the
   combined field, so contact nodes come out seen. Keeps §2.5 as decided, but needs the window-start FE mesh sent
   to perception and `combine_fields` in the per-step run, neither of which exists.
3. **(Dropped) Diffuse φ_s in the voxel grid, as the papers do.** It fills the field, not the mesh, has no way to
   say "stay at the prediction", and the made-up surface would feed the pairing and the cost.

What the design takes from the papers: Davis's split into observed voxels (composited back) and invalid ones (only
blurred) becomes v = 1 and 0 held, in-between nodes diffused; his band becomes the patch reach; the settled state
of his iteration is solved directly. Guo's tangent-plane extension is what the existing
pairing already does for a node next to seen surface (the plane through the crossing, d = n_c·(c − x)).
Diffusing the displacement rather than positions keeps the predicted shape, sharp edges included, inside a
filled region (inferred).

## Scope (owner, 2026-12-01)

Hole filling is part of the volume update. Owner: "Volume update has multiple steps:
1. search for node to surface matches and assign v
2. update nodes v = 1 and v = 0
3. fill holes and update nodes v ≠ 0 or 1
4. move internal nodes if needed."

So `volume_update!` itself becomes these four steps (§2–§5 below), taking the model at its window-start geometry,
the field (`(; phi, grid)`), the gate, optionally the candidate nodes, and optionally the contact flag, probe pose
and probe mesh; for inspection and tests it also returns each node's v and u. Today's normal-constraint solve
(`volume_update!(mdl, nodes, normals, d)`) stays callable for comparison (§5). Nothing in `src/` runs a window
start yet (only tests and `experiments/elasticity/benchmark.jl` call `volume_update!`); the window-start driver is
separate work, with the owner's open choice between a loop around the volume update and one pass (smearPerception
`todo.md`).

## The design

Runs at each window start, on the FE mesh at its predicted (window-start) geometry and the perception step of
that instant (`PerceptionStep`: φ_s and grid, `contact`, `probe_pose`).

### 1. Candidate nodes

An argument, as in `volume_correspondences`; by default all free-surface nodes of the mesh (the nodes of its
free-surface faces; `MeshgridObserved.IEN_free`), since the indentor works on the top surface and the framework
has no shape-specific node sets. Outward normals n̂ from `_boundary_normals`. Table nodes keep their u_z = 0
constraint as today.

### 2. Visibility from the cameras (owner, 2026-12-01)

Owner: "looking at voxels with observed surfaces in the patch. If there is no surface it is 0; if we have a point
to surface match where the normal gate passes then it is 1; the rest would be between 0 and 1."

The crossings are `zero_crossings(φ_s, grid)`.

**Search along the normal (revised, owner).** Owner, on the closest gated point in a patch: "If the point is matched
with a vertical wall there could be a point that is closest since that agrees with the normals but still that could
not be the match. We need to confine the search direction somehow", then "it should be x ± t n", "we could do a
patch along the normal so a narrow corridor". The owner rejected a band-width parameter L. So the search region of
node x with outward normal n̂ is the corridor x ± t n̂: crossings c with |t| ≤ cap, t = n̂·(c − x), and a lateral
distance ‖(c − x) − t n̂‖ ≤ w, the voxel size Δ (Claude's call: about one crossing per Δ² of surface, so the
corridor holds a few). Of these, the one with the smallest |t| whose normal faces the same way (n̂·n_c > 0) is the
node's crossing; one facing away is the far side of the body and is skipped, as is a NaN normal.

| Node's corridor holds | v | Target displacement u_obs |
|---|---|---|
| a same-facing crossing that passes the normal gate | 1 | onto the plane through the crossing, along its normal: d = n_c·(c − x), u_obs = d n_c (as `volume_correspondences`) |
| a same-facing crossing that fails the gate | in between (0 < v < 1) | none of its own: the diffusion alone places it (owner, 2026-12-01: "the crossing is determined by the diffusion step") |
| none, but a crossing within the partial patch (a cube of edge 10 mm centred on the node) | in between | none: partly observed, the diffusion places it (owner: "this can trigger a search in a 5x5x5 / 10x10x10 patch for neighboring points if there are surfaces then v = 0.5") |
| none at all | 0 | none: the node stays at the FE prediction (owner: "no info is available on this") |

The gate's angle is the one of `GatedClosestPointCost` (5°); its patch is no longer used for the cameras here. The
partial patch makes a node next to a hidden region (behind a hand, say) in between, so the surface goes from the
measured surface to the prediction over one ring of nodes instead of a step. It replaces an earlier idea of making
a v = 0 node next to a v = 1 node in between (dropped).

*Superseded by the corridor (kept for the record):* the first version used the patch of `GatedClosestPointCost`
(no crossing: 0; gated closest crossing: 1; crossings, none gated: in between), grown up to a cap where φ_s at the
node was defined (below).

Owner, on the edge of a hidden region: "the 5x5x5 patch would potentially see a part of the observed surface
but fail the normal gate. A point like this should get a non-zero v and be updated from diffusion to get a smooth
surface." The value of an in-between v does not enter the fill, since the diffusion alone places the node; it is a
label (Claude's note: if it should matter later, it could weight how strongly a node follows its seen neighbours
against the prediction).

**Growing the patch (superseded: the corridor's reach `cap`, 10 mm, covers this case; owner, 2026-12-01: "if 5x5x5
does not give a definitive decision we can increase the patch and test, but this should be done efficiently").**
The case: the prediction has drifted further from the measured
surface than the patch reaches, so the patch holds no crossing although the cameras measured that piece of surface.
Held at v = 0 the node would stay in the wrong place, which is what the volume update exists to correct. Rule
(Claude's call on how):
- No crossing in the patch → read φ_s at the node (`sample_field`, one trilinear lookup).
  - NaN: nothing was measured near this spot (hidden) → v = 0, no growing.
  - Defined: the cameras measured surface within μ of the node → take the nearest crossing if it lies within a cap,
    then the same normal gate: v = 1 (target as in the table) or in between (placed by the diffusion).
- Efficient: the nearest crossing of every node is already found in one query inside `_gated_pairs`
  (`nn(tree, sim_t)`); its distance is the smallest patch that would hold it, so growing is accepting it within the
  cap, with no repeated searches. For the cube, "smallest cube" is the L∞ distance (a Chebyshev tree, or a check on
  the candidates); for the ball, the Euclidean one.
- Cap [not decided]: start at μ (10 mm in the rig config), since beyond μ the field is NaN anyway.
- Why the NaN check: without it a hidden node near a hole's edge would also grow onto the seen border, and the
  hidden region would be filled by extending the border's tangent planes instead of keeping the prediction.
- The estimation cost keeps its fixed patch; growing is for the volume update only.

### 3. The indentor

**Only while in contact (revised, owner: "proposed indentor is considered only if the contact flag is on").** With
the flag off the indentor plays no part at all, push-out included: a node the prediction put inside the indentor
stays there, since nothing measured says otherwise (owner, on where to push it: "this should be defined by the fem
mesh").

**Inside the indentor (revised, owner: "nodes inside the indentor still considered as seen because we can match
them with the indentor surface").** In contact, a node the cameras did not match (v < 1 after §2) that lies inside
the probe gets v = 1 and u_obs onto the probe surface (the same inside test as the push-out below).

**Contact (owner, 2026-12-01).** While the contact flag of the step is 1 (|F| above perception's threshold), the
probe surface at its measured pose is one more observed surface: nodes the cameras did not match (v < 1 after
§2) and not inside the probe run the patch test of `GatedClosestPointCost` against points on the probe surface, with the probe's outward normal reversed for the
gate (the material's outward normal faces into the probe). A gated match gives v = 1 with u_obs onto the probe
surface; probe surface in the patch without a gated match makes the node in between. Cameras lead: a node already matched to a
crossing keeps that match (§2.5's "the camera leads"). φ_s is fused from depth masked by the material mask, so
the probe is not in it except through a mask error; a camera crossing on the probe surface would then put the node
where the probe target puts it anyway, and the push-out below catches one inside the probe.

Frames: `probe_pose` (probe → world) comes from perception's TF chain to its world frame, the same frame as the
grid and so as the FE mesh (mm after the link's conversion). Only the probe's rigid body → STL transform is
missing (Constraints).

Why the force: during loading a node outside the probe can still belong on it (the prediction went too deep);
during unloading the material may have come away from the probe. Owner: when the material recovers more slowly
than the probe retracts, "the force experienced by the probe is zero or in the opposite direction." A pull still
means the material sticks to the probe, so the flag stays |F|-based, either direction (Claude's call; the owner can
restrict it to a push).

**Which part of the probe is the contact surface (open, owner 2026-12-01: "Let's leave as is and see how things
test out").** It is not decided explicitly: the nodes inside the probe, plus those whose 5 mm patch reaches the probe
with normals within 5°, plus the push-out, so the prediction, the patch and the gate decide it. Options discussed:
the camera corridor along the normal to the probe (reach 2.5 or 10 mm), a measured contact line from seen crossings
next to the probe, or overlap only. Left as is until tested.

**Push-out, while in contact (revised: was "always").** After the diffusion (§4), every free-surface node whose new position x + u lies inside the
probe gets u_obs onto the probe surface and v = 1, and the diffusion is solved again with these fixed. Moving
neighbours can put other nodes inside, so this repeats until no node is inside, at most 5 rounds, with a warning
naming the count if some remain (Claude's call). This is §2.5's "the probe only prevents penetration", and it
stops a filled region being pushed into the probe.

Contact flag 0 or −1 (unknown), or no probe pose (NaN until OptiTrack is recorded): the probe is not used (revised:
the first version still pushed out with the flag off).

### 4. Diffusion of the displacement

Over the free-surface mesh, on the displacement vector u (three components, one linear system with three
right-hand sides; Claude's call: a vector, so that neighbours with different normals mix without sign flips):

- v = 1: u_i = u_obs,i (fixed).
- v = 0: u_i = 0 (fixed: the FE prediction).
- 0 < v < 1: u_i = mean of u_j over the surface neighbours j of node i (no target of its own).

**Unobserved areas give the FEM surface to the diffusion (owner, 2026-12-01, "this is important").** In an
unobserved area (v = 0) the surface is the FE-predicted surface: u = 0 there. A node on the rim of an unobserved
area is therefore diffused between its observed neighbours (on the measured surface) and its unobserved neighbours
(on the FEM surface), so the rim is a smooth transition from one to the other. This is why the diffusion works on
the displacement from the prediction, not on positions.

This is the settled state of Davis's blur-and-composite iteration (observed voxels composited back, the rest only
blurred), solved as one sparse linear system rather than by repeated passes (Claude's call: same answer as passes run
to the end, no pass count to choose). It has a unique solution when every connected group of in-between nodes
touches a fixed node (v = 1 or 0). A group that touches none (e.g. the gate fails over a whole region) has nothing to
diffuse from: it is held at the prediction, with a warning naming its size (Claude's call).

### 5. Internal nodes (step 4)

Steps 2–3 set every free-surface node's displacement u (v = 1: onto its match, v = 0: zero, in between: the
diffusion). Table nodes keep u_z = 0 and move freely in the plane of the table, as today.

**Revised 2026-12-01 (later), owner: the quasi-elastic solve first.** "We did not work out the math of it. This is
a later step now test with elastic." `interior=:elastic` is the default; the Laplace solve below stays in the code
as `:poisson`, `[not decided]`, until its formulation is worked out with the owner. The Poisson-against-elastic
comparison is left out of the first experiment.

*Before the revision:* **A Poisson solve leads** (owner, 2026-12-01: "Poisson solve should be leading; the idea is to phase out the
pseudo-elastic solve, but this needs testing"): the interior displacement solves a Laplace-type equation, one
scalar system per component, with the surface displacements as fixed (Dirichlet) values. A diffusivity that stiffens
small elements is common in mesh moving and left to the builder to try if element quality needs it.

**The pseudo-elastic solve stays available** for comparison until testing shows it can go: today's solver with
every surface node fully prescribed (three constraints per node, which `_constraint_frame!` already supports).
The comparison (element quality via `mesh_quality`, volume change, and the next window's prediction) belongs in the
plan's tests.

Step 4 always runs (Claude's call: a scalar solve is cheaper than the elastic one, inferred, and skipping it
risks distorted elements next to the moved surface).

### 6. Estimation cost

Unchanged. `GatedClosestPointCost` already pairs only nodes with a gated camera match; filled nodes are made up and
stay out of it.

## Parameters (all [not decided], tuned by trial and error)

`max_angle_deg` (shared with the cost: 5°); the corridor's reach `cap` along the normal (start at μ, 10 mm) and its
width (the voxel size); the partial patch (a 10 mm cube); the patch edge or radius for the probe's patch test (shared
with the cost: 5 mm); perception's contact threshold (open since 2026-10-23); the density of probe-surface points.

## Constraints

- Window-start cost: the volume update itself takes ~20 ms (Pardiso, 2026-10-15). The fill should stay a small
  part of that (one sparse solve on the surface nodes); measure it.
- Shape-general: no node sets by shape; works on any mesh `volume_update!` takes.
- The indenter: `~/SMEAR-PhD/ft_sensor/indenter_spherical.STL` (owner's indenter, SolidWorks export; watertight
  after merging duplicate vertices; long axis +y, base at y = 0, tip a sphere r 16.674 mm; origin at a bounding-box
  corner; mm). The transform from the OptiTrack rigid body (`probe_pose`, probe → world) to this STL's frame is not
  known yet (handoff 2026-10-22); no recording has a probe pose yet, so the probe part can be tested only on
  synthetic poses for now.
- Off-the-shelf libraries where one fits (owner's guideline): e.g. MeshIO through FileIO (FileIO is already a
  dependency) for the STL, NearestNeighbors for the patch search (already used).

## Left to the builder

- Surface neighbours: from the free-surface faces (P2: the nodes sharing a face), or the mesh's boundary faces in
  general; uniform weights (Davis used a box filter).
- How probe-surface points and normals are produced (triangle centroids, vertices, denser sampling) and the inside
  test for the push-out (signed distance to the closed mesh; the indenter is convex, but the code should not rely
  on it).
- Where the code goes (next to `src/optimization/volume_correspondences.jl`, reusing `_gated_pairs`,
  `zero_crossings`, `_boundary_normals`) and the function names.
- Nodes on both the table and the free surface (the rim): they get both constraints, as `volume_update!` already
  handles.
- Regression: with the same candidate nodes as a `volume_correspondences` call and every one of them matched
  (v = 1), the fill must return the same nodes, and the same d up to the corridor picking a neighbouring crossing
  (the closest gated one in the patch before the revision).

## Risks to check on data

- The seam is smooth only if a hidden node's partial patch reaches the seen surface: node spacing (~3.3 mm on a
  6.7 mm Tet2 mesh, inferred) plus |d| against the cube's ±5 mm. Check element quality at hole edges.
- The corridor holds a crossing only if the surface is sampled within one voxel of the node's normal line; on
  sparse or noisy crossings a seen node can come out in between. Check the count of v = 1 nodes on data.
- With contact on, a part of the footprint that has truly lifted off but is within the patch with agreeing normals
  is pulled back onto the probe; a prediction more than 2.5 mm too deep under the probe is not pulled up (the
  contact surface is open, §3).
- With contact off, nodes the prediction put inside the probe stay inside (owner's choice: the FE mesh decides).
- The frictionless table with radial normals leaves the rotation about z free (known, `volume_update!`
  docstring); unchanged by this design.
