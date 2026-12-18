# Sliver flips (option 3a) — plan rev 4, 2026-12-10, awaiting owner approval

## Why
Thinning replay (STL path 15 mm, `:curved`, mesh_a, monitor + Laplacian remesh on): no slivers at t = 0
(thinnest surface-layer tet 0.33 = apex height over its surface face / that face's mean edge). They flatten
during contact (element 411: 1.40 at step 1, 0.16 at step 17, 0.025 at step 20); the first goes through at
step 20; all recover by step 34. The thinnest drops below 0.2 at step 17, three steps before the first
inversion.

## Owner decisions (2026-12-10)
1. 3a (local flips) first; 3b (re-tetrahedralise the interior) only as a fallback, in a later plan.
2. Interior connectivity is not assumed constant: the code must allow IEN / node set to change in a run.
3. Trigger: a tet with a face on the surface whose apex height over that face / the face's mean edge < 0.2.

## Library check (subagent, web)
No Julia package does tet flips. Mmg (MMG_jll), TetGen, Stellar and Gmsh's optimisers work on the whole
mesh, mostly through files, on linear tets, and renumber nodes; whether they keep every boundary face is
unconfirmed. None fits a local, in-memory, few-ms change on Tet10. So 3a writes its own flips; Mmg is a
candidate for the 3b fallback (decide then).

## What changes (rev 2 after Level-1 round 1: 12 issues; rev 3 after round 2: 9 issues; rev 4 after round 3: 7 issues, not reviewed again (3-round limit); all accepted)

### 1. `src/optimization/sliver_flips.jl` (new)
- Public entry `improve_slivers!(mdl::LinearElasticity; threshold=0.2, flip_rounds=3, stick=nothing)`, called by
  the driver AFTER `volume_update!` returns (not inside it): `volume_update!`'s results stay consistent with the
  mesh they describe (review 2, 3). Refuses (ArgumentError) anything but a `MeshgridObserved` Tet10 mesh: the
  cylinder/cuboid meshes carry IEN_top/IEN_sides/top_nodes/side_nodes and plate sets this plan does not remap
  (review 1, 7).
- Orientation: o = `_orientation` of the mesh; a tet is valid when o·det > 0 (as `_corner_quality`). Apex height
  is measured along the face normal turned toward the apex, unsigned, so it means the same on either mesh
  orientation (review 5).
- `_surface_slivers`: tets with ≥ 1 boundary face whose apex height over that face / the face's mean edge < threshold.
- Only interior faces (shared by two tets) and interior edges (on no boundary face) are touched. Per sliver, in
  order: 2-3 across each of its 4 − n_boundary_faces interior faces; 3-2 on its interior edges with a ring of 3;
  edge removal on its interior edges with a ring of 4-7 (best triangulation of the ring by dynamic programming,
  Shewchuk 2002). Best accepted move wins; after every accepted move the sliver list and element adjacency are rebuilt from the
  new IEN (no precomputed element index survives a flip), and `elem_map` is composed so it always points to the
  elements as they were when the call started; up to `flip_rounds` passes (review 4; round 3, 1).
- Acceptance, all required: (a) every new tet o·det > 0; (b) the new tets' boundary faces equal the cavity's
  boundary faces as full 6-node faces (corners and mid-nodes; round 3, 5) and their volumes sum to the cavity's volume (1e-12 relative), so the cavity is
  filled exactly and nothing overlaps a neighbour (review 6); the cavity's volume is the volume its boundary
  faces enclose (divergence theorem), so an already-inverted sliver inside it can still be repaired (round 2, 5);
  (b2) no new edge may already exist in the mesh outside the cavity (that would be a duplicate edge, a
  non-conforming mesh) (round 2, 6); (c) worst corner mean ratio of the changed tets rises;
  (d) after the Tet10 mid-nodes are placed, the exact Bézier check (`_bezier_ratios` > 0, as the `:curved`
  limiter, not the monitor's 14-point sampling) on the changed elements (review 10). Else undone.
- Tet10: one global edge -> mid-node map built from the old IEN; every new tet takes the existing mid-node of an
  edge it keeps, and only truly new edges get a new mid-node at the chord midpoint; mid-nodes of removed edges are
  dropped; node array compacted. New tets are written in smearFEM's Tet10 local order (corners 1-4 with o·det > 0,
  then the six edge mid-nodes in `_TET_EDGES` order). Boundary faces compared as full 6-node faces in acceptance
  and in T4 (round 2, 6). Surface nodes are never dropped, but their indices may shift.
- Mesh fields rebuilt by `_set_topology!` (`IEN`, `NodeList`, `nNodes`, `ne`, `ID`, `free_nodes`, `bottom_nodes`,
  `IEN_free`, `IEN_bottom`, `initial_state`: remapped; new mid-nodes at the chord midpoint of the initial corners).
- Caches: drop the mesh's `_VOLUME_SYSTEMS` and `_SQUEEZE_PLATES` entries. Mark the mesh as re-topologised
  (`_TOPOLOGY_CHANGED`, a WeakKeyDict of meshes); `_cached_squeeze_system` checks `mesh_x`, `mesh_u` and `mesh_p`
  against it BEFORE its `get!`, so a model cached earlier cannot bypass the check, and throws a clear error, since
  `mesh_p`, `Stokes.ne` and `_SQUEEZE_SYSTEMS` (keyed by the model) are not rebuilt here (review 12; round 2, 9).
- `src/smearFEM.jl`: `include("optimization/sliver_flips.jl")` after `curved_edges.jl`, `export improve_slivers!`
  (round 2, 8).
- `stick`: `x0`/`held` remapped when given.
- Returns `(; flips, slivers_left, node_map, added, quality, elem_map)`: `node_map` old -> new (0 = dropped),
  `added` new node indices, `quality` = the monitor's per-element values recomputed on the new mesh, `elem_map`
  new element -> the old element it is, or the old cavity's elements it replaces (so the drivers can carry the
  monitor/remesh status: a new cavity tet takes the worst status of the tets it replaces) (round 2, 2). When no sliver is found:
  mesh untouched (bit-identical), caches kept, `flips = 0`, `node_map = nothing`.

### 2. `write_scene` (io.jl:136)
- Accepts one IEN per step (a vector), each .vtu with its own cells; the one-IEN call stays.

### 3. Drivers (experiments/occlusion_fill)
- render_fill.jl, stl_fill.jl, trace_fold.jl: `--slivers=0.2` calls `improve_slivers!` after each
  `volume_update!`. Per-step IEN and node sets kept in the scene/snapshots and used by `write_series`,
  `truth_measures`, `plot_section`, the cell fields (`guard` from the post-flip `quality`; element ids per step);
  per-node arrays remapped through `node_map` (X0, `nodes`, `mid`, X_before); a new mid-node gets a birth X0 at
  the midpoint of its corners' X0, so `since_0` stays finite and the run tables do not go NaN (round 2, 3);
  `guard` per step from `elem_map` (round 2, 2); trace_fold: cached `IEN`, `o`, `q`, `qs` rebuilt and `X_before`
  remapped through `node_map` for `culprits`, `surface_flips` and lp_untangle.jl's `lp_report` /
  `trace_step_monitored`; trace_fold gets `--` flag parsing for `--slivers=` (round 2, 1).
- Every per-node array that grows: added mid-nodes get the midpoint of their two corners' values (X0, X_before,
  `StickState.x0`; `held` false). `step_measures`, the snapshots and the scene use the post-flip `nodes`
  (`node_map[r.nodes]`), never `r.nodes` (round 3, 2).
- Timing: the `ms` column times `volume_update!` + `improve_slivers!` together (round 2, 7).
- `_warm_up` runs `improve_slivers!` on its own deepcopy with its own StickState, so no state is shared between copies (review 9);
  it warms the flip code on a synthetic sliver fixture that runs a 2-3, a 3-2 and an edge removal (asserting
  `flips > 0`), since the run's own first steps have no slivers (round 3, 3).
- `thinning_replay.jl` (from the scratchpad, kept): per step thinnest ratio, counts, through-surface count, flips.

## Tests (proposed; written only after approval) — test/sliver_flips_test.jl, registered in runtests.jl
T1 2-3 flip on two tets: volume kept, three tets valid, boundary faces unchanged as node triples.
T2 3-2 flip on three tets around an edge: as T1, reverse.
   T1-T3 call the move routines directly and assert which move ran, so a 2-3 cannot pass for a 3-2 (round 3, 4).
T3 edge removal on a ring of 5, and on a NON-CONVEX ring of 5: accepted result fills the cavity exactly (boundary
   faces, volume); on the non-convex ring a triangulation with valid tets that leaves the cavity is refused.
T4 surface sliver fixture (apex ratio 0.1, a deep neighbour available): no surface-layer tet < 0.2 after;
   boundary faces identical through `node_map`.
T4b edge-cap sliver (two boundary faces): only its 2 interior faces are tried; boundary faces unchanged.
T4c the T4 fixture with reversed orientation: same flips, same result up to orientation.
T4d an already-inverted surface sliver: repaired (cavity volume from its boundary faces).
T4e a 2-3 flip whose new edge already exists outside the cavity: refused.
T5 Tet10: new edges' mid-nodes at chord midpoints; removed edges' mid-nodes gone; old positions kept under
   `node_map`; every changed element passes the Bézier check.
T6 caches: a `volume_update!` step after a flip runs and matches the same step on a freshly built mesh with the
   same IEN/NodeList/initial_state (≤ 1e-10); with dummy entries seeded in `_SQUEEZE_PLATES` and
   `_SQUEEZE_SYSTEMS` before the flip (an observed mesh never fills them itself), after a flip
   `haskey(_VOLUME_SYSTEMS, mesh)` and `haskey(_SQUEEZE_PLATES, mesh)` are false (simulate needs IEN_top, which observed meshes lack: round 2, 4);
   a Stokes model cached BEFORE the flip throws on its next solve.
T7 mesh fields: `ID`, `nNodes`, `ne`, `free_nodes`, `bottom_nodes`, `IEN_free`, `IEN_bottom`, `initial_state`
   consistent with the new IEN (every IEN_free face is a boundary face of the new IEN).
T8 `StickState` remap: held nodes' x0 follow their nodes through a compaction.
T9 `write_scene` with two different IENs: each file read back has its own cell count; and a wiring test of
   render_fill's `write_series` on a scene with a flip: each .vtu's cell count and its `guard`/`element` fields match
   that step's IEN (round 3, 7).
T13 growing per-node arrays: an added mid-node's X0, X_before and stick x0 are its corners' midpoints.
T10 no sliver: mesh bit-identical, cache entry kept, `flips == 0`.
T11 no fix available (every move lowers quality): reported in `slivers_left`, mesh untouched.
T12 entry checks: a cylinder mesh and a Tet4 mesh are refused with ArgumentError.
Mutation checks in a copy (`git archive`), as on 4 Dec: no undo of a bad flip; flip across a boundary face
allowed; cavity check skipped; cache not dropped; mid-node not at chord midpoint; orientation sign ignored.

## Verification run
Thinning replay steps 1-196 with `--slivers=0.2` vs without: steps with a through-surface tet (now 18 with
LP, 126 with Laplacian), thinnest ratio per step, flips per step, ms per step (median, tripped steps).
Second Gmsh mesh (mesh_b) as the review checks require. Depth correction n/a (STL field).

## Not in this plan
3b fallback (Gmsh or Mmg), the Stokes remap (mesh_p, `_SQUEEZE_SYSTEMS`, q_d), why the elastic interior
solve leaves the apex behind (option 1; check separately), the LP prototype's place in src/.

## Rev 5 (2026-12-10 evening, awaiting owner approval): trigger over ALL elements

Owner: "consider all elements of the domain for the flip trigger." Why: the remaining inversions with flips on are one element
(original 327) that has only one corner on the surface; the press drives that corner through the opposite inner face (corner o·det
+165 -> +22 -> -29 over steps 83-85). The rev 4 trigger only looked at tets with a whole boundary face.

- **Measure (owner's question "can't this be checked by the Jacobian?": yes, switched):** the corner tet's mean ratio
  (`_corner_quality`, the Jacobian-based value the flips already use to accept a move: 1 regular, 0 flat, < 0 inverted), for
  every tet in the domain. Replaces the apex-height ratio of rev 4 and the min-height ratio first drafted for rev 5.
- **Owner, 2026-12-10: "the jacobian should be the only metric that measures the mesh quality".** So `thinning_replay.jl`
  also reports the corner mean ratio instead of the apex-height ratio, and no non-Jacobian measure remains in src/.
- **Trigger:** every tet with corner mean ratio < `threshold` (0.2), worst first. Moves and acceptance as in rev 4 (interior faces
  and edges only; boundary nodes and 6-node faces never change).
- **Measured:** mesh_a at t = 0 has no tet below 0.2 (min 0.347), so nothing fires on the clean mesh (the min-height draft flagged
  4; decision D5 is gone). Element 327: 0.339 at the start of step 83, 0.182 after its remesh, 0.082 at 84, -0.097 at 85: the
  trigger fires after step 83's remesh, two chances before its corners invert.
- The rev 4 surface slivers: their apex ratio < 0.2 implies a low mean ratio too, but the 0.2 levels are not the same number;
  the replay compares the through-surface counts with rev 4's (10 steps).
- Cost: the measure over all ~2900 tets per step (a few µs each); flips only where it fires.
- Tests (written only after approval): T15 an interior sliver (no surface node) is found and flipped, boundary untouched; T16 a tet
  with one surface corner driven toward its inner face (the 327 case) is found before it inverts and fixed by a flip; T17 the trigger
  value equals `_corner_quality` for every element (one measure for trigger and acceptance); T10 (no sliver) fixture rechecked under the new
  measure. Update docstrings (`threshold` meaning) and the drivers' column names if they say "surface".
- Verification: the 196-step replay (`classify_inversions.jl` with `--slivers=0.2`): steps with an inverted element (rev 4: 114),
  whether 327 is flipped before step 85, flips per step, slivers left, ms median / p95. One file in src/ changes, so the plan review
  is skipped per the global rules; the finished change gets the Level-1 code review.
