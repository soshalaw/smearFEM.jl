# Interior remesh with Gmsh (owner, 2026-12-11) — plan, awaiting approval

Owner: "too much; remesh with Gmsh for now. The surface stays and the internal nodes are retriangulated with Gmsh."
Replaces, on the fill path, the monitor's Laplacian/LP smoothing and the sliver flips (their code stays, unused,
until the owner decides). Page a8a80eab #gmsh.

## What it does (one step after the fill)
1. Check: worst signed mean ratio at the 14 points of every element (Jacobian only). Below `threshold` (0.2) -> 2.
2. `retetrahedralize_interior!(mdl; elem_size)` (new, `src/optimization/gmsh_interior.jl`):
   - boundary = the 6-node faces of `IEN_free` and `IEN_bottom`, exactly as they are (positions and ids);
   - Gmsh API under `GMSH_LOCK`: one discrete surface per group with the faces' corner triangles, one discrete volume,
     `generate(3)` at order 1 (`elem_size` = the mesh's `effect_elem_sze`), its optimiser on; Gmsh must keep every
     boundary triangle (no Steiner points on the surface): checked, error if not;
   - Tet10: boundary edges take their existing mid-node, interior edges a new mid-node at the chord midpoint;
   - surface nodes keep their ids; interior nodes are new; `initial_state` (and the stick state's `x0`) of a new
     node interpolated from the old mesh (barycentric in the old corner tet that contains it);
   - written in place with the same tail as `improve_slivers!` (shared helper `_replace_topology!`: caches dropped,
     `_TOPOLOGY_CHANGED`), returns `(; node_map, added, quality)`.
3. `volume_update!(...; remesh=:gmsh)`: the check + step 2 in place of the smoothing; flips not called.

## Tests (proposed, `test/gmsh_interior_test.jl`)
T1 boundary faces and surface node positions identical after; T2 every element valid (14-point det J > 0, Bézier
bound) on mesh_a's step-0 mesh and on one with a tangled interior; T3 enclosed volume unchanged (1e-9 rel.);
T4 stick state and `initial_state` carried (surface nodes unchanged, interior interpolated); T5 trigger fires below
0.2 and not above; T6 error when Gmsh changes the boundary.

## Run
196 steps, mesh_a, :curved: steps with an inverted element (vs 126 / 5), number of remeshes, ms per remesh,
new tets next to curved surface faces that are 14-point-inverted (Gmsh sees straight tets only).

## Risks
Gmsh may insert points on the surface to recover it (thin regions): reported as an error, not hidden. ~0.5-2 s per
remesh: over the real-time budget, accepted "for now".
