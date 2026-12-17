# Plan: squeeze with probes of other shapes (2026-12-17, rev 4: owner chose D1 force, D3 b; second review folded in) — awaits approval

Owner, 2026-12-17: "once this is done we need to simulate probes of different shapes". Follows the flat-probe ladder
(steps 1-2 passed: `experiments/stokes/levelset_contact_squeeze.jl`, memory.md 2026-12-17). Step 3 of that ladder
(flat probe on an observed mesh) is not done; this plan runs the curved probes on the paper-1 Gmsh cylinder first
(decision D4).

## What exists

- `SphereProbe(R)`, `EllipsoidProbe(a, b, c)` (src/solver/probe.jl), `indent_mesh!(model, probe, x_p)` (nodes under the
  footprint moved down onto the probe, linear to the table; returns the contact faces), `simulate_probe(...; x_p,
  faces, contact_update=true)`, outputs incl. `force`, `moment`, `contact_pressure`, `contact_history`, `projection`,
  `node_inversions`, `volume`. Rigid probe, translation only; per-direction force/velocity control (rows z, x, y).
- Tests (test/probe_test.jl): curved probes under force for 0.3 s, FD sensitivities, mesh convergence of C with the
  sphere covering the top face (order ~1.1-1.35, rim singularity). Known: the contact faces are face-quantized
  (slip only on faces with all nodes in contact); a footprint inside the top face resolves to whole faces.
- No release of contact nodes (owner: later branch); so the probe only presses in.
- No reference solution for a curved probe on a finite cylinder.

## Decisions for the owner

- **D1 control: force, owner 2026-12-17.** Constant vertical force on the probe, depth is the output; lateral
  directions held (velocity 0), as the plate is in paper 1 (mixed control per direction).
- **D2 start:** (a, recommended) `indent_mesh!` to a start depth that puts at least one whole top face on the probe
  (footprint radius a0 = 10 mm, d0 = a0^2 / 2R: R 12.5 -> 4 mm, R 25 -> 2 mm, R 50 -> 1 mm; flat-limit spheres
  d0 = 25^2 / 2R, the whole top), start set = nodes on the probe (`simulate_probe` default, no `faces`), and assert
  >= 1 full contact face at the start: slip acts only on faces with all nodes in contact. Review: at d0 = 0.5 mm the
  nz 6 footprints hold 0/1/2 whole faces (R 12.5/25/50), so slip would be off at the start and `faces=[]` throws
  (probe_system.jl:584). (b) start just touching: a single node or none.
- **D3 table: (b), owner 2026-12-17.** The table gets a growing contact set before the shape runs (part A below).
- **D4 mesh:** (a, recommended) paper-1 Gmsh Tet P2/P1 cylinder (r 25, h 40), nz 6, 8, 10; (b) step 3 first (flat probe
  on an observed mesh), then curved.
- **D5 numbers:** F = 9518.61 (paper 1's β = 100 case, ~9.5 N) on every probe, 20 s, dt 0.1, η 100, β = 100 on probe
  and table: the flat probe under it IS the TFEM reference case. A small sphere carries the same force on a small
  footprint and sinks faster: `simulate_probe` has no stop rule, so a pilot run per shape (nz 6) sets its sim_time
  for at most 15 mm of probe travel; a fold stops a run as before.

## Part A: growing contact set on the table (first)

Today (probe_system.jl:9, 101, 189-193, 291): the start table nodes have u_z = 0 eliminated; table slip acts on
`IEN_bottom` only; a side node may go below z = 0 unchecked (80 s, beta 1000: 35 nodes, -0.88 mm).
Design: the table as a second, fixed obstacle, the plane z = z_table, with the probe's machinery.
- Every side candidate (`_contact_candidates`, unchanged) gets a second multiplier row, the table's, on the fixed
  pattern: inactive = identity row (λ = 0), active = the row -e_z (u_z = 0 at that node), with no right-hand side (the
  table does not move), so G, Z and C keep their form and the start table nodes keep their eliminated u_z.
- After each step's Euler move: a candidate with z < z_table - tolL joins (never released), every joined node goes to
  z = z_table (sensitivity dX_z = 0), Pardiso/UMFPACK re-analysed when the set grows. Same tolL as the probe.
- Table slip (β_b) on `IEN_bottom` plus every pool face whose nodes are all on the table (start table nodes or joined),
  as the probe's contact faces. Review: the slip position map and the sensitivity maps (`btm_pos`, `btm_row/col`,
  probe_system.jl:189-206, probe_sensitivity.jl:52-56) are built once from `IEN_bottom`, and `_shape_slip!` runs on
  `IEN_bottom` only (probe_sensitivity.jl:122). So the slip pattern is built once over `IEN_bottom` + all pool faces
  (K already holds the pool-face pairs, probe_system.jl:164-168), inactive table faces masked to zero, and
  `_shape_slip!` runs on `IEN_bottom` + the active table faces; the maps never change after the start.
- Fold check: today it visits only elements of probe-active nodes, inside `if contact_update` (probe_system.jl:
  725-729). It will visit the elements of probe- and table-active nodes, after both projections, whenever either
  update is on; node-only inversions counted the same way.
- A node in both sets: a node already in one set does not join the other; a node inside the probe AND below the
  table is an error ("the probe reaches the table"), which stops the run with its time. With force control and no
  stop rule this is reachable, so it gets a test.
- `simulate_probe(...; table_update=true)` (default on, as `contact_update`); `false` = today's solver. Returns
  `table_history` and `table_projection` per step. `ProbeContact` carries the table set (`table_nodes`) between
  windows as it carries `nodes`, so two windows = one run still holds with joins. The old flat ladder
  (`run_levelset`) passes `table_update=false`: its references are the plate runs, which let nodes through the
  table too (from ~55 s in the 60/80 s runs), so it stays like with like.
- Sensitivities: the projection gives dX_z = 0; the new table faces add their slip shape terms through the existing
  bottom-slip kernels; FD test with joins as for the probe.
- Not changed: `simulate` (the plate runs still let nodes through the table; they stay the step-2 reference, where
  no node reaches the table before 55 s).
Checks: (1) no join: equal to `table_update=false` to round-off (the matrix grows by inactive rows, so the
factorization is not bit-identical) on the 20 s beta 100 run and the probe tests; (2) the 80 s beta 1000 growing-set
run: no side node below the table, joins reported, h/force against today's run; (3) a unit test: a node pushed below
the table joins, is projected to z_table, the next step keeps it there, and a side face enters the table-slip set;
(4) FD sensitivities with a table join <= 1e-6; (5) a probe pressed to the table raises the error; (6) two windows =
one run with a table join. Tests (proposed, test/probe_test.jl): (3)-(6) on the Gmsh Tet cylinder (the structured
cylinder has no side faces, `IEN_sides` 0 x 0, so no side face could reach the table there), (1) on both meshes.

## Part B ladder (each step must pass before the next)

1. **Identity:** `EllipsoidProbe(R, R, R)` = `SphereProbe(R)` (closed-form vs iterative closest point), R 25, nz 6,
   same force and d0: contact sets equal, positions and probe travel equal to 1e-9 relative. Checks the ellipsoid
   path against the sphere's.
2. **Flat limit:** `SphereProbe(R)`, R = 250, 1000, 4000 mm, vs `FlatProbe()` under the same force, nz 6 (flat = the TFEM case). Every sphere
   starts with the whole top face on it (d0 = 25^2/2R = 1.25, 0.31, 0.08 mm), as the flat probe does, so the start
   states differ only by that sag. Compared (the force is the same by construction): probe travel x_p(t) - x_p(0) (not h.csv: for a sphere it is
   the centre), r(z) at 20 s; the gaps should fall about as 1/R. Ties the curved runs to the flat probe, which matches
   `simulate` to 1e-12.
3. **Centred spheres, mesh convergence:** R = 50 (footprint grows to the whole top), 25, 12.5 (local dent), nz 6, 8, 10:
   probe travel d(t), contact count and contact area at a quarter, half and the end of each shape's run (the pilot
   sets each shape's duration; all meshes of one shape share it) and the free surface. Footprint radius sqrt(2 R d) at d = 10 mm:
   32, 22, 16 mm. An observed order only for R 50 (footprint covers the top: the only case where convergence was
   measured, order ~1.1-1.35); R 25 and 12.5 dent inside the top face, where the face-quantized contact jumps with
   the mesh (area 497-898 mm2 for ne 4-14 in the tests): report the spread over nz, not an order.
4. **No axisymmetry:** ellipsoid (a, b, c) = (30, 15, 15) centred, and sphere R 25 off centre at x = +10 and -10 mm,
   held in x and y. Exact symmetry checks (centred: Fx, Fy, moments ~ 0; mirror runs: opposite lateral force and
   moment to 1e-9 relative) on the structured Hex27 cylinder, which is mirror-symmetric (the Gmsh mesh is not: 2439 of
   2555 nodes have no mirror partner). On the Gmsh mesh: signs and sizes only.

## Checks in every run (summary.csv)

No node off the contact set inside the probe (clearance <= 0); largest projection of a joining node; contact count;
quadrature-point folds (stop the run) and node-only inversions (count, first time); volume change (incompressible:
should stay ~0); side nodes below the table (count, deepest); contact area (from the contact faces, side faces
included); time per step. Not raw λ's sign: on Tet10 faces 12-15 % of contact node-steps are tensile even under the
flat probe (memory.md 2026-12-17), so it is no release indicator.

## Code

- `run_levelset` (levelset_contact_squeeze.jl) gets `probe=FlatProbe()` and `x_p=nothing` keywords; defaults keep
  today's runs bit-identical, checked by rerunning the 20 s beta 100 case into a scratch folder and comparing.
  `contact_vtk` unchanged.
- New `experiments/stokes/probe_shapes.jl`: `shape_case(probe; x_p, d0, nz, mesh=:gmsh_tet | :hex, F, sim_time,
  β)` builds the force-controlled model (z force, x/y velocity 0) (Gmsh Tet P2/P1 with `β_top = [β]`, or the structured Hex27 for step 4's
  exact checks), `indent_mesh!`, asserts >= 1 full contact face, runs, writes h/force/moment/contact/
  projection/volume CSVs, the ParaView series (geometry, pressure, velocity, contact) and the checks; `main(step)`
  runs one ladder step and writes `summary.csv` + PDF plots (probe travel d(t), contact count, convergence). No GIFs (owner).
- Output on the SSD: `experiments/sim_data/probe_shapes/Tet2_nz<nz>/<probe>/...`.
- Test (proposed, test/probe_test.jl): ellipsoid (R, R, R) = sphere R over 3 steps, <= 1e-9.

## Not in this plan

Release of contact nodes; observed meshes; fits with curved probes; a growing table set in `simulate` (plate runs).
