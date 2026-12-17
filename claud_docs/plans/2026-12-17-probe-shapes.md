# Plan: squeeze with probes of other shapes (2026-12-17, rev 2 after the Level 1 review) — awaits approval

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

- **D1 control:** (a, recommended) velocity control, the probe descends at a constant speed and the force is the
  output, as a position-controlled robot would; (b) force control with paper-1's F (a small sphere under 9.5 N would
  sink fast).
- **D2 start:** (a, recommended) `indent_mesh!` to a start depth that puts at least one whole top face on the probe
  (footprint radius a0 = 10 mm, d0 = a0^2 / 2R: R 12.5 -> 4 mm, R 25 -> 2 mm, R 50 -> 1 mm; flat-limit spheres
  d0 = 25^2 / 2R, the whole top), start set = nodes on the probe (`simulate_probe` default, no `faces`), and assert
  >= 1 full contact face at the start: slip acts only on faces with all nodes in contact. Review: at d0 = 0.5 mm the
  nz 6 footprints hold 0/1/2 whole faces (R 12.5/25/50), so slip would be off at the start and `faces=[]` throws
  (probe_system.jl:584). (b) start just touching: a single node or none.
- **D3 table:** (a, recommended) monitor side nodes below the table in every run, keep the press depth where it does
  not happen; (b) first give the table a growing contact set too (separate change).
- **D4 mesh:** (a, recommended) paper-1 Gmsh Tet P2/P1 cylinder (r 25, h 40), nz 6, 8, 10; (b) step 3 first (flat probe
  on an observed mesh), then curved.
- **D5 numbers:** speed 0.5 mm/s for 20 s (10 mm), dt 0.1, η 100, β = 100 on probe and table. Shapes in the ladder.

## Ladder (each step must pass before the next)

1. **Identity:** `EllipsoidProbe(R, R, R)` = `SphereProbe(R)` (closed-form vs iterative closest point), R 25, nz 6,
   velocity control, same d0: contact sets equal, positions and force equal to 1e-9 relative. Checks the ellipsoid
   path against the sphere's.
2. **Flat limit:** `SphereProbe(R)`, R = 250, 1000, 4000 mm, vs `FlatProbe()` at the same speed, nz 6. Every sphere
   starts with the whole top face on it (d0 = 25^2/2R = 1.25, 0.31, 0.08 mm), as the flat probe does, so the start
   states differ only by that sag. Compared: force F(t), probe travel x_p(t) - x_p(0) (not h.csv: for a sphere it is
   the centre), r(z) at 20 s; the gaps should fall about as 1/R. Ties the curved runs to the flat probe, which matches
   `simulate` to 1e-12.
3. **Centred spheres, mesh convergence:** R = 50 (footprint grows to the whole top), 25, 12.5 (local dent), nz 6, 8, 10:
   F(t), contact count and contact area at 5/10/20 s and the free surface. Footprint radius sqrt(2 R d) at d = 10 mm:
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
- New `experiments/stokes/probe_shapes.jl`: `shape_case(probe; x_p, d0, nz, mesh=:gmsh_tet | :hex, speed, sim_time,
  β)` builds the velocity-controlled model (Gmsh Tet P2/P1 with `β_top = [β]`, or the structured Hex27 for step 4's
  exact checks), `indent_mesh!`, asserts >= 1 full contact face, runs, writes h/force/moment/contact/
  projection/volume CSVs, the ParaView series (geometry, pressure, velocity, contact) and the checks; `main(step)`
  runs one ladder step and writes `summary.csv` + PDF plots (F(t), contact count, convergence). No GIFs (owner).
- Output on the SSD: `experiments/sim_data/probe_shapes/Tet2_nz<nz>/<probe>/...`.
- Test (proposed, test/probe_test.jl): ellipsoid (R, R, R) = sphere R over 3 steps, <= 1e-9.

## Not in this plan

Release of contact nodes; growing table contact (D3 b); observed meshes; fits with curved probes.
