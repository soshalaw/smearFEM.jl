# Cost landscape of the 3D φ_s fit test (2026-12-22)

Why `test/fit_model_3d_test.jl`'s two φ_s testsets fail (η ~85, β ~6000 against 100/100). The same setup as the test:
Hex Q2 cylinder ne 6, force −8341, 0.5 s in 5 steps. Grid η, β ∈ 50:5:150, all scored against the (100, 100) run.

| cost | grid minimum |
|---|---|
| node to node | (100, 100), cost 0 |
| point to plane on the implicit FEM surface (signed distance to the Q2 boundary, 8 flat triangles per face) | (100, 100), cost 0, rims in or out |
| the test's own radius-profile φ_s field, gated / normal search, all side nodes | (90, 150) / (85, 150) |
| the same field, rim nodes out | **(100, 115) / (100, 105)** |
| the implicit surface on 1 mm voxels (columns `voxel_*`) | (95-140, 150): **invalid**, see below |

**Finding (checked by three independent verifiers, 2026-12-22):** the cost, the pairing and the sensitivities are right.
The test fails because of the 56 plate-rim side nodes (start z = 0 or 40): their normals are tilted (n_z = ±0.71) and the
5° gate pairs them with crossings on the field's rounded `max(r − R, z − top, −z)` corner, ~0.3 mm off along the normal.
With them out, η comes back at 100 on the test's own field (`fit_model` from (70, 130): η 99.9 / 99.6, β 116 / 112).
β is weakly identified in this 0.5 s run: it moves the nodes ~25× less than η (~500-1000× in squared cost), and less as
β grows, which is why the failing fits run off to β ≈ 6000.

**Retracted:** an earlier version of this README blamed a ~0.018 mm inward offset of 1 mm voxel crossings. That offset
was an artefact of this diagnostic's own surface: 8 flat triangles per Q2 face make a polyhedron (side triangle
centroids 0.107 mm inside r = 25) whose ridges at the nodes the voxel interpolation rounds off. Measured on the same
voxels (frame 1, rim-free nodes): mean residual 0.0004 mm for the test's field and for an exact cylinder SDF, 0.0188 mm
for the 8-triangle surface, 0.0042 mm refined to 128 triangles. `zero_crossings` on a smooth R 25 surface at 1 mm is
~0.001 mm inside (∝ δ², exact on planes). In addition, `phi` in implicit.jl searches the 24 nearest triangle centroids:
on 815 of 66574 voxels within 3 mm of the surface it picks a far triangle with the wrong sign (knn_check.jl), adding
false crossings to the voxel fields. Its point-to-plane values at the simulated nodes agree with a brute-force,
72-triangle-per-face surface to 4.4e-4. The `voxel_*` columns are therefore not evidence about perception.

Files: `grid.jl` (exact side nodes, the test's field; the rim-free columns there were wrong, rerun in
`grid_norim.jl`), `grid_implicit.jl` + `implicit.jl` (implicit surface and voxels), `voxel_resid.jl`, `plot_grid.py`,
`grid_all.csv` (merged by hand from the grid and the rim-free rerun), `grid_implicit.csv`, `knn_check.jl`. Scripts include `diag_setup.jl` by an absolute scratch path: edit it to run.
