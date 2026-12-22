# Cost landscape of the 3D φ_s fit test (2026-12-22)

Why `test/fit_model_3d_test.jl`'s two φ_s testsets fail (η ~85, β ~6000 against 100/100). The same setup as the test:
Hex Q2 cylinder ne 6, force −8341, 0.5 s in 5 steps. Grid η, β ∈ 50:5:150, all scored against the (100, 100) run.

| cost | grid minimum |
|---|---|
| node to node | (100, 100), cost 0 |
| point to plane on the exact implicit FEM surface (signed distance to the Q2 boundary, 8 triangles per face) | (100, 100), cost 0, rims in or out |
| that surface sampled on 1 mm voxels, gated / normal search | (110, 150) / (95, 150) |
| the same, rim nodes out | (140, 150) both |
| the test's own radius-profile field, gated / normal search | (90, 150) / (85, 150) |

Finding: the cost and the pairing are right. The 1 mm voxel crossings sit ~0.018 mm inside the true surface
everywhere (mean residual +0.017–0.019 mm at the truth, already in the undeformed frame 1; likely linear interpolation
of φ across a convex surface). The run bulges only 0.09 mm, so that offset is as large as the η signal and moves the
minimum. β moves the nodes ~1000× less than η in this run: it cannot be identified. Fix pending the owner's choice:
a longer run or finer voxels.

Files: `grid.jl` (exact side nodes, the test's field; the rim-free columns there were wrong, rerun in
`grid_norim.jl`), `grid_implicit.jl` + `implicit.jl` (implicit surface and voxels), `voxel_resid.jl`, `plot_grid.py`,
`grid_all.csv`, `grid_implicit.csv`. Scripts include `diag_setup.jl` by an absolute scratch path: edit it to run.
