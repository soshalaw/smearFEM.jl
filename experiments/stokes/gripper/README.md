# Gripper letters: "X-MAS" pinched with an FE-planned two-finger gripper

A demo of model-based manipulation with smearFEM's Stokes model. A two-finger gripper (two rigid probes,
velocity control) pinches 40 mm cubes of viscous material on a table into the letters X, -, M, A, S as
seen from above. Every pinch is chosen by simulating candidate pinches with the FE model; the chosen one is
executed on a finer "plant" model, which is remeshed while it deforms.
Spec: `claud_docs/specs/2026-12-18-gripper-letters-design.md`;
plan: `claud_docs/plans/2026-12-18-gripper-letters.md`.

![X-MAS in 3D](results/xmas_3d.png)

## Model

- Material: Stokes flow, η = 100, P2/P1 (Tet10/Tet4) from a field mesh of a 40 mm cube (`cube_model`).
- Fingers: `RoundedBoxProbe` (src/solver/probe.jl), 10 mm wide × 5 mm thick, edges rounded 2 mm, z from
  −5 to 60 mm; or cylinders of diameter 10 mm (`Gripper(thickness=10, radius=5)`). Slip β_c = 100 on the
  fingers, β_b = 1 on the table. Solved by `simulate_probes` (src/solver/probe_system.jl): N rigid probes,
  level-set contact (nodes join when they enter a finger and are projected onto it; no release).
- A pinch `PinchAction(θ, s, d)`: closing direction θ in the xy plane, offset s of the pinch line from the
  body's centroid, closing d per finger. The fingers are placed by bisection where they first touch the
  body, then close towards each other at 1 mm/s (0.5 mm per 0.5 s step).
- Remesh while deforming (`remesh.jl`): when an element at the contact folds at a quadrature point or its
  mean ratio drops below 0.15, the run stops, the shape is meshed again from a narrow-band distance field of
  its own boundary (`mesh_from_field`), nodes inside a finger are snapped onto it, the fingers re-touch and
  the pinch continues.
- Score (`outline.jl`): IoU of the top-view shadow with the letter (a square minus removal polygons), best
  over shifts of ±4 mm. The letter is scaled to the shadow's area: the material is incompressible, so
  pinching keeps the area.

## Planner (`planner.jl`)

Greedy, one pinch at a time:
1. Candidates: θ every 22.5°, s on a grid (`s_step`) over the shadow, d from a list (`ds`).
2. A kinematic pre-score from the shadow alone ranks them: each finger sweeps a band of its width inward by d;
   score = swept area outside the letter − swept area of the letter.
3. The best K are simulated on a coarse model (elem 4 mm, field Δ 1 mm, at most `eval_remesh` remeshes
   each); `per_angle` caps how many of the K share one θ (otherwise on a fine grid the K are one pinch at
   neighbouring offsets).
4. The best predicted IoU is executed on the plant (elem 3 mm, Δ 0.5 mm).
5. Stop when the best predicted gain is below `min_gain`, or after `max_pinches`.

## Files

| file | what it does |
|---|---|
| `gripper.jl` | cube model, `Gripper`, `PinchAction`, `place_fingers`, `run_pinch` |
| `remesh.jl` | distance field of a deformed body, `remesh`, the remesh-while-deforming loop |
| `outline.jl` | top-view shadow on a 0.25 mm raster, the letters (`LETTERS`), IoU |
| `planner.jl` | `candidates`, pre-score, `plan_pinch`, `sculpt` |
| `views.jl` | ParaView series with the fingers (`write_letter_series`), top-view GIF, pinch table |
| `xmas.jl` | driver: sculpts the letters, writes plan.csv, GIFs, ParaView series, README, `history.jls` |
| `xmas_combine.jl` | combined top-view figure of letters run in separate processes (uses `shadow_tris.py`) |
| `xmas_render.py` | one 3D scene of the whole word, every letter with its own fingers, on one clock |
| `gripper_render.py` | 3D render of one letter (`paraview_view.gif`, `paraview_end.png`) |
| `export_motions.py` | `motions.csv` for replay on a gripper (finger start/end centres per pinch) |
| `gif_once.py` | rewrites GIFs so they play once and stop on the last frame |
| `spike.jl` | the first feasibility spike (one pinch, how far before a remesh) |
| `results/` | committed motions and plans per letter, the two final figures (see its README) |

Tests: `test/probe_fingers_test.jl` (N probes, rounded box), `test/gripper_letters_test.jl`.

## Reproduce

Each letter runs in its own process (they are independent; ~15–70 min each on 4 cores). Julia's log file
stays empty until the process ends. Then the figures and motions:

```bash
cd smearFEM.jl
O=/path/to/out
# X (first run: K 12, 4 remeshes per candidate)
julia -O3 --threads=4 --project experiments/stokes/gripper/xmas.jl $O/run_X X 12 4 10
# M (K 6, 1 remesh per candidate)
julia -O3 --threads=4 --project experiments/stokes/gripper/xmas.jl $O/run_M M 6 1 10
# dash, A (box) and S (cylinder): fine grid, ≤ 2 candidates per angle
julia -O3 --threads=4 --project experiments/stokes/gripper/xmas.jl $O/run_dash - 8 2 12 0.002 2 1,2,4,6 box 2
julia -O3 --threads=4 --project experiments/stokes/gripper/xmas.jl $O/run_A A 8 2 12 0.002 2 1,2,4,6 box 2
julia -O3 --threads=4 --project experiments/stokes/gripper/xmas.jl $O/run_S S 8 2 12 0.002 2 1,2,4,6 cyl 2
# figures
L="$O/run_X/X $O/run_dash/dash $O/run_M/M $O/run_A/A $O/run_S/S"
julia --project experiments/stokes/gripper/xmas_combine.jl $O/xmas $L
python3 -I experiments/stokes/gripper/xmas_render.py $O/xmas $L
for d in $L; do python3 -I experiments/stokes/gripper/export_motions.py $d; done
```

Gmsh's in-process API gives a different field mesh on every call, so a rerun follows a slightly different
path; compare shapes (IoU), not node counts. The Python scripts need `vtk` and Pillow (and OSMesa without a
display).

## Results (2026-12-18)

| letter | pinches | IoU start → end | fingers |
|---|---|---|---|
| X | 7 | 0.596 → 0.797 | box |
| - | 12 | 0.535 → 0.945 | box |
| M | 3 | 0.682 → 0.825 | box |
| A | 12 | 0.691 → 0.874 | box |
| S | 12 | 0.688 → 0.819 | cylinder (box: 7 pinches, 0.804) |

![X-MAS from above](results/xmas_topview.png)

Limits: pinching keeps area and cannot make holes (A is solid); the fingers close symmetrically, so deep
narrow notches (M) need more remeshes than the coarse planner allows; one Pardiso factorization per step
(~0.65 s at 60k unknowns) dominates the run time, far from a real-time 2 ms step.
