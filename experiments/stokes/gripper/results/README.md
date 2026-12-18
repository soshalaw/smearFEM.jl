# Pinch motions of the X-MAS letters

One folder per letter, from the runs whose shapes make up the final X-MAS figure. Every letter starts as a
40 mm cube centred at x = y = 0 on the table (z = 0); units are mm, s and kg·mm/s² (1 N = 1000).

- `motions.csv` — for a gripper: per pinch the closing direction `theta_deg` (xy plane), both fingers'
  centres when they first touch the body (`*_start`) and at the end (`*_end`), the finger centre height,
  the closing per finger and the speed (each finger moves straight towards the other at `speed_mm_s`;
  the simulation's velocity control). Between pinches the fingers open and move to the next start.
  Written by `../export_motions.py <letter dir>` from the run's ParaView series.
- `plan.csv` — the planner's record: pinch (θ, s, d) with s the offset of the pinch line from the body's
  centroid, the pre-score, IoU before / predicted / achieved, finger forces, steps, remeshes, wall time.

Fingers: rigid rounded boxes 10 mm wide (across the closing direction) × 5 mm thick, edges rounded 2 mm,
from z = −5 to 60 mm, unless a letter's README says cylinder (diameter 10 mm). Material η = 100, slip β_c =
100 on the fingers, β_b = 1 on the table.

## Letters (combined X-MAS figure, 2026-12-18)

| folder | pinches | IoU start → end | fingers | planner |
|---|---|---|---|---|
| `X/` | 7 | 0.596 → 0.797 | box | K 12, offsets every 4 mm, closings 2/4/6 mm |
| `dash/` | 12 | 0.535 → 0.945 | box | K 8, ≤ 2 per angle, offsets every 2 mm, closings 1/2/4/6 mm |
| `M/` | 3 | 0.682 → 0.825 | box | K 6, offsets every 4 mm, closings 2/4/6 mm |
| `A/` | 12 | 0.691 → 0.874 | box | as dash |
| `S/` | 12 | 0.688 → 0.819 | **cylinder** (diameter 10 mm) | as dash |
| `S_box/` | 7 | 0.688 → 0.804 | box | as dash (for comparison with `S/`) |

IoU end as in the combined figure (each run's plan.csv gives its own raster's value, equal to ~3e-3).

## Figures

- `xmas_3d.png`: the finished word in 3D, each letter with its own fingers (`../xmas_render.py`).
- `xmas_topview.png`: start and final top-view shadows against the letters (`../xmas_combine.jl`).

The GIFs (3D 24 MB, top view) are not committed; rerun the scripts as in `../README.md`.
