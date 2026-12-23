# Blob + sphere probe: FE run → Blender render → perception → score

A general-shape test of the camera pipeline on a known surface:
- **FE run:** a lumpy play-dough blob (`blob_lumpy`, 56 × 44 × 21 mm), pressed by a Ø 30 mm sphere under force
  control (`simulate_probe`, level-set contact).
- **Render:** with smear-rendering's four-camera v6 scene (`indentation.blend`), colour and depth, written as
  a ROS 2 bag.
- **Reconstruction and score:** smearPerception reconstructs it with SAM masks, and each surface crossing is
  scored against the FE surface it was rendered from.

## Steps

Repositories side by side: smearFEM.jl, smear-rendering (branch `indentor-render`), smearPerception (branch
`sam-box`).

1. **FE run and render dataset** (`blob_run.jl`):
   ```bash
   julia -O3 --threads=auto --project experiments/stokes/render_blob/blob_run.jl <out> 50 15.0
   ```
   This writes `<out>/data`:
   - `Blender_obj/play_dough_000.obj …`: the Tet10 boundary, each face split into four through its mid-nodes,
     in mm, table at z = 0;
   - `indentor_trajectory.csv`: the sphere centre per frame;
   - `indentor.obj`, `h.csv`;
   - `sim_params.json`: paper 1's four-camera rig (K for 2048 × 1536; cameras at (150, 0, 20),
     (0, ±300, 10) and (−300, 0, 100) mm from the specimen);
   - and `<out>/fe/` with the FE outputs and ParaView series.
2. **Render** (BlenderProc 2.8, Blender 4.2.1, CPU here):
   ```bash
   blenderproc run src/render_data.py --mesh_path <out>/data --output_dir <out>/data/img_data \
       --blend_path blender_files/v6/exp_setup/indentation.blend --depth
   ```
3. **Bag**: `renderer.post_process(<out>/data/img_data, <out>/data, Console())` in an environment with
   Open3D (the synthetic contact force), rosbags, cv2 and h5py. Open3D has no Python 3.13 wheel; it ran in
   the perception env.
4. **Reconstruction** (smearPerception):
   ```bash
   python scripts/reconstruct_bag.py <bag> recon.h5 --gt <out>/data --table-margin 10 --mask-kernel 30 \
       --save-field --results results --results-every 10
   ```
5. **Score:**
   ```bash
   python evaluate.py recon.h5 <out>/data <eval dir> --frames
   ```

## Settings that matter

- **`--mask-kernel 30`, not the paper-1 default of 100.**
  - The 100 px square OPEN cuts the blob's lobes off at the height where they taper below 100 px, which
    shows as straight vertical mask edges.
  - perception's memory.md records the same effect on blob shapes (2026-11-20).
- **`--table-margin 10`:** the synthetic plate is small (perception CLAUDE.md).
- **Camera 1 has no depth on the specimen.**
  - smear-rendering zeroes depth nearer than `DEPTH_MIN_MM = 200` (`src/depth_range.py`, owner 2026-10-15,
    kept from the RealSense era).
  - Camera 1 is 150 mm from the specimen.
  - Its colour mask is still used, but the +x side is seen in depth only obliquely by the other three
    cameras.
  - This holds for every render with this rig, the paper-1 sets included.
- **`renderer.post_process` needs an `obj_pose` key** in `sim_params` even when every camera has its own
  `obj_pose_i`, because the default of `data.get` is evaluated eagerly. `blob_run.jl` writes one.
- **OBJ frames must be zero-padded** (`play_dough_000.obj`): perception's GT reader asks for that name, and
  the bag's contact force sorts the files as strings.

## Result (2026-12-23): `blob_lumpy`, R 15 sphere, 50 steps

The FE run is in force control. It has no fold, travels 7.53 mm, and the height goes 20.72 → 16.55 mm.
Rendered at 2048 × 1536 with four cameras, colour + depth, Cycles on CPU: cameras 1–3 took 2.1, 1.9 and 1.4 h
(about 2.4, 2.2 and 1.6 min a frame). Camera 4 took 69 min; it was rendered alone after a session restart
(a one-camera `sim_params`) and its frames moved in as `cam_003`. Its pose and the specimen frame equal the
four-camera run's to 0. Bag 4.8 GB; reconstruction with SAM 2.1 b on CPU 13 min. Scores are in `results/`
(`per_step.csv`, figures):
- Every step has four views and 5093–5496 crossings.
- |distance to the FE surface|: median 0.010–0.012 mm, p95 1.82–2.08 mm, with no trend over the press.
  10.6–12.5 % of crossings are over 1 mm. Mean signed +0.30 to +0.35 mm, so the reconstruction sits
  outside the material.
- The crossings over 1 mm lie on the blob's −y underside and on its +x/−y lobe near the table. There the
  side cameras look down onto an undercut, and camera 1 (+x) gives no depth (see above). The surface under
  and around the sphere carries few crossings and no large errors.
- 7–15 crossings per step are over 5 mm. At steps 6–8, two crossings sit 13–14 mm out at (6, 33, 18) mm,
  beyond the blob (|y| ≤ 24) and the sphere (y ≤ 25): spurious fused points, not traced.
- Step 0 equals the earlier one-frame test exactly (5496 crossings, same statistics): the two renders and the
  merged camera agree.
