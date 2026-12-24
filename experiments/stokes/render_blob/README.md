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
- **Camera 1 had no depth on the specimen at smear-rendering's 200 mm near limit.**
  - `DEPTH_MIN_MM` (`src/depth_range.py`, owner 2026-10-15, kept from the RealSense era) zeroed it.
  - Camera 1 is 150 mm from the specimen; the blob is 118–130 mm away along its axis.
  - Lowered to 100 mm on the owner's go (2026-12-24): `smear_rendering_depth_min_100.patch` (on top of
    `indentor-render` ce11e9d; apply with `git am`). Not pushed to smear-rendering (no push access here).
    The 200 mm run is in `results/`, the 100 mm run in `results_depth100/`.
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

## Camera 1 with the 100 mm near limit (2026-12-24)

Camera 1 was rendered again alone (2 h 25 min); cameras 2–4 are the first run's, since their specimen is
~300 mm away and the limit never touched them. Its colour images equal the first run's (max difference 0).
- Camera 1 now has depth on 235,559 of the blob's 235,776 pixels at frame 1 (3 before).
- Its depth is exact: back-projected with the bag's camera model, the blob pixels lie on the FE surface,
  median 0.000 mm (`cam_depth_check.py`; the orange test catches background on camera 4, read its row as
  uninformative).
- The table-plane warnings for camera 1 are gone.
- Scores (`results_depth100/`): 5905–6371 crossings (was 5093–5496), median 0.025–0.043 mm (was 0.010–0.012),
  p95 2.17–2.54 mm (was 1.82–2.08), 14.8–17.2 % over 1 mm (was 10.6–12.5 %), mean signed +0.42 to +0.48 mm.
- The worse totals come from the crossings the near limit adds, not from the old ones. Of step 50's 5921
  crossings, 5001 have one of the 200 mm run within 0.6 mm, and their error is unchanged (median 0.010 →
  0.014 mm, p95 1.59 → 1.56 mm). The 920 others (`new_crossings_050.png`) lie mostly on the +x face that
  camera 1 looks at, which had no crossings before, and on the ±y flanks. They sit about 1 mm outside
  (median |error| 0.97 mm, p95 3.5 mm, mean signed +1.2 mm). Step 0: 1022 such crossings, the same picture.
- Why fusion puts the +x face ~1 mm outside when camera 1's depth there is exact is not established. Two
  candidates, neither tested: the projective TSDF of camera 1 alone, or the other cameras' grazing views of
  that face averaged in. A camera-1-only reconstruction would separate them; `reconstruct_bag.py` has no
  camera selection.
