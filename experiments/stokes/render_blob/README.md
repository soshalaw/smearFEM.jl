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
