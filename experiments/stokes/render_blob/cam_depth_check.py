"""Per camera: back-project the rendered depth of one frame's orange pixels with the bag's camera model and
measure the signed distance to that frame's FE surface (OBJ). + = outside the material.

    python cam_depth_check.py <dataset data dir> <frame>        (needs smear_perception installed)

The orange test is a plain HSV threshold, eroded 3 px off the silhouette: on the far cameras it also catches
some background (|d| p95 of hundreds of mm there), so read the medians.
"""
import sys, json, h5py, numpy as np, cv2, open3d as o3d
from pathlib import Path
from smear_perception.ros2.bag_reader import BagReader
from smear_perception.reconstruction.geometry import vertex_map, transform_points
data, frame = Path(sys.argv[1]), int(sys.argv[2])
cams = BagReader().read_cameras(data / 'img_data/view_1/render.bag')
cyl = np.array(json.load(open(data / 'sim_params.json'))['cyl_T']) / 1e3
mesh = o3d.io.read_triangle_mesh(str(data / f'Blender_obj/play_dough_{frame:03d}.obj'))
mesh.vertices = o3d.utility.Vector3dVector(np.asarray(mesh.vertices) / 1e3 + cyl)
scene = o3d.t.geometry.RaycastingScene(); scene.add_triangles(o3d.t.geometry.TriangleMesh.from_legacy(mesh))
for i, name in enumerate(sorted(cams)):
    with h5py.File(data / f'img_data/view_1/rgb_input/cam_{i:03d}/{frame + 1:04d}.hdf5') as h:
        c, d = h['colors'][()], h['depth'][()] / 1e3
    hsv = cv2.cvtColor(c, cv2.COLOR_RGB2HSV)
    o = (hsv[..., 0] >= 5) & (hsv[..., 0] <= 22) & (hsv[..., 1] > 120) & (hsv[..., 2] > 60)
    o = cv2.erode(o.astype(np.uint8), np.ones((7, 7), np.uint8)).astype(bool)   # off the silhouette edge
    V, valid = vertex_map(d, o & (d > 0), cams[name].K)
    P = transform_points(V[valid], np.linalg.inv(cams[name].T_c_o))
    s = scene.compute_signed_distance(o3d.core.Tensor(P.astype(np.float32))).numpy() * 1e3  # Open3D: - inside
    a = np.abs(s)
    print(f"{name}: px {o.sum()} with depth {valid.sum()}"
          f"  |d| p50 {np.median(a):.3f} p95 {np.percentile(a, 95):.3f} mm"
          f"  signed median {np.median(s):+.3f} mm")
