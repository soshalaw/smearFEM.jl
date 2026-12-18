"""Top-view triangles of a sculpted letter's saved shapes, for the combined X MAS figure (xmas_combine.jl).

    python3 shadow_tris.py <letter dir> <out dir>

Reads <letter dir>/data/vtkFiles/geometry_k.vtu, takes the start (frame 1) and the last frame of each pinch
(field "pinch"), and writes the xy of the body's boundary triangles (quadratic faces split once) as
<out dir>/tris_<pinch>.csv (pinch 0 = start), one triangle per row: x1,y1,x2,y2,x3,y3.
"""
import glob
import os
import re
import sys

import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy


def frames(vtk_dir):
    files = glob.glob(os.path.join(vtk_dir, "geometry_*.vtu"))
    return sorted(files, key=lambda f: int(re.search(r"geometry_(\d+)\.vtu$", f).group(1)))


def read(path):
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(path)
    r.Update()
    return r.GetOutput()


def triangles_xy(grid):
    s = vtk.vtkDataSetSurfaceFilter()
    s.SetInputData(grid)
    s.SetNonlinearSubdivisionLevel(1)
    t = vtk.vtkTriangleFilter()
    t.SetInputConnection(s.GetOutputPort())
    t.Update()
    poly = t.GetOutput()
    pts = vtk_to_numpy(poly.GetPoints().GetData())
    cells = vtk_to_numpy(poly.GetPolys().GetConnectivityArray()).reshape(-1, 3)
    return pts[cells][:, :, :2].reshape(-1, 6)


def main(letter_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    files = frames(os.path.join(letter_dir, "data", "vtkFiles"))
    pinch = [int(vtk_to_numpy(read(f).GetFieldData().GetArray("pinch"))[0]) for f in files]
    picks = {0: files[0]}
    for f, p in zip(files, pinch):
        picks[p] = f
    for p, f in sorted(picks.items()):
        np.savetxt(os.path.join(out_dir, f"tris_{p}.csv"), triangles_xy(read(f)), delimiter=",")
    print(f"{letter_dir}: {len(picks) - 1} pinches, {len(files)} frames")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
