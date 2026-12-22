"""Pinch motions of a sculpted letter, for replay on a gripper.

    python3 -I export_motions.py <letter dir> [speed_mm_s]

Reads the letter's ParaView series (data/vtkFiles: geometry_<k>.vtu carries the pinch number, fingers_<k>.vtu
the two fingers) and plan.csv, and writes <letter dir>/motions.csv with one row per pinch: closing direction
theta (deg, in the xy plane), both fingers' centres when they first touch and at the end (mm, table frame:
the cube's start centre at x = y = 0, table at z = 0), the closing per finger (mm), the finger speed and the
duration. Between start and end each finger moves straight along theta towards the other at that speed
(the simulation's velocity control). The fingers then open and move to the next pinch's start.
"""
import csv
import glob
import os
import re
import sys

import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy


def _read(path):
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(path)
    r.Update()
    return r.GetOutput()


def finger_centres(path):
    g = _read(path)
    pts = vtk_to_numpy(g.GetPoints().GetData())
    ids = vtk_to_numpy(g.GetCellData().GetArray("finger"))
    centres = []
    for f in (1, 2):
        nodes = set()
        for c in np.nonzero(ids == f)[0]:
            cell = g.GetCell(int(c))
            nodes.update(cell.GetPointId(i) for i in range(cell.GetNumberOfPoints()))
        centres.append(pts[sorted(nodes)].mean(axis=0))
    return centres


def main(letter_dir, speed):
    vtkdir = os.path.join(letter_dir, "data", "vtkFiles")
    steps = sorted(int(re.search(r"_(\d+)\.vtu$", p).group(1)) for p in glob.glob(f"{vtkdir}/fingers_*.vtu"))
    frames = {}
    for k in steps:
        pinch = int(vtk_to_numpy(_read(f"{vtkdir}/geometry_{k}.vtu").GetFieldData().GetArray("pinch"))[0])
        frames.setdefault(pinch, []).append(k)
    plan = {int(r["pinch"]): r for r in csv.DictReader(open(os.path.join(letter_dir, "plan.csv")))}
    out = os.path.join(letter_dir, "motions.csv")
    with open(out, "w", newline="") as io:
        w = csv.writer(io)
        w.writerow(["pinch", "theta_deg", "xA_start", "yA_start", "xB_start", "yB_start", "xA_end", "yA_end",
                    "xB_end", "yB_end", "z_centre", "closing_per_finger_mm", "speed_mm_s", "duration_s"])
        for p in sorted(q for q in frames if q in plan):
            a0, b0 = finger_centres(f"{vtkdir}/fingers_{frames[p][0]}.vtu")
            a1, b1 = finger_centres(f"{vtkdir}/fingers_{frames[p][-1]}.vtu")
            d = float(plan[p]["d_done_mm"])
            w.writerow([p, plan[p]["theta_deg"], *(f"{v:.3f}" for v in (*a0[:2], *b0[:2], *a1[:2], *b1[:2])),
                        f"{a0[2]:.3f}", f"{d:.3f}", f"{speed:g}", f"{d / speed:.2f}"])
    print(f"wrote {out}")


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 1.0)
