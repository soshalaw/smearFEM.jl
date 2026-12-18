"""Rendered animation of a sculpted letter (xmas.jl), from its ParaView files (VTK offscreen).

Each frame shows the body coloured by the speed |v| with its edges and the two fingers as translucent blue
boxes, seen from above, tilted 35 degrees from the vertical. One colour scale for the whole run. Writes
<letter dir>/paraview_view.gif and <letter dir>/paraview_end.png.

    python3 gripper_render.py <letter dir> [<letter dir> ...] [--frames 120] [--duration 12]

Needs the `vtk` Python package (pip install vtk) and, without a display, OSMesa or EGL (libosmesa6).
"""
import argparse
import math
import os

import numpy as np
import vtk
from PIL import Image, ImageDraw, ImageFont
from vtk.util.numpy_support import vtk_to_numpy

SIZE = (900, 820)
TILT = 35.0


def _read(path):
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(path)
    r.Update()
    return r.GetOutput()


def _speed(grid):
    v = vtk_to_numpy(grid.GetPointData().GetArray("v"))
    return np.linalg.norm(v, axis=1)


def _pinch(grid):
    a = grid.GetFieldData().GetArray("pinch")
    return int(a.GetValue(0)) if a is not None else 0


def _scene(vtkdir, step, vmax, centre):
    g = _read(f"{vtkdir}/geometry_{step}.vtu")
    calc = vtk.vtkArrayCalculator()
    calc.SetInputData(g)
    calc.AddVectorArrayName("v")
    calc.SetFunction("mag(v)")
    calc.SetResultArrayName("speed")
    calc.Update()
    surf = vtk.vtkDataSetSurfaceFilter()
    surf.SetInputData(calc.GetOutput())
    surf.SetNonlinearSubdivisionLevel(2)
    surf.Update()
    lut = vtk.vtkLookupTable()
    lut.SetHueRange(0.67, 0.0)
    lut.SetTableRange(0.0, vmax)
    lut.Build()
    m = vtk.vtkDataSetMapper()
    m.SetInputConnection(surf.GetOutputPort())
    m.SetScalarModeToUsePointFieldData()
    m.SelectColorArray("speed")
    m.SetLookupTable(lut)
    m.SetScalarRange(0.0, vmax)
    mesh = vtk.vtkActor()
    mesh.SetMapper(m)
    edges = vtk.vtkExtractEdges()
    edges.SetInputConnection(surf.GetOutputPort())
    em = vtk.vtkPolyDataMapper()
    em.SetInputConnection(edges.GetOutputPort())
    em.ScalarVisibilityOff()
    edge = vtk.vtkActor()
    edge.SetMapper(em)
    edge.GetProperty().SetColor(0.25, 0.25, 0.25)
    edge.GetProperty().SetOpacity(0.3)

    f = _read(f"{vtkdir}/fingers_{step}.vtu")
    fm = vtk.vtkDataSetMapper()
    fm.SetInputData(f)
    fm.ScalarVisibilityOff()
    fingers = vtk.vtkActor()
    fingers.SetMapper(fm)
    fingers.GetProperty().SetColor(0.27, 0.51, 0.71)
    fingers.GetProperty().SetOpacity(0.35)
    fe = vtk.vtkExtractEdges()
    fe.SetInputData(f)
    fem = vtk.vtkPolyDataMapper()
    fem.SetInputConnection(fe.GetOutputPort())
    fem.ScalarVisibilityOff()
    fedge = vtk.vtkActor()
    fedge.SetMapper(fem)
    fedge.GetProperty().SetColor(0.1, 0.25, 0.55)
    fedge.GetProperty().SetLineWidth(2)

    ren = vtk.vtkRenderer()
    ren.SetBackground(1, 1, 1)
    for a in (mesh, edge, fingers, fedge):
        ren.AddActor(a)
    bar = vtk.vtkScalarBarActor()
    bar.SetLookupTable(lut)
    bar.SetTitle("speed (mm/s)")
    bar.SetNumberOfLabels(4)
    bar.SetLabelFormat("%.2f")
    bar.SetWidth(0.1)
    bar.SetHeight(0.4)
    bar.SetPosition(0.88, 0.05)
    bar.UnconstrainedFontSizeOn()
    for t, size in ((bar.GetTitleTextProperty(), 18), (bar.GetLabelTextProperty(), 16)):
        t.SetColor(0, 0, 0)
        t.SetFontSize(size)
        t.ShadowOff()
        t.ItalicOff()
        t.BoldOff()
    ren.AddViewProp(bar)
    cam = ren.GetActiveCamera()
    d = 170.0
    cx, cy = centre
    cam.SetFocalPoint(cx, cy, 15)
    cam.SetPosition(cx, cy - d * math.sin(math.radians(TILT)), 15 + d * math.cos(math.radians(TILT)))
    cam.SetViewUp(0, 1, 0)
    cam.SetViewAngle(30)
    win = vtk.vtkRenderWindow()
    win.SetOffScreenRendering(1)
    win.SetSize(*SIZE)
    win.AddRenderer(ren)
    win.Render()
    w2i = vtk.vtkWindowToImageFilter()
    w2i.SetInput(win)
    w2i.Update()
    img = w2i.GetOutput()
    w, h, _ = img.GetDimensions()
    arr = vtk_to_numpy(img.GetPointData().GetScalars()).reshape(h, w, -1)[::-1, :, :3]
    win.Finalize()
    return Image.fromarray(np.ascontiguousarray(arr)), _pinch(g)


def render_letter(case, frames=120, duration=12.0):
    vtkdir = os.path.join(case, "data", "vtkFiles")
    n = len([f for f in os.listdir(vtkdir) if f.startswith("geometry_") and f.endswith(".vtu")])
    steps = sorted(set(np.linspace(1, n, min(frames, n)).round().astype(int)))
    vmax = max(_speed(_read(f"{vtkdir}/geometry_{s}.vtu")).max() for s in steps[:: max(1, len(steps) // 15)])
    pts = vtk_to_numpy(_read(f"{vtkdir}/geometry_1.vtu").GetPoints().GetData())
    centre = (0.5 * (pts[:, 0].min() + pts[:, 0].max()), 0.5 * (pts[:, 1].min() + pts[:, 1].max()))
    name = os.path.basename(os.path.normpath(case))
    try:
        font = ImageFont.truetype("DejaVuSans.ttf", 24)
    except OSError:
        font = ImageFont.load_default()
    out = []
    for s in steps:
        img, pinch = _scene(vtkdir, s, vmax, centre)
        frame = Image.new("RGB", (SIZE[0], SIZE[1] + 50), "white")
        frame.paste(img, (0, 50))
        ImageDraw.Draw(frame).text((20, 12), f"letter {name}    pinch {pinch}    frame {s} of {n}",
                                   fill="black", font=font)
        out.append(frame)
    gif = os.path.join(case, "paraview_view.gif")
    # no loop extension: the GIF plays once and stays on the final shape (owner: no cycling)
    durations = [int(1000 * duration / len(out))] * len(out)
    out[0].save(gif, save_all=True, append_images=out[1:], duration=durations, optimize=True)
    out[-1].save(os.path.join(case, "paraview_end.png"))
    return gif


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cases", nargs="+")
    ap.add_argument("--frames", type=int, default=120)
    ap.add_argument("--duration", type=float, default=12.0)
    a = ap.parse_args()
    for case in a.cases:
        print("wrote", render_letter(case, a.frames, a.duration), flush=True)
