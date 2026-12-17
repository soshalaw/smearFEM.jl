"""Rendered animation of a probe_sizes.jl run, from its ParaView files (VTK, offscreen; no ParaView needed).

Each frame shows, side by side, the run as probe_view.py sets it up in ParaView: (left) the mesh coloured by
the speed |v| with its edges, the probe as a translucent blue surface and the contact nodes in red; (right)
the mesh cut at y = 0 seen from -y, which shows the dent and the probe's section. One colour scale for the
whole run. Writes <case>/paraview_view.gif and <case>/paraview_end.png.

    python3 probe_render.py <case dir> [<case dir> ...] [--frames 80] [--duration 10]

Needs the `vtk` Python package (pip install vtk) and, without a display, OSMesa or EGL (libosmesa6).
"""
import argparse
import csv
import os

import numpy as np
import vtk
from PIL import Image, ImageDraw, ImageFont
from vtk.util.numpy_support import vtk_to_numpy

DT = 0.1
SIZE = (900, 720)


def _read(path):
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(path)
    r.Update()
    return r.GetOutput()


def _speed(grid):
    v = vtk_to_numpy(grid.GetPointData().GetArray("v"))
    return np.linalg.norm(v, axis=1)


def _scene(vtkdir, step, vmax, section):
    g = _read(f"{vtkdir}/geometry_{step}.vtu")
    g.GetPointData().SetActiveVectors("v")
    calc = vtk.vtkArrayCalculator()
    calc.SetInputData(g)
    calc.AddVectorArrayName("v")
    calc.SetFunction("mag(v)")
    calc.SetResultArrayName("speed")
    calc.Update()
    src = calc.GetOutput()
    if section:
        plane = vtk.vtkPlane()
        plane.SetOrigin(0, 0, 0)
        plane.SetNormal(0, 1, 0)                 # keeps y >= 0; seen from -y the cut face is in front
        clip = vtk.vtkTableBasedClipDataSet()
        clip.SetInputData(src)
        clip.SetClipFunction(plane)
        clip.Update()
        src = clip.GetOutput()
    surf = vtk.vtkDataSetSurfaceFilter()
    surf.SetInputData(src)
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

    p = _read(f"{vtkdir}/probe_{step}.vtu")
    pm = vtk.vtkDataSetMapper()
    pm.SetInputData(p)
    pm.ScalarVisibilityOff()
    probe = vtk.vtkActor()
    probe.SetMapper(pm)
    probe.GetProperty().SetColor(0.27, 0.51, 0.71)
    probe.GetProperty().SetOpacity(0.3 if not section else 0.25)

    c = _read(f"{vtkdir}/contact_{step}.vtu")
    th = vtk.vtkThreshold()
    th.SetInputData(c)
    th.SetInputArrayToProcess(0, 0, 0, 0, "in_contact")
    th.SetLowerThreshold(0.5)
    th.SetUpperThreshold(1.5)
    th.Update()
    on = th.GetOutput()
    if section:                                  # only the contact nodes near the cut
        pts = vtk_to_numpy(on.GetPoints().GetData()) if on.GetNumberOfPoints() else np.zeros((0, 3))
        keep = vtk.vtkPoints()
        for x in pts[np.abs(pts[:, 1]) < 3.0]:
            keep.InsertNextPoint(*x)
        poly = vtk.vtkPolyData()
        poly.SetPoints(keep)
        vg = vtk.vtkVertexGlyphFilter()
        vg.SetInputData(poly)
        vg.Update()
        on = vg.GetOutput()
    cm = vtk.vtkDataSetMapper()
    cm.SetInputData(on)
    cm.ScalarVisibilityOff()
    contact = vtk.vtkActor()
    contact.SetMapper(cm)
    contact.GetProperty().SetColor(0.85, 0.1, 0.1)
    contact.GetProperty().SetPointSize(7)
    contact.GetProperty().SetRepresentationToPoints()
    contact.GetProperty().RenderPointsAsSpheresOn()

    ren = vtk.vtkRenderer()
    ren.SetBackground(1, 1, 1)
    for a in (mesh, edge, contact, probe):
        ren.AddActor(a)
    if not section:
        bar = vtk.vtkScalarBarActor()
        bar.SetLookupTable(lut)
        bar.SetTitle("speed (mm/s)")
        bar.SetNumberOfLabels(4)
        bar.SetLabelFormat("%.2f")
        bar.SetWidth(0.1)
        bar.SetHeight(0.45)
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
    cam.SetViewUp(0, 0, 1)
    if section:
        cam.SetFocalPoint(0, 0, 25)
        cam.SetPosition(0, -170, 25)
        cam.SetParallelProjection(True)
        cam.SetParallelScale(33)
    else:
        cam.SetFocalPoint(0, 0, 22)
        cam.SetPosition(115, -160, 105)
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
    return Image.fromarray(np.ascontiguousarray(arr))


def _csv(path):
    with open(path) as f:
        return [[float(x) for x in row] for row in csv.reader(f)]


def render_case(case, frames=80, duration=10.0):
    vtkdir = os.path.join(case, "data", "vtkFiles")
    n = len([f for f in os.listdir(vtkdir) if f.startswith("geometry_") and f.endswith(".vtu")])
    steps = sorted(set(np.linspace(1, n, min(frames, n)).round().astype(int)))
    vmax = max(_speed(_read(f"{vtkdir}/geometry_{s}.vtu")).max() for s in steps[:: max(1, len(steps) // 10)])
    travel = {round(r[0], 6): r[1] for r in _csv(os.path.join(case, "data", "travel.csv"))}
    name = os.path.basename(os.path.normpath(case))
    try:
        font = ImageFont.truetype("DejaVuSans.ttf", 24)
    except OSError:
        font = ImageFont.load_default()
    out = []
    for s in steps:
        left, right = _scene(vtkdir, s, vmax, False), _scene(vtkdir, s, vmax, True)
        c = _read(f"{vtkdir}/contact_{s}.vtu")
        ncontact = int(vtk_to_numpy(c.GetPointData().GetArray("in_contact")).sum())
        t = (s - 1) * DT
        frame = Image.new("RGB", (2 * SIZE[0], SIZE[1] + 50), "white")
        frame.paste(left, (0, 50))
        frame.paste(right, (SIZE[0], 50))
        ImageDraw.Draw(frame).text(
            (20, 12), f"{name}    t = {t:.1f} s    probe travel {travel.get(round(t, 6), float('nan')):.2f} mm"
                      f"    contact {ncontact} nodes    (right: cut at y = 0)", fill="black", font=font)
        out.append(frame)
    gif = os.path.join(case, "paraview_view.gif")
    out[0].save(gif, save_all=True, append_images=out[1:], duration=int(1000 * duration / len(out)), loop=0,
                optimize=True)
    out[-1].save(os.path.join(case, "paraview_end.png"))
    return gif


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cases", nargs="+")
    ap.add_argument("--frames", type=int, default=80)
    ap.add_argument("--duration", type=float, default=10.0)
    a = ap.parse_args()
    for case in a.cases:
        print("wrote", render_case(case, a.frames, a.duration), flush=True)
