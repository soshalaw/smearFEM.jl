"""One 3D scene of the whole word: every letter's run (xmas.jl) side by side, from its ParaView files.

Each letter is drawn as in gripper_render.py (body coloured by the speed |v| with its edges, its own two fingers as
translucent blue prisms), shifted along x so the letters stand in a row. All runs are played on one clock: frame f
shows step round(f (n_L - 1) / (F - 1)) + 1 of letter L, so every letter starts at the cube and ends on its final
shape together. One colour scale for all. The GIF plays once and stays on the final frame.

    python3 xmas_render.py <out dir> <letter dir> [<letter dir> ...] [--frames 120] [--duration 15] [--gap 12]

Writes <out dir>/xmas_3d.gif and <out dir>/xmas_3d.png. Needs the `vtk` Python package and OSMesa or EGL.
"""
import argparse
import math
import os

import numpy as np
import vtk
from PIL import Image, ImageDraw, ImageFont
from vtk.util.numpy_support import vtk_to_numpy

SIZE = (1800, 700)
TILT = 35.0


def _read(path):
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(path)
    r.Update()
    return r.GetOutput()


def _count(vtkdir):
    return len([f for f in os.listdir(vtkdir) if f.startswith("geometry_") and f.endswith(".vtu")])


def _pinch(grid):
    a = grid.GetFieldData().GetArray("pinch")
    return int(a.GetValue(0)) if a is not None else 0


def _shifted(data, dx):
    t = vtk.vtkTransform()
    t.Translate(dx, 0.0, 0.0)
    f = vtk.vtkTransformFilter()
    f.SetTransform(t)
    f.SetInputData(data)
    f.Update()
    return f.GetOutput()


def _letter_actors(vtkdir, step, dx, lut, vmax):
    g = _read(f"{vtkdir}/geometry_{step}.vtu")
    calc = vtk.vtkArrayCalculator()
    calc.SetInputData(_shifted(g, dx))
    calc.AddVectorArrayName("v")
    calc.SetFunction("mag(v)")
    calc.SetResultArrayName("speed")
    calc.Update()
    surf = vtk.vtkDataSetSurfaceFilter()
    surf.SetInputData(calc.GetOutput())
    surf.SetNonlinearSubdivisionLevel(2)
    surf.Update()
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
    edge.GetProperty().SetOpacity(0.25)

    f = _shifted(_read(f"{vtkdir}/fingers_{step}.vtu"), dx)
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
    return (mesh, edge, fingers, fedge), _pinch(g)


def _render(letters, steps, lut, vmax, centre, width):
    ren = vtk.vtkRenderer()
    ren.SetBackground(1, 1, 1)
    pinches = []
    for (vtkdir, dx, _), s in zip(letters, steps):
        actors, p = _letter_actors(vtkdir, s, dx, lut, vmax)
        for a in actors:
            ren.AddActor(a)
        pinches.append(p)
    bar = vtk.vtkScalarBarActor()
    bar.SetLookupTable(lut)
    bar.SetTitle("speed (mm/s)")
    bar.SetNumberOfLabels(4)
    bar.SetLabelFormat("%.2f")
    bar.SetWidth(0.05)
    bar.SetHeight(0.45)
    bar.SetPosition(0.01, 0.05)
    bar.UnconstrainedFontSizeOn()
    for t, size in ((bar.GetTitleTextProperty(), 18), (bar.GetLabelTextProperty(), 16)):
        t.SetColor(0, 0, 0)
        t.SetFontSize(size)
        t.ShadowOff()
        t.ItalicOff()
        t.BoldOff()
    ren.AddViewProp(bar)
    cam = ren.GetActiveCamera()
    angle = 22.0  # vertical view angle; the horizontal one follows from the aspect ratio
    half_h = math.degrees(math.atan(math.tan(math.radians(angle / 2)) * SIZE[0] / SIZE[1]))
    d = 1.08 * (0.5 * width + 45.0) / math.tan(math.radians(half_h))
    cx, cy = centre
    cam.SetFocalPoint(cx, cy, 15)
    cam.SetPosition(cx, cy - d * math.sin(math.radians(TILT)), 15 + d * math.cos(math.radians(TILT)))
    cam.SetViewUp(0, 1, 0)
    cam.SetViewAngle(angle)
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
    return Image.fromarray(np.ascontiguousarray(arr)), pinches


def render_word(out, cases, frames=120, duration=15.0, gap=12.0):
    # each letter is placed by its final footprint, so the finished word is evenly spaced
    raw = []
    for case in cases:
        vtkdir = os.path.join(case, "data", "vtkFiles")
        n = _count(vtkdir)
        end = vtk_to_numpy(_read(f"{vtkdir}/geometry_{n}.vtu").GetPoints().GetData())
        raw.append((vtkdir, n, end[:, 0].min(), end[:, 0].max(), 0.5 * (end[:, 1].min() + end[:, 1].max())))
    letters, x = [], 0.0
    for vtkdir, n, lo, hi, _ in raw:
        letters.append((vtkdir, x - lo, n))
        x += (hi - lo) + gap
    width = x - gap
    centre = (0.5 * width, float(np.mean([r[4] for r in raw])))
    vmax = 0.0
    for vtkdir, _, n in letters:
        for s in sorted(set(np.linspace(1, n, min(n, 15)).round().astype(int))):
            v = vtk_to_numpy(_read(f"{vtkdir}/geometry_{s}.vtu").GetPointData().GetArray("v"))
            vmax = max(vmax, float(np.linalg.norm(v, axis=1).max()))
    lut = vtk.vtkLookupTable()
    lut.SetHueRange(0.67, 0.0)
    lut.SetTableRange(0.0, vmax)
    lut.Build()
    names = [os.path.basename(os.path.normpath(c)) for c in cases]
    word = "".join("-" if nm == "dash" else nm for nm in names)
    try:
        font = ImageFont.truetype("DejaVuSans.ttf", 26)
    except OSError:
        font = ImageFont.load_default()
    out_frames = []
    for f in range(frames):
        steps = [int(round(f * (n - 1) / (frames - 1))) + 1 for _, _, n in letters]
        img, pinches = _render(letters, steps, lut, vmax, centre, width)
        frame = Image.new("RGB", (SIZE[0], SIZE[1] + 54), "white")
        frame.paste(img, (0, 54))
        label = "    ".join(f"{'-' if nm == 'dash' else nm}: pinch {p}" for nm, p in zip(names, pinches))
        ImageDraw.Draw(frame).text((20, 14), f"{word}    {label}    {100 * f // (frames - 1)} %",
                                   fill="black", font=font)
        out_frames.append(frame)
        print(f"frame {f + 1}/{frames}", flush=True)
    os.makedirs(out, exist_ok=True)
    gif = os.path.join(out, "xmas_3d.gif")
    # no loop extension: the GIF plays once and stays on the finished word (owner: no cycling)
    durations = [int(1000 * duration / frames)] * (frames - 1) + [3000]
    out_frames[0].save(gif, save_all=True, append_images=out_frames[1:], duration=durations, optimize=True)
    out_frames[-1].save(os.path.join(out, "xmas_3d.png"))
    return gif


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("cases", nargs="+")
    ap.add_argument("--frames", type=int, default=120)
    ap.add_argument("--duration", type=float, default=15.0)
    ap.add_argument("--gap", type=float, default=12.0)
    a = ap.parse_args()
    print("wrote", render_word(a.out, a.cases, a.frames, a.duration, a.gap), flush=True)
