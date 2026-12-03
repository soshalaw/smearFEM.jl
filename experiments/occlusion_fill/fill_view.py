"""Opens a render_fill.jl run's ParaView series (`series_<A|B>/`): the mesh cut open with a Crinkle clip
(whole elements, not sliced), coloured by a field, its curved P2 cells drawn finer, and the step's zero
crossings.

Screenshot (pvbatch, no window):
    /opt/ParaView/bin/pvbatch fill_view.py <out_dir>/series_B --step 94 --element 1541 --png e1541.png
Window (ParaView's --script takes no arguments, so they go in FILL_VIEW):
    FILL_VIEW="<out_dir>/series_B --step 94 --element 1541" /opt/ParaView/bin/paraview --script=fill_view.py

The cut goes through --origin (default: the centre of --element, else of the mesh) with normal --normal. The
kept side is the one the normal points away from; the camera looks at the cut face from the other side. With
--element the default normal points from the element to the mesh centre, so the element's outer side is kept
and seen from inside: a Crinkle clip keeps every element the plane crosses, so cutting the outer side off an
element near the surface would remove nothing. Without --element it is x. --element E also draws that
element on its own, outlined. Fields: mean_ratio_14 (default; at the guard's 14 points, <= 0 = inside out),
mean_ratio (at the quadrature points), guard (0 untouched, 1 acted on, 2 unresolved), element; point data
v, move, move_since_0, held (1: held by the sticking rule, --stick). v is NaN (grey) at nodes that are not
surface candidates, so the default cut through the mesh centre is grey: look at v with --element on the
surface. Vector fields colour by their length. --range fixes the colour scale (to compare screenshots);
--sphere X Y Z R draws a sphere's outline in the cut (the indentor, when it crosses the cut).
"""
import argparse
import os
import shlex
import sys

from paraview.simple import (Clip, ColorBy, GetActiveViewOrCreate, GetAnimationScene,
                             GetColorTransferFunction, PVDReader, Render, SaveScreenshot, Show, Slice,
                             Sphere, Threshold)

QUALITY_FIELDS = ("mean_ratio", "mean_ratio_14")
POINT_FIELDS = ("v", "move", "move_since_0", "held")


def parse(argv):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("series", help="a run's series folder, e.g. <out_dir>/series_B")
    parser.add_argument("--step", type=int, default=0, help="step n (the series' time)")
    parser.add_argument("--field", default="mean_ratio_14", help="cell or point field to colour by")
    parser.add_argument("--element", type=int, help="element number (smearFEM's, from 1) to cut through")
    parser.add_argument("--origin", type=float, nargs=3, metavar=("X", "Y", "Z"),
                        help="a point on the cut [mm]")
    parser.add_argument("--normal", type=float, nargs=3, metavar=("NX", "NY", "NZ"))
    parser.add_argument("--range", type=float, nargs=2, metavar=("LO", "HI"), help="colour scale")
    parser.add_argument("--sphere", type=float, nargs=4, metavar=("X", "Y", "Z", "R"),
                        help="draw this sphere's outline in the cut [mm]")
    parser.add_argument("--png", help="save a screenshot here (pvbatch)")
    parser.add_argument("--size", type=int, nargs=2, default=(1400, 1000), metavar=("W", "H"))
    return parser.parse_args(argv)


def centre(source, time):
    """Centre and largest extent of `source`'s bounding box at `time`."""
    source.UpdatePipeline(time)
    b = source.GetDataInformation().GetBounds()
    middle = [(b[0] + b[1]) / 2, (b[2] + b[3]) / 2, (b[4] + b[5]) / 2]
    return middle, max(b[1] - b[0], b[3] - b[2], b[5] - b[4])


def towards(a, b):
    """Unit vector from a to b; x when they coincide."""
    d = [b[i] - a[i] for i in range(3)]
    length = sum(c * c for c in d) ** 0.5
    return [c / length for c in d] if length > 1e-9 else [1.0, 0.0, 0.0]


def show_curved(source, view, representation="Surface With Edges"):
    display = Show(source, view)
    display.SetRepresentationType(representation)
    display.NonlinearSubdivisionLevel = 2   # P2 cells drawn through their mid-nodes
    return display


def main(args):
    files = os.path.join(os.path.abspath(args.series), "vtkFiles")
    mesh = PVDReader(FileName=os.path.join(files, "fill.pvd"))
    crossings = PVDReader(FileName=os.path.join(files, "crossings.pvd"))
    view = GetActiveViewOrCreate("RenderView")
    times = mesh.TimestepValues
    steps = [round(t) for t in (times if hasattr(times, "__len__") else [times])]
    if args.step not in steps:      # ParaView would quietly show the nearest step instead
        sys.exit(f"step {args.step} is not in the series (steps {steps[0]} to {steps[-1]})")
    scene = GetAnimationScene()
    scene.UpdateAnimationUsingDataTimeSteps()
    scene.AnimationTime = float(args.step)
    time = float(args.step)

    mesh_centre, size = centre(mesh, time)
    origin, normal, element = mesh_centre, [1.0, 0.0, 0.0], None
    if args.element is not None:
        element = Threshold(Input=mesh, Scalars=["CELLS", "element"], LowerThreshold=args.element,
                            UpperThreshold=args.element)
        origin, size = centre(element, time)
        normal = towards(origin, mesh_centre)
    origin = args.origin or origin
    normal = args.normal or normal

    clip = Clip(Input=mesh, ClipType="Plane", Crinkleclip=1)
    clip.ClipType.Origin = origin
    clip.ClipType.Normal = normal
    display = show_curved(clip, view)
    colour_by = ("POINTS" if args.field in POINT_FIELDS else "CELLS", args.field)
    ColorBy(display, colour_by)
    if element is not None:
        display.Opacity = 0.3       # the cut's other elements stick out towards the camera and would hide it
        solid = show_curved(element, view)    # a source has one display per view: outline it here
        ColorBy(solid, colour_by)
        solid.EdgeColor = [0.0, 0.0, 0.0]
        solid.LineWidth = 3.0
    lut = GetColorTransferFunction(args.field)
    lut.NanColor = [0.75, 0.75, 0.75]
    if args.field in QUALITY_FIELDS:
        lut.ApplyPreset("Cool to Warm", True)
        lut.InvertTransferFunction()                # low quality red
        lut.RescaleTransferFunction(-0.5, 1.0)
    else:
        display.RescaleTransferFunctionToDataRange(True, False)
    if args.range:
        lut.RescaleTransferFunction(*args.range)
    display.SetScalarBarVisibility(view, True)

    if args.sphere:
        ball = Sphere(Center=args.sphere[:3], Radius=args.sphere[3], ThetaResolution=128, PhiResolution=128)
        outline = Slice(Input=ball)
        outline.SliceType = "Plane"
        outline.SliceType.Origin = origin
        outline.SliceType.Normal = normal
        ring = Show(outline, view)
        ring.AmbientColor = ring.DiffuseColor = [0.7, 0.1, 0.5]
        ring.LineWidth = 3.0

    kept_crossings = Clip(Input=crossings, ClipType="Plane")   # those on the camera's side hide the cut
    kept_crossings.ClipType.Origin = origin
    kept_crossings.ClipType.Normal = normal
    dots = Show(kept_crossings, view)
    dots.SetRepresentationType("Points")
    dots.AmbientColor = dots.DiffuseColor = [0.1, 0.6, 0.2]
    dots.PointSize = 2.0

    Render(view)        # paraview.simple resets the camera on a view's first render: place it after that
    distance = 8.0 * size if element is not None else 2.5 * size
    view.CameraFocalPoint = origin
    view.CameraPosition = [origin[i] + distance * normal[i] for i in range(3)]
    view.CameraViewUp = [0.0, 0.0, 1.0] if abs(normal[2]) < 0.9 else [0.0, 1.0, 0.0]
    view.ViewSize = list(args.size)
    Render(view)
    if args.png:
        SaveScreenshot(args.png, view, ImageResolution=list(args.size))


if __name__ == "__main__":
    main(parse(sys.argv[1:] if len(sys.argv) > 1 else shlex.split(os.environ.get("FILL_VIEW", ""))))
