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
element on its own, outlined. Fields: mean_ratio_14 (default; at the monitor's 14 points, <= 0 = inside out),
mean_ratio (at the quadrature points), guard (the monitor: 0 fine, 1 bad after the step, 2 unresolved after the remesh), element; point data
v, move, move_since_0, held (1: held by the sticking rule, --stick). v is NaN (grey) at nodes that are not
surface candidates, so the default cut through the mesh centre is grey: look at v with --element on the
surface. Vector fields colour by their length. --range fixes the colour scale (to compare screenshots);
--sphere X Y Z R draws a sphere's outline in the cut (the indentor, when it crosses the cut).

Fusion (needs the series' `phi.pvd`, from field_series.jl): --fused adds the fused surface, φ_s = 0, see-
through, on the camera's side of the cut. --profile xy|xz|yz shows φ_s in the plane z = --at (xy), y = --at
(xz) or x = --at (yz) instead of the cut, seen straight on: φ_s in colour (grey: no camera saw the voxel),
its level sets at --levels (φ_s = 0 thick black), the mesh's outline in the plane (orange), the crossings
within half a voxel of it (green) and --sphere's outline. --at defaults to the mesh's centre. Every profile
is centred on the φ_s grid's centre and drawn at one scale (--scale, half the image height in mm), so all
profiles, of any step and plane, share mm per pixel and position.
    /opt/ParaView/bin/pvbatch fill_view.py <out_dir>/series_A --step 54 --profile yz --png yz_054.png
"""
import argparse
import os
import shlex
import sys

from paraview.simple import (Clip, ColorBy, Contour, FeatureEdges, GetActiveViewOrCreate, GetAnimationScene,
                             GetColorTransferFunction, GetScalarBar, PVDReader, Render, SaveScreenshot, Show,
                             Slice,
                             Sphere, Threshold, Transform)

QUALITY_FIELDS = ("mean_ratio", "mean_ratio_14")
POINT_FIELDS = ("v", "move", "move_since_0", "held")
PROFILE_NORMALS = {"xy": [0.0, 0.0, 1.0], "xz": [0.0, 1.0, 0.0], "yz": [1.0, 0.0, 0.0]}
# the camera's side of each plane (along its normal) and the image's up: xy from above (x right, y up),
# xz from -y (x right, z up), yz from +x (y right, z up)
PROFILE_CAMERA = {"xy": (1.0, [0.0, 1.0, 0.0]), "xz": (-1.0, [0.0, 0.0, 1.0]), "yz": (1.0, [0.0, 0.0, 1.0])}
MU = 3.137     # mm, the reconstruction's truncation: the colour scale of φ_s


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
    parser.add_argument("--fused", action="store_true", help="add the fused surface, phi_s = 0")
    parser.add_argument("--profile", choices=sorted(PROFILE_NORMALS), help="phi_s in the plane xy, xz or yz")
    parser.add_argument("--at", type=float, help="the profile plane's z (xy), y (xz) or x (yz) [mm]")
    parser.add_argument("--scale", type=float, default=45.0,
                        help="profiles: half the image height [mm], the same for every image")
    parser.add_argument("--levels", type=float, nargs="+", default=[-2.0, -1.0, 0.0, 1.0, 2.0],
                        help="phi_s level sets drawn in the profile [mm]")
    parser.add_argument("--zero-only", action="store_true",
                        help="profile: only phi_s = 0, the mesh outline and the sphere")
    parser.add_argument("--bar-font", type=int, help="profile: colour bar text size [px]")
    parser.add_argument("--no-axes", action="store_true", help="hide the orientation axes")
    parser.add_argument("--outline-colour", type=float, nargs=3, default=[0.88, 0.51, 0.03],
                        metavar=("R", "G", "B"), help="profile: the mesh outline's colour (default orange)")
    parser.add_argument("--outline-width", type=float, default=3.0, help="profile: outline width [px]")
    parser.add_argument("--no-outline", action="store_true", help="profile: leave the mesh's outline out")
    parser.add_argument("--no-crossings", action="store_true", help="profile: leave the crossings out")
    parser.add_argument("--no-bar", action="store_true", help="profile: no colour bar")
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
    phi = None
    if args.fused or args.profile:
        phi_file = os.path.join(files, "phi.pvd")
        if not os.path.exists(phi_file):
            sys.exit(f"{phi_file} is missing: run field_series.jl on the run's recon.h5 first")
        phi = PVDReader(FileName=phi_file)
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
    if args.profile:
        show_profile(args, view, mesh, phi, crossings, mesh_centre, size)
        return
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

    if args.fused:
        fused = Clip(Input=Contour(Input=phi, ContourBy=["POINTS", "phi"], Isosurfaces=[0.0]),
                     ClipType="Plane")
        fused.ClipType.Origin = origin
        fused.ClipType.Normal = normal
        fused.Invert = 0        # the camera's side: behind the cut it would be hidden by the mesh
        surface = Show(fused, view)
        surface.ColorArrayName = ["POINTS", ""]   # one plain colour
        surface.AmbientColor = surface.DiffuseColor = [0.18, 0.37, 0.82]
        surface.Opacity = 0.35

    Render(view)        # paraview.simple resets the camera on a view's first render: place it after that
    distance = 8.0 * size if element is not None else 2.5 * size
    view.CameraFocalPoint = origin
    view.CameraPosition = [origin[i] + distance * normal[i] for i in range(3)]
    view.CameraViewUp = [0.0, 0.0, 1.0] if abs(normal[2]) < 0.9 else [0.0, 1.0, 0.0]
    view.ViewSize = list(args.size)
    Render(view)
    if args.png:
        SaveScreenshot(args.png, view, ImageResolution=list(args.size))


def show_profile(args, view, mesh, phi, crossings, mesh_centre, size):
    """φ_s in one plane, seen straight on, with its level sets, the mesh's outline and the crossings."""
    normal = PROFILE_NORMALS[args.profile]
    axis = normal.index(1.0)
    origin = list(mesh_centre)
    if args.at is not None:
        origin[axis] = args.at

    def cut(source):
        plane = Slice(Input=source)
        plane.SliceType = "Plane"
        plane.SliceType.Origin = origin
        plane.SliceType.Normal = normal
        return plane

    field = cut(phi)
    if not args.zero_only:
        background = Show(field, view)
        ColorBy(background, ("POINTS", "phi"))
        lut = GetColorTransferFunction("phi")
        lut.ApplyPreset("Cool to Warm", True)
        lut.NanColor = [0.82, 0.82, 0.82]
        lut.RescaleTransferFunction(*(args.range or (-MU, MU)))
        background.SetScalarBarVisibility(view, not args.no_bar)
        if args.bar_font and not args.no_bar:
            bar = GetScalarBar(lut, view)
            bar.Title, bar.ComponentTitle = "phi_s [mm]", ""
            bar.TitleColor = bar.LabelColor = [0.0, 0.0, 0.0]
            bar.TitleFontSize = bar.LabelFontSize = args.bar_font
            bar.ScalarBarThickness = args.bar_font // 2
            bar.ScalarBarLength = 0.6
            bar.UseCustomLabels, bar.CustomLabels = 1, [-2.0, -1.0, 0.0, 1.0, 2.0]   # no rounded repeats
            bar.LabelFormat, bar.RangeLabelFormat = "%.0f", "%.1f"
    if args.no_axes:
        view.OrientationAxesVisibility = 0

    def lifted(source):
        """`source` moved 0.3 mm towards the camera, so it is drawn over the coplanar φ_s slice."""
        moved = Transform(Input=source)
        moved.Transform = "Transform"
        moved.Transform.Translate = [toward * c * 0.3 for c in normal]
        return moved

    toward, up = PROFILE_CAMERA[args.profile]
    others = [] if args.zero_only else [v for v in args.levels if v != 0.0]
    for values, colour, width in ((others, [0.25, 0.25, 0.25], 1.5), ([0.0], [0.0, 0.0, 0.0], 4.0)):
        if not values:
            continue
        lines = Show(lifted(Contour(Input=field, ContourBy=["POINTS", "phi"], Isosurfaces=values)), view)
        lines.ColorArrayName = ["POINTS", ""]   # one plain colour
        lines.AmbientColor = lines.DiffuseColor = colour
        lines.LineWidth = width

    outline = FeatureEdges(Input=cut(mesh), BoundaryEdges=1, FeatureEdges=0, NonManifoldEdges=0,
                           ManifoldEdges=0)
    edge = Show(lifted(outline), view)
    edge.Visibility = 0 if args.no_outline else 1
    edge.ColorArrayName = ["POINTS", ""]   # one plain colour
    edge.AmbientColor = edge.DiffuseColor = args.outline_colour
    edge.LineWidth = args.outline_width

    near = crossings          # the crossings within half a voxel of the plane, either side
    for side in (1.0, -1.0):
        near = Clip(Input=near, ClipType="Plane")
        near.ClipType.Origin = [origin[i] - side * 0.5 * normal[i] for i in range(3)]
        near.ClipType.Normal = [side * c for c in normal]
        near.Invert = 0     # keep the side the normal points to: the slab between the two planes
    dots = Show(lifted(near), view)
    dots.Visibility = 0 if args.zero_only or args.no_crossings else 1
    dots.SetRepresentationType("Points")
    dots.ColorArrayName = ["POINTS", ""]   # one plain colour
    dots.AmbientColor = dots.DiffuseColor = [0.1, 0.6, 0.2]
    dots.PointSize = 4.0

    if args.sphere:
        ball = Sphere(Center=args.sphere[:3], Radius=args.sphere[3], ThetaResolution=128, PhiResolution=128)
        ring = Show(lifted(cut(ball)), view)
        ring.ColorArrayName = ["POINTS", ""]   # one plain colour
        ring.AmbientColor = ring.DiffuseColor = [0.7, 0.1, 0.5]
        ring.Ambient, ring.Diffuse = 1.0, 0.0     # the slice keeps the sphere's normals: unlit, else dark
        ring.LineWidth = 3.0

    Render(view)
    view.CameraParallelProjection = 1
    # fixed centre (the grid's, in the plane) and scale: images of different steps and planes line up
    phi.UpdatePipeline()
    b = phi.GetDataInformation().GetBounds()
    focus = [(b[2 * i] + b[2 * i + 1]) / 2 for i in range(3)]
    focus[axis] = origin[axis]
    view.CameraFocalPoint = focus
    view.CameraPosition = [focus[i] + toward * 2 * size * normal[i] for i in range(3)]
    view.CameraViewUp = up
    view.CameraParallelScale = args.scale
    view.ViewSize = list(args.size)
    Render(view)
    if args.png:
        SaveScreenshot(args.png, view, ImageResolution=list(args.size))


if __name__ == "__main__":
    main(parse(sys.argv[1:] if len(sys.argv) > 1 else shlex.split(os.environ.get("FILL_VIEW", ""))))
