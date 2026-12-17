"""ParaView view of one probe run of experiments/stokes/probe_sizes.jl.

Loads the run's series from <case>/data/vtkFiles: the mesh (geometry.pvd, Tet10, coloured by the speed |v|),
the probe's surface (probe.pvd, translucent blue, moving with the probe) and the boundary nodes in contact
(contact.pvd, in_contact = 1, red points). All three share one time axis (the step number), so the time
slider moves them together. --section cuts the mesh at y = 0 (the dent's profile); --save writes the
animation as PNG frames (or a movie when the name ends in .avi/.ogv).

    pvpython probe_view.py <case dir> [--section] [--save frames/probe.png] [--size 1600 900]
    paraview --script=probe_view.py   (then edit CASE below, or run it from the Python shell)

Without the script: File > Open geometry.pvd, probe.pvd and contact.pvd from <case>/data/vtkFiles, Apply,
colour geometry by v (Magnitude), set probe's Opacity to 0.35, threshold contact by in_contact >= 1.
"""
import argparse
import os
import sys

from paraview.simple import (Clip, ColorBy, GetActiveViewOrCreate, GetAnimationScene, GetColorTransferFunction,
                             Hide, OpenDataFile, Render, ResetCamera, SaveAnimation, Show, Threshold)

CASE = None   # set this when running from the ParaView GUI's script dialog


def main(case, section=False, save=None, size=(1600, 900)):
    vtk = os.path.join(case, "data", "vtkFiles")
    for f in ("geometry.pvd", "probe.pvd", "contact.pvd"):
        if not os.path.isfile(os.path.join(vtk, f)):
            sys.exit(f"missing {f} in {vtk}: run probe_sizes.jl first")
    view = GetActiveViewOrCreate("RenderView")
    view.ViewSize = list(size)
    view.Background = [1.0, 1.0, 1.0]
    view.OrientationAxesVisibility = 1

    mesh = OpenDataFile(os.path.join(vtk, "geometry.pvd"))
    shown = mesh
    if section:                                   # keep y <= 0: the cut face shows the dent's profile
        clip = Clip(Input=mesh)
        clip.ClipType = "Plane"
        clip.ClipType.Origin = [0.0, 0.0, 0.0]
        clip.ClipType.Normal = [0.0, 1.0, 0.0]
        clip.Crinkleclip = 0
        Hide(mesh, view)
        shown = clip
    md = Show(shown, view)
    md.SetRepresentationType("Surface With Edges")
    md.EdgeColor = [0.35, 0.35, 0.35]
    ColorBy(md, ("POINTS", "v", "Magnitude"))
    md.RescaleTransferFunctionToDataRange(True, False)
    md.SetScalarBarVisibility(view, True)
    GetColorTransferFunction("v").ApplyPreset("Viridis (matplotlib)", True)

    probe = OpenDataFile(os.path.join(vtk, "probe.pvd"))
    pd = Show(probe, view)
    pd.SetRepresentationType("Surface")
    ColorBy(pd, None)
    pd.AmbientColor = pd.DiffuseColor = [0.27, 0.51, 0.71]
    pd.Opacity = 0.35

    contact = OpenDataFile(os.path.join(vtk, "contact.pvd"))
    on = Threshold(Input=contact)
    on.Scalars = ["POINTS", "in_contact"]
    try:                                          # ParaView >= 5.10
        on.LowerThreshold, on.UpperThreshold = 0.5, 1.5
    except AttributeError:
        on.ThresholdRange = [0.5, 1.5]
    cd = Show(on, view)
    cd.SetRepresentationType("Points")
    ColorBy(cd, None)
    cd.AmbientColor = cd.DiffuseColor = [0.85, 0.1, 0.1]
    cd.PointSize = 6
    cd.RenderPointsAsSpheres = 1

    view.CameraPosition = [110.0, -150.0, 110.0]
    view.CameraFocalPoint = [0.0, 0.0, 20.0]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    ResetCamera(view)
    scene = GetAnimationScene()
    scene.UpdateAnimationUsingDataTimeSteps()
    Render(view)
    if save:
        os.makedirs(os.path.dirname(os.path.abspath(save)), exist_ok=True)
        SaveAnimation(save, view, ImageResolution=list(size))
    return view


if CASE is not None:
    main(CASE)
elif __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("case", help="a case folder of probe_sizes.jl, e.g. .../Tet2_nz6/sphere_R25")
    ap.add_argument("--section", action="store_true", help="cut the mesh at y = 0")
    ap.add_argument("--save", help="frames (name.png) or a movie (name.avi / name.ogv)")
    ap.add_argument("--size", type=int, nargs=2, default=(1600, 900))
    a = ap.parse_args()
    main(a.case, a.section, a.save, tuple(a.size))
