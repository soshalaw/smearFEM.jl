# Frames of a probe or level-set run's contact surface (contact.pvd and contact_nodes.pvd from
# write_probe_run) over the deforming body (the run's geometry.pvd), rendered by pvbatch: an oblique view
# and a view from straight above. Contact faces orange (red: with a node that joined), joined nodes as red
# dots, the probe (probe.pvd) as a translucent blue surface in the oblique view.
#
#   pvbatch --force-offscreen-rendering contact_surface_view.py <contact.pvd (contact_nodes.pvd beside it)> <frame dir> <max frames>
#
# Called by contact_surface_gif (levelset_contact_squeeze.jl), which turns the frames into a GIF.
import math
import os
import sys

import numpy as np

from paraview import servermanager as sm
from paraview.simple import *
from vtk.numpy_interface import dataset_adapter as dsa

pvd, out_dir, max_frames = sys.argv[1], sys.argv[2], int(sys.argv[3])
src = PVDReader(FileName=pvd)
times = list(src.TimestepValues)
stride = max(1, -(-len(times) // max_frames))
frames = times[::stride]
if frames[-1] != times[-1]:
    frames.append(times[-1])

# drawn 0.05 mm above the body it lies on, so the two coincident surfaces do not fight for pixels
lifted = Transform(Input=src)
lifted.Transform.Translate = [0, 0, 0.05]
lut = GetColorTransferFunction("joined")
lut.InterpretValuesAsCategories = 1
lut.Annotations = ["0", "contact from the start", "1", "contact with a joined node"]
lut.IndexedColors = [0.93, 0.55, 0.15, 0.82, 0.16, 0.24]

nodes = PVDReader(FileName=pvd.replace("contact.pvd", "contact_nodes.pvd"))
joined_pts = Threshold(Input=nodes, Scalars=["POINTS", "joined"], LowerThreshold=0.5, UpperThreshold=1.5)


probe = PVDReader(FileName=pvd.replace("contact.pvd", "probe.pvd"))
body = ExtractSurface(Input=PVDReader(FileName=pvd.replace("contact.pvd", "geometry.pvd")))


def bounds(t):
    body.UpdatePipeline(t)
    return sm.Fetch(body).GetBounds()


# one camera for the whole run: the tallest shape is the first, the widest the last
b0, b1 = bounds(times[0]), bounds(times[-1])
z_top = max(b0[5], b1[5])
r_max = max(abs(v) for v in b0[:4] + b1[:4])
oblique = [60, -60, 70]
el = math.atan2(oblique[2], math.hypot(oblique[0], oblique[1]))
oblique_scale = 0.6 * (z_top * math.cos(el) + 2 * r_max * math.sin(el))


def make_view(position, up, scale, focal_z, with_probe):
    view = CreateRenderView()
    view.ViewSize = [700, 620]
    view.OrientationAxesVisibility = 0
    view.Background = [1, 1, 1]
    view.UseColorPaletteForBackground = 0
    b = Show(body, view)
    b.SetRepresentationType("Surface")
    b.AmbientColor = b.DiffuseColor = [0.80, 0.82, 0.84]
    b.ColorArrayName = [None, ""]
    rep = Show(lifted, view)
    rep.SetRepresentationType("Surface With Edges")
    rep.EdgeColor = [0.35, 0.25, 0.15]
    rep.NonlinearSubdivisionLevel = 2
    ColorBy(rep, ("CELLS", "joined"))
    rep.LookupTable = lut
    pts = Show(joined_pts, view)
    pts.SetRepresentationType("Points")
    pts.PointSize = 15
    pts.RenderPointsAsSpheres = 1
    pts.AmbientColor = pts.DiffuseColor = [0.82, 0.16, 0.24]
    pts.ColorArrayName = [None, ""]
    view.CameraPosition = position
    if with_probe:
        pr = Show(probe, view)
        pr.SetRepresentationType("Surface")
        pr.Opacity = 0.3                      # translucent: the contact surface under it stays visible
        pr.AmbientColor = pr.DiffuseColor = [0.10, 0.30, 0.65]
        pr.ColorArrayName = [None, ""]
    view.CameraFocalPoint = [0, 0, focal_z]
    view.CameraViewUp = up
    view.CameraParallelProjection = 1
    view.CameraParallelScale = scale
    return view, rep


top, top_rep = make_view(oblique, [0, 0, 1], oblique_scale, z_top / 2, True)
above, _ = make_view([0, 0, 120], [0, 1, 0], 1.12 * r_max, 0, False)   # straight down, no probe: the rim
key = Text(Text="orange: contact surface   red dots: joined nodes   blue: probe")
key_rep = Show(key, above)
key_rep.Color = [0.1, 0.1, 0.1]
key_rep.FontSize = 13
key_rep.WindowLocation = "Lower Center"
title = Text()
title_rep = Show(title, top)
title_rep.Color = [0.1, 0.1, 0.1]
title_rep.FontSize = 16
title_rep.WindowLocation = "Upper Left Corner"

layout = CreateLayout("contact")
layout.SplitHorizontal(0, 0.5)
layout.AssignView(1, top)
layout.AssignView(2, above)

os.makedirs(out_dir, exist_ok=True)
for n, t in enumerate(frames, start=1):
    src.UpdatePipeline(t)
    d = dsa.WrapDataObject(sm.Fetch(src))
    nodes.UpdatePipeline(t)
    nd = dsa.WrapDataObject(sm.Fetch(nodes))
    # a step without contact nodes has no `joined` field (WriteVTK cannot write an empty array)
    joined_now = nd.PointData["joined"] if "joined" in nd.PointData.keys() else np.zeros(0)
    title.Text = "t = %.1f s   contact %d nodes (%d joined), %d faces" % (
        float(d.FieldData["t_s"][0]), len(joined_now), int(joined_now.sum()), d.GetNumberOfCells())
    for view in (top, above):
        view.ViewTime = t
    probe.UpdatePipeline(t)
    SaveScreenshot(os.path.join(out_dir, "f_%04d.png" % n), layout, ImageResolution=[2000, 900])
print("frames", len(frames), "of", len(times), "steps")
