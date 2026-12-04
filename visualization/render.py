# ParaView render script -- run with:
#   pvbatch visualization/render.py <scientific|presentation> [series.pvd] [outdir] [first:last:step]
# Tested with ParaView 6.2.1 (offscreen). Uses only ParaView readers/filters/representations/camera/SaveScreenshot.
#   scientific   : fixed camera, axes + colour bar. Baryons (bulge+disk) coloured by galaxy of origin, halo faint.
#   presentation : orbiting camera, disk particles coloured by speed, trails (ParaView's TemporalParticlesToPathlines,
#                  built from the *saved* particle positions), faint dark-matter halo, time label.
import math, os, sys
from paraview.simple import *

mode = sys.argv[1] if len(sys.argv) > 1 else "scientific"
pvd = sys.argv[2] if len(sys.argv) > 2 else "data/merger_n20000/series.pvd"
outdir = sys.argv[3] if len(sys.argv) > 3 else os.path.join("output", "render_" + mode)
sel = sys.argv[4] if len(sys.argv) > 4 else ""
RES = [3840, 2160]
TRAIL_POINTS = 9      # frames of history per trail
TRAIL_EVERY = 3        # trail only every 3rd disk particle (keeps the image readable)
os.makedirs(outdir, exist_ok=True)

reader = PVDReader(FileName=pvd)
view = CreateView("RenderView")
view.ViewSize = RES
view.Background = [0.005, 0.005, 0.02]
view.UseColorPaletteForBackground = 0
view.OrientationAxesVisibility = 1 if mode == "scientific" else 0

def component(lo, hi):
    f = Threshold(Input=reader)
    f.Scalars = ["POINTS", "component"]
    f.LowerThreshold, f.UpperThreshold = lo, hi
    return f

baryons = component(0, 1)   # bulge point + disk
halo = component(2, 2)

def points(src, size, opacity=1.0):
    d = Show(src, view)
    d.SetRepresentationType("Points")
    d.RenderPointsAsSpheres = 1
    d.PointSize = size
    d.Opacity = opacity
    return d

if mode == "presentation":
    lut = GetColorTransferFunction("speed")
    lut.ApplyPreset("Plasma", True)
    lut.RescaleTransferFunction(0.2, 2.0)  # fixed range: comparable colours between frames
    lut.AutomaticRescaleRangeMode = "Never"
    dh = points(halo, 2, 0.07); ColorBy(dh, None); dh.AmbientColor = dh.DiffuseColor = [0.35, 0.45, 0.8]
    db = points(baryons, 5.5); ColorBy(db, ("POINTS", "speed"))
    sub = MaskPoints(Input=baryons, OnRatio=TRAIL_EVERY, MaximumNumberofPoints=10**7,
                     GenerateVertices=1, SingleVertexPerCell=1, RandomSampling=0)
    trails = TemporalParticlesToPathlines(Input=sub, Selection=None)
    trails.IdChannelArray = "particle_id"
    trails.MaxTrackLength = TRAIL_POINTS
    trails.MaskPoints = 1
    trails.KeepDeadTrails = 0
    dt_ = Show(trails, view)
    dt_.SetRepresentationType("Surface")
    dt_.LineWidth = 1.6
    dt_.Opacity = 0.35
    ColorBy(dt_, ("POINTS", "speed"))
    label = Text(Text="")
    dl = Show(label, view); dl.FontSize = 28; dl.WindowLocation = "Upper Left Corner"; dl.Color = [0.8, 0.8, 0.9]
else:
    lutg = GetColorTransferFunction("galaxy_id"); lutg.ApplyPreset("Cool to Warm", True)
    dh = points(halo, 2, 0.12); ColorBy(dh, ("POINTS", "galaxy_id"))
    db = points(baryons, 5); ColorBy(db, ("POINTS", "galaxy_id"))
    db.SetScalarBarVisibility(view, True)

scene = GetAnimationScene()
scene.UpdateAnimationUsingDataTimeSteps()
times = list(reader.TimestepValues)
idx = list(range(len(times)))
if sel:
    a, b, c = (sel.split(":") + ["1"])[:3]
    idx = idx[int(a):int(b):int(c)]
n = len(times)
for i in idx:
    scene.AnimationTime = times[i]
    if mode == "presentation":  # slow orbit; the data itself is untouched
        a = 2 * math.pi * i / n * 0.6
        view.CameraPosition = [30 * math.cos(a), 30 * math.sin(a), 13]
        view.CameraFocalPoint = [0, 0, 0]
        view.CameraViewUp = [0, 0, 1]
        label.Text = "t = %.1f" % times[i]
    else:  # fixed camera so motion is not an artefact of camera changes
        view.CameraPosition = [0, -34, 17]
        view.CameraFocalPoint = [0, 0, 0]
        view.CameraViewUp = [0, 0, 1]
    Render(view)
    SaveScreenshot(os.path.join(outdir, "frame_%05d.png" % i), view, ImageResolution=RES)
print("wrote", len(idx), "frames to", outdir)
