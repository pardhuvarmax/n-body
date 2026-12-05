# ParaView render of single frames for the paper (closer camera, larger points) -- run with:
#   pvbatch visualization/render_paper.py <scientific|presentation> <frame index> <out.png> [camera distance] [point size]
# Same data/filters as render.py (PVDReader, Threshold, MaskPoints, TemporalParticlesToPathlines), only camera/point size/axes differ.
import math, os, sys
from paraview.simple import *
UI = os.environ.get("KB_UI", "0") == "1"   # KB_UI=1 adds ParaView's colour bar, orientation axes and time label (default: clean images)
mode, fi, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
dist = float(sys.argv[4]) if len(sys.argv) > 4 else 24.0
psize = float(sys.argv[5]) if len(sys.argv) > 5 else 8.0
RES = [int(v) for v in os.environ.get("KB_RES", "2560x1440").split("x")]
reader = PVDReader(FileName="data/merger_n20000/series.pvd")
view = CreateView("RenderView"); view.ViewSize = RES
view.Background = [0.005, 0.005, 0.02]; view.UseColorPaletteForBackground = 0
view.OrientationAxesVisibility = 1 if (mode == "scientific" and UI) else 0
def component(lo, hi):
    f = Threshold(Input=reader); f.Scalars = ["POINTS", "component"]; f.LowerThreshold, f.UpperThreshold = lo, hi; return f
baryons, halo = component(0, 1), component(2, 2)
def points(src, size, opacity=1.0):
    d = Show(src, view); d.SetRepresentationType("Points"); d.RenderPointsAsSpheres = 1; d.PointSize = size; d.Opacity = opacity; return d
scene = GetAnimationScene(); scene.UpdateAnimationUsingDataTimeSteps(); times = list(reader.TimestepValues); n = len(times)
if mode == "presentation":
    lut = GetColorTransferFunction("speed"); lut.ApplyPreset("Plasma", True); lut.RescaleTransferFunction(0.2, 2.0); lut.AutomaticRescaleRangeMode = "Never"
    dh = points(halo, 3, 0.10); ColorBy(dh, None); dh.AmbientColor = dh.DiffuseColor = [0.35, 0.45, 0.8]
    db = points(baryons, psize); ColorBy(db, ("POINTS", "speed")); db.SetScalarBarVisibility(view, UI)
    sub = MaskPoints(Input=baryons, OnRatio=3, MaximumNumberofPoints=10**7, GenerateVertices=1, SingleVertexPerCell=1, RandomSampling=0)
    trails = TemporalParticlesToPathlines(Input=sub, Selection=None); trails.IdChannelArray = "particle_id"; trails.MaxTrackLength = 9; trails.MaskPoints = 1; trails.KeepDeadTrails = 0
    dt_ = Show(trails, view); dt_.SetRepresentationType("Surface"); dt_.LineWidth = 2.2; dt_.Opacity = 0.45; ColorBy(dt_, ("POINTS", "speed"))
    if UI: label = Text(Text="t = %.1f" % times[fi]); dl = Show(label, view); dl.FontSize = 30; dl.WindowLocation = "Upper Left Corner"; dl.Color = [0.85, 0.85, 0.95]
    a = 2 * math.pi * fi / n * 0.6; view.CameraPosition = [dist * math.cos(a), dist * math.sin(a), 0.45 * dist]
else:
    lutg = GetColorTransferFunction("galaxy_id"); lutg.ApplyPreset("Cool to Warm", True)
    dh = points(halo, 3, 0.16); ColorBy(dh, ("POINTS", "galaxy_id"))
    db = points(baryons, psize); ColorBy(db, ("POINTS", "galaxy_id")); db.SetScalarBarVisibility(view, UI)
    if UI:
      bar = GetScalarBar(lutg, view); bar.Title = "galaxy"; bar.ComponentTitle = ""; bar.TitleFontSize = 20; bar.LabelFontSize = 18; bar.RangeLabelFormat = "%-#.0f"
    if UI: label = Text(Text="t = %.1f" % times[fi]); dl = Show(label, view); dl.FontSize = 30; dl.WindowLocation = "Upper Left Corner"; dl.Color = [0.85, 0.85, 0.95]
    view.CameraPosition = [0, -dist * 1.1, 0.5 * dist]
scene.AnimationTime = times[fi]; Render(view)   # time first: ParaView resets the camera on the first render
view.CameraFocalPoint = [float(os.environ.get("KB_FX", 0)), float(os.environ.get("KB_FY", 0)), 0]; view.CameraViewUp = [0, 0, 1]
if mode == "presentation": view.CameraPosition = [dist * math.cos(2 * math.pi * fi / n * 0.6), dist * math.sin(2 * math.pi * fi / n * 0.6), 0.45 * dist]
else: view.CameraPosition = [0, -dist * 1.1, 0.5 * dist]
Render(view)
SaveScreenshot(out, view, ImageResolution=RES); print("wrote", out)
