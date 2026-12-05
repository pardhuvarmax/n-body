# visualization/
`render.py` – ParaView (`pvbatch`) script, tested with ParaView 6.2.1, offscreen, 3840×2160.

    pvbatch visualization/render.py presentation [series.pvd] [outdir] [first:last:step]
    pvbatch visualization/render.py scientific

* `scientific`: fixed camera, axes, colour bar; baryons coloured by galaxy, faint halo.
* `presentation`: orbiting camera, speed colouring, trails (`TemporalParticlesToPathlines`, from saved positions), time label.
Encode: `ffmpeg -framerate 30 -i output/render_presentation/frame_%05d.png -c:v libx264 -crf 16 -pix_fmt yuv420p out.mp4`
(VLC needs `vlc-plugin-ffmpeg` for H.264 on Arch).
* `render_paper.py` – single-frame ParaView renders for the paper (closer camera, larger points, 2560x1440): `pvbatch visualization/render_paper.py <scientific|presentation> <frame> <out.png> [camera distance] [point size]`; used for the paper's snapshot grid (`scripts/render_paper_grid.sh` renders the 6 times x 2 views; `scripts/viz_figures.py` assembles `docs/paper/figures/paraview_grid.png`).
