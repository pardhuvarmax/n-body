# docs/images/
Images generated for the n-body study (all from the `configs/halo_n20000.cfg` production run, N = 20 000).

* `paraview/` – ParaView screenshots (offscreen `pvbatch`, `visualization/render_paper.py`), **without** ParaView's colour bar, axes widget or text overlay (set `KB_UI=1` to add them).
  * `grid_all_frames.png` – all 12 frames in one grid (6 times x 2 views), frames only, no captions.
  * `scientific_t<time>.png`, `presentation_t<time>.png` – 1600x720 frames at t = 22.5, 27.5, 32.5, 37.5, 45, 60 (the paper's snapshot grid, assembled by `scripts/viz_figures.py` into `docs/paper/figures/paraview_grid.png`; rendered by `scripts/render_paper_grid.sh`).
  * `large_scientific_t37.5.png`, `large_presentation_t37.5.png` – 2560x1440 renders at t = 37.5.
  * *scientific*: baryons coloured by galaxy of origin (blue: galaxy 1, red: galaxy 2), halo faint. *presentation*: baryons coloured by speed, trails from the saved particle history, halo faint.
* `cover/` – a 900x1200 black cover image (ParaView render plus wordmark): `cover_900x1200.png|webp`, source frame `cover_source_presentation_t37.5.png`; rebuilt by `scripts/make_cover.sh`.

The paper's other figures are in `docs/paper/figures/`; the 4K movies are in `output/`.
