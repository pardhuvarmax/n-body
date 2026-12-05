#!/usr/bin/env bash
# Rebuild the 900x1200 cover image (black background, ParaView render, wordmark) with ImageMagick from the ParaView source frame.
# Source frame: pvbatch visualization/render_paper.py presentation 150 docs/images/cover/cover_source_presentation_t37.5.png 15 8   (KB_RES=1600x1000)
set -euo pipefail; cd "$(dirname "$0")/.."
C=docs/images/cover
magick $C/cover_source_presentation_t37.5.png -gravity center -crop 1500x940+0+0 +repage -resize 840x -alpha off /tmp/cover_img.png
magick -size 900x1200 xc:black /tmp/cover_img.png -gravity center -geometry +0-150 -composite \
  -font DejaVu-Sans-Bold -fill white -pointsize 92 -gravity center -annotate +0+190 "n-body" \
  -font DejaVu-Sans -fill "#b8b8c8" -pointsize 30 -annotate +0+265 "Direct and Barnes-Hut solvers" \
  -pointsize 24 -fill "#8a8a9a" -annotate +0+310 "Accuracy and parallel scaling" $C/cover_900x1200.png
magick $C/cover_900x1200.png -quality 82 $C/cover_900x1200.webp
