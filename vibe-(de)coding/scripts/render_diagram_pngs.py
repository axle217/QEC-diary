"""Render the d=3 Z-basis stim SVGs to PNGs for the explanation PDF.

Needs cairosvg + libcairo (not in the project image); `make explanation` runs it in a throwaway
python:3.12-slim container. Usage: python render_diagram_pngs.py <diagrams_dir> <out_dir>
"""
import sys

import cairosvg
from PIL import Image

src, out = sys.argv[1], sys.argv[2]
stem = f"{src}/zz_merge_d3_Z_p0.001"
for ph in ["1-separate", "2-merge-first", "2-merge-last", "3-split-first"]:
    cairosvg.svg2png(url=f"{stem}_round_{ph}.svg", write_to=f"{out}/round_{ph}.png", output_width=2400)
cairosvg.svg2png(url=f"{stem}_timeline.svg", write_to="/tmp/tl.png", output_width=14000)
im = Image.open("/tmp/tl.png")
im.crop((0, 0, 2300, im.size[1])).save(f"{out}/timeline_start.png")
im.crop((5100, 0, 7400, im.size[1])).save(f"{out}/timeline_merge_start.png")  # around layer 32
