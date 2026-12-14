#!/usr/bin/env bash
# Reproduce figures/diagrams/explanation/diagrams_explained.pdf from scratch, in the order it was made.
# Usage (from anywhere):  bash "figures/diagrams/explanation/steps.sh"     or     make explanation
# Needs: docker (compose), network for the throwaway PNG-render container, pdflatex on the host.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"        # .../figures/diagrams/explanation
PROJ="$(cd "$HERE/../../.." && pwd)"                          # .../vibe-(de)coding  (quote it: parentheses)
cd "$PROJ"
RUN="docker compose run --rm -T dev"                          # project image: python 3.12 + pinned stim, sinter, ...

echo "== 0. build the project image"
docker compose build -q

echo "== 1. export the merge circuits (d=3,5; Z and X basis; p=0.001) -> circuits/*.stim, figures/m3_layout.png"
$RUN python scripts/m3_surgery.py

echo "== 2. stim diagrams of those circuits -> figures/diagrams/*.svg, *.html"
#    timeline-svg (d=3), detslice-with-ops-svg for one round per phase (d=3, 8 ticks each),
#    matchgraph-3d-html and interactive-html (Crumble) for all four circuits
$RUN python scripts/m3_diagrams.py

echo "== 3. LaTeX tables parsed from the .stim files -> generated_*.tex"
#    qubit roles + check supports, layer-by-layer schedule, CX pairs, observables, match-graph counts
$RUN python scripts/diagram_explanation.py

echo "== 4. audit every claim against code, circuits and diagram files; extract code snippets -> generated_audit.tex, snip_*.tex"
#    This automates the ad-hoc inspections done while writing:
#      - SVG text labels (DETECTOR 'Dn = rec[..]' record counts, X/Z subscripts of RX/MX/ERR, 'Tick n' panel labels)
#      - Crumble HTML: embedded circuit (hidden textarea) and its import rules (noise dropped, TICK = layer,
#        DETECTOR/OBSERVABLE_INCLUDE attached to the measurement layer)
#      - 3D match graph: base64 glTF decoded; node/line colours matched against the detector error model
#      - stim's own rotated_memory_z: CNOT offsets and Z_L orientation (found the x<->y transposition)
#    Exits non-zero (and stops this script) if any check fails.
$RUN python scripts/audit_explanation.py

echo "== 4b. literature comparison inputs (Crumble MZZ reference circuit, time-like failures, Lambda) -> generated_literature.tex"
$RUN python scripts/compare_references.py > /dev/null

echo "== 5. render SVGs to PNG for the PDF -> img/*.png (cairosvg is not in the project image: throwaway container)"
mkdir -p "$HERE/img"
docker run --rm -v "$PROJ":/w python:3.12-slim sh -c \
  "apt-get update -qq >/dev/null && apt-get install -y -qq libcairo2 >/dev/null \
   && pip install -q --root-user-action=ignore cairosvg pillow \
   && python /w/scripts/render_diagram_pngs.py /w/figures/diagrams /w/figures/diagrams/explanation/img"

echo "== 6. compile (twice: table of contents and cross-references)"
cd "$HERE"
pdflatex -interaction=nonstopmode -halt-on-error diagrams_explained.tex >/dev/null
pdflatex -interaction=nonstopmode -halt-on-error diagrams_explained.tex | tail -1
grep -E "^!|undefined" diagrams_explained.log || echo "no LaTeX errors or undefined references"

echo "== 7. remove compile byproducts (also gitignored)"
rm -f diagrams_explained.{aux,log,out,toc}
