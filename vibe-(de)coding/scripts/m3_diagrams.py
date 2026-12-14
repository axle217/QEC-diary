"""Render stim diagrams of the exported ZZ-merge circuits into figures/diagrams/."""
import pathlib

import stim

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "diagrams"
TICKS_PER_ROUND = 8  # see surgery.Builder.syndrome_round


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for path in sorted((ROOT / "circuits").glob("*.stim")):
        c = stim.Circuit(path.read_text())
        stem = path.stem
        d = int(stem.split("_d")[1][0])
        r = d  # rounds per phase
        # space-time decoding graph (3D, interactive) and full interactive circuit (Crumble)
        (OUT / f"{stem}_matchgraph3d.html").write_text(str(c.diagram("matchgraph-3d-html")))
        (OUT / f"{stem}_crumble.html").write_text(str(c.diagram("interactive-html")))
        if d != 3:
            continue
        # gate timeline (whole circuit, d=3 only: d=5 is too wide to read)
        (OUT / f"{stem}_timeline.svg").write_text(str(c.diagram("timeline-svg")))
        # one syndrome round of each phase, with detecting regions, at the tick just before measurement
        for phase, k in (("1-separate", r - 1), ("2-merge-first", r), ("2-merge-last", 2 * r - 1), ("3-split-first", 2 * r)):
            t0 = TICKS_PER_ROUND * k + 1
            svg = c.diagram("detslice-with-ops-svg", tick=range(t0, t0 + TICKS_PER_ROUND))
            (OUT / f"{stem}_round_{phase}.svg").write_text(str(svg))
    for f in sorted(OUT.iterdir()):
        print(f"{f.name}  {f.stat().st_size // 1024} KB")


if __name__ == "__main__":
    main()
