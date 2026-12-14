"""M3: export ZZ-merge circuits (d=3,5) and draw the seam layout."""
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

from qecdec.surgery import region_stabilizers, zz_merge_experiment

ROOT = pathlib.Path(__file__).resolve().parents[1]
P = 0.001


def draw(ax, stabs, title, d, highlight=()):
    for s in stabs:
        pts = sorted(s.support)
        if len(pts) == 4:
            poly = [(s.x, s.y), (s.x + 1, s.y), (s.x + 1, s.y + 1), (s.x, s.y + 1)]
        else:
            (a, b) = pts
            cx, cy = s.x + 0.5, s.y + 0.5
            poly = [a, b, (cx + (cx - (a[0] + b[0]) / 2), cy + (cy - (a[1] + b[1]) / 2))]
        col = "#4C72B0" if s.basis == "Z" else "#DD8452"
        ax.add_patch(Polygon(poly, closed=True, fc=col, ec="k", lw=0.5,
                             alpha=1.0 if (s.x, s.y) in highlight else 0.35))
    ax.set_xlim(-1, 2 * d + 1); ax.set_ylim(-1, d); ax.set_aspect("equal"); ax.axis("off")
    ax.axvline(d, ls=":", c="gray")
    ax.set_title(title, fontsize=9)


def main():
    (ROOT / "circuits").mkdir(exist_ok=True)
    for d in (3, 5):
        for basis in ("Z", "X"):
            c, info = zz_merge_experiment(d, P, basis=basis)
            (ROOT / "circuits" / f"zz_merge_d{d}_{basis}_p{P}.stim").write_text(str(c))
            dem = c.detector_error_model(decompose_errors=True)
            print(f"d={d} basis={basis}: qubits={c.num_qubits} detectors={dem.num_detectors} "
                  f"obs={info.observables} rounds={info.rounds} graphlike_distance={len(c.shortest_graphlike_error())}")
    d = 5
    sep = region_stabilizers(0, d - 1, 0, d - 1) + region_stabilizers(d + 1, 2 * d, 0, d - 1)
    sm = region_stabilizers(0, 2 * d, 0, d - 1)
    sep_by = {(s.x, s.y): s for s in sep}
    new_z = {(s.x, s.y) for s in sm if (s.x, s.y) not in sep_by}
    changed = {(s.x, s.y) for s in sm if (s.x, s.y) in sep_by and s.support != sep_by[(s.x, s.y)].support}
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.2))
    draw(axs[0], sep, "separate patches A | seam | B (2-body X boundary checks highlighted)", d, changed)
    draw(axs[1], sm, "merged: new Z (blue, product = Z_A Z_B) and extended X (orange) highlighted", d, new_z | changed)
    fig.tight_layout()
    fig.savefig(ROOT / "figures" / "m3_layout.png", dpi=150)


if __name__ == "__main__":
    main()
