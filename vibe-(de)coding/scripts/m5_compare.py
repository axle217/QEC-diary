"""M5: decoder comparison (MWPM, correlated MWPM, BP+OSD, own UF; + window on the merge)."""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sinter

from qecdec.bench import ler, time_decoder, write_stats
from qecdec.bposd import BpOsdSinterDecoder
from qecdec.memory import memory_circuit
from qecdec.surgery import zz_merge_experiment
from qecdec.unionfind import UnionFindDecoder
from qecdec.window import SlidingWindowDecoder

ROOT = pathlib.Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
DEC = {
    "pymatching": sinter.BUILT_IN_DECODERS["pymatching"],
    "pymatching-correlated": sinter.BUILT_IN_DECODERS["pymatching-correlated"],
    "uf (own)": UnionFindDecoder(),
    "bp+osd": BpOsdSinterDecoder(),
}
CAPS = {"pymatching": (2_000_000, 1000), "pymatching-correlated": (2_000_000, 1000),
        "uf (own)": (200_000, 300), "bp+osd": (30_000, 200), "window(2d,d)": (2_000_000, 1000)}
COLORS = {"pymatching": "C0", "pymatching-correlated": "C1", "uf (own)": "C2", "bp+osd": "C3", "window(2d,d)": "C4"}


def circuits():
    for d in (3, 5):
        for p in (0.003, 0.005, 0.007):
            yield "memory", d, p, memory_circuit(d, p)
        for p in (0.003, 0.005):
            yield "zz-merge", d, p, zz_merge_experiment(d, p, basis="Z")[0]


def main():
    resume = ROOT / "logs" / "m5_resume.csv"
    if "--plot-only" not in sys.argv:
        for name in [*DEC, "window(2d,d)"]:
            for kind, d, p, c in circuits():
                if name == "window(2d,d)":
                    if kind != "zz-merge":
                        continue
                    dec = SlidingWindowDecoder(2 * d, d)
                else:
                    dec = DEC[name]
                shots, errs = CAPS[name]
                sinter.collect(  # all collect calls share one resume file; stats are read back below
                    num_workers=16, tasks=[sinter.Task(circuit=c, json_metadata={"kind": kind, "d": d, "p": p})],
                    decoders=[name], custom_decoders={name: dec}, max_shots=shots, max_errors=errs,
                    save_resume_filepath=str(resume))
        with open(FIG / "m5_timing.csv", "w") as f:
            print("decoder,kind,d,p,us_per_shot", file=f)
            for kind, d, p, c in circuits():
                if p != 0.005:
                    continue
                dem = c.detector_error_model(decompose_errors=True)
                for name, dec in [*DEC.items(), ("window(2d,d)", SlidingWindowDecoder(2 * d, d))]:
                    if name == "window(2d,d)" and kind != "zz-merge":
                        continue
                    n = {"pymatching": 20000, "pymatching-correlated": 20000, "window(2d,d)": 20000}.get(name, 1000)
                    print(f"{name},{kind},{d},{p},{time_decoder(dec, dem, n) * 1e6:.1f}", file=f)
    stats = sinter.read_stats_from_csv_files(str(resume))  # merges rows of the same task+decoder
    write_stats(FIG / "m5_stats.csv", stats)
    timing = {}
    for line in (FIG / "m5_timing.csv").read_text().splitlines()[1:]:
        name, kind, d, p, t = line.rsplit(",", 4)
        timing[(name, kind, int(d))] = float(t)

    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))
    for ax, kind in zip(axs[:2], ("memory", "zz-merge")):
        for name in COLORS:
            for d, ls in ((3, "--"), (5, "-")):
                ss = sorted((s for s in stats if s.decoder == name and s.json_metadata["kind"] == kind
                             and s.json_metadata["d"] == d), key=lambda s: s.json_metadata["p"])
                if not ss:
                    continue
                xs = [s.json_metadata["p"] for s in ss]
                b = np.array([ler(s) for s in ss])
                ax.errorbar(xs, b[:, 0], yerr=[b[:, 0] - b[:, 1], b[:, 2] - b[:, 0]], ls=ls, marker="o",
                            ms=3, capsize=2, color=COLORS[name], label=f"{name} d={d}")
        ax.loglog(); ax.grid(which="both", alpha=0.3); ax.legend(fontsize=6.5)
        ax.set_xlabel("p"); ax.set_ylabel("logical error rate per experiment")
        ax.set_title({"memory": "Memory-Z (d rounds)", "zz-merge": "ZZ merge (3d rounds, any observable wrong)"}[kind] + "\n(dashed: d=3, solid: d=5)", fontsize=10)
    labels = [f"{k} d={d}" for k in ("memory", "zz-merge") for d in (3, 5)]
    names = list(COLORS)
    wbar = 0.8 / len(names)
    for i, name in enumerate(names):
        ys = [timing.get((name, lab.split(" d=")[0], int(lab.split("d=")[1])), np.nan) for lab in labels]
        axs[2].bar(np.arange(len(labels)) + i * wbar, ys, wbar, color=COLORS[name], label=name)
    axs[2].set_xticks(np.arange(len(labels)) + 0.4 - wbar / 2, labels, fontsize=8)
    axs[2].set_yscale("log"); axs[2].set_ylabel("decode time per shot [us], 1 thread, p=0.005")
    axs[2].legend(fontsize=7); axs[2].grid(axis="y", which="both", alpha=0.3)
    axs[2].set_title("Decode time")
    fig.tight_layout()
    fig.savefig(FIG / "m5_compare.png", dpi=150)

    lines = ["| circuit | d | p | decoder | LER (1000x likelihood interval) | errors/shots | us/shot (p=0.005) |",
             "|---|---|---|---|---|---|---|"]
    for s in sorted(stats, key=lambda s: (s.json_metadata["kind"], s.json_metadata["d"], s.json_metadata["p"], s.decoder)):
        m = s.json_metadata
        b, lo, hi = ler(s)
        t = timing.get((s.decoder, m["kind"], m["d"])) if m["p"] == 0.005 else None
        lines.append(f"| {m['kind']} | {m['d']} | {m['p']} | {s.decoder} | {b:.3g} [{lo:.3g}, {hi:.3g}] | "
                     f"{s.errors}/{s.shots} | {'' if t is None else f'{t:.1f}'} |")
    (FIG / "m5_summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
