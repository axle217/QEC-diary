"""M4: decode the ZZ merge: full-graph PyMatching vs sliding window (w, c) vs own union-find."""
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sinter

from qecdec.bench import ler, write_stats
from qecdec.surgery import zz_merge_experiment
from qecdec.unionfind import UnionFindDecoder
from qecdec.window import SlidingWindowDecoder

ROOT = pathlib.Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
WS = [2, 3, 4, 5, 6, 8, 10]
P = 0.005


def wname(w):
    return f"win_w{w}_c{max(1, w // 2)}"


def main():
    windec = {wname(w): SlidingWindowDecoder(w, max(1, w // 2)) for w in WS}
    tasks = []
    for d in (3, 5):
        for basis in ("Z", "X"):
            c, _ = zz_merge_experiment(d, P, basis=basis)
            tasks.append(sinter.Task(circuit=c, json_metadata={"d": d, "b": basis, "p": P}))
    st = sinter.collect(num_workers=16, tasks=tasks, decoders=["pymatching", *windec],
                        custom_decoders=windec, max_shots=1_000_000, max_errors=1000,
                        count_observable_error_combos=True,
                        save_resume_filepath=str(ROOT / "logs" / "m4_window_resume.csv"))
    write_stats(FIG / "m4_window_stats.csv", st)

    # merge LER vs p: full matching, window (2d, d), union-find
    tasks2, dec2 = [], {"uf": UnionFindDecoder()}
    for d in (3, 5):
        dec2[f"win_2d_d{d}"] = SlidingWindowDecoder(2 * d, d)
        for p in (0.003, 0.005, 0.007):
            c, _ = zz_merge_experiment(d, p, basis="Z")
            tasks2.append(sinter.Task(circuit=c, json_metadata={"d": d, "b": "Z", "p": p}))
    st2 = sinter.collect(num_workers=16, tasks=tasks2, decoders=["pymatching", "uf", "win_2d_d3", "win_2d_d5"],
                         custom_decoders=dec2, max_shots=300_000, max_errors=300,
                         save_resume_filepath=str(ROOT / "logs" / "m4_merge_resume.csv"))
    st2 = [s for s in st2 if not s.decoder.startswith("win_2d") or s.decoder == f"win_2d_d{s.json_metadata['d']}"]
    write_stats(FIG / "m4_merge_stats.csv", st2)

    fig, axs = plt.subplots(1, 2, figsize=(11, 4.3))
    by = {(s.decoder, s.json_metadata["d"], s.json_metadata["b"]): s for s in st}
    for d in (3, 5):
        for basis, mk in (("Z", "o"), ("X", "s")):
            f, _, _ = ler(by[("pymatching", d, basis)])
            ys, lo, hi = [], [], []
            for w in WS:
                b, l, h = ler(by[(wname(w), d, basis)])
                ys.append(b / f); lo.append((b - l) / f); hi.append((h - b) / f)
                print(f"d={d} {basis} {wname(w)}: LER={b:.4g} ratio_to_full={b / f:.3f}")
            print(f"d={d} {basis} full: LER={f:.4g}")
            axs[0].errorbar(WS, ys, yerr=[lo, hi], marker=mk, capsize=2, label=f"d={d}, {basis}-basis merge")
    axs[0].axhline(1, c="k", lw=0.8)
    axs[0].set_xlabel("window size w [rounds] (commit c = w//2)")
    axs[0].set_ylabel("LER(window) / LER(full graph)")
    axs[0].set_yscale("log"); axs[0].grid(which="both", alpha=0.3); axs[0].legend(fontsize=8)
    axs[0].set_title(f"Sliding-window accuracy loss, ZZ merge, p={P}")
    sinter.plot_error_rate(ax=axs[1], stats=st2, x_func=lambda s: s.json_metadata["p"],
                           group_func=lambda s: f"{s.decoder.replace('_d3', '').replace('_d5', '')} d={s.json_metadata['d']}",
                           highlight_max_likelihood_factor=1000)
    axs[1].loglog(); axs[1].grid(which="both", alpha=0.3); axs[1].legend(fontsize=7)
    axs[1].set_xlabel("p"); axs[1].set_ylabel("P(any of ZZ, Z_A, Z_B wrong) per experiment")
    axs[1].set_title("ZZ merge (3d rounds total): full vs window(2d,d) vs UF")
    fig.tight_layout()
    fig.savefig(FIG / "m4_window.png", dpi=150)
    for s in sorted(st2, key=lambda s: (s.json_metadata["d"], s.json_metadata["p"], s.decoder)):
        print(f"merge d={s.json_metadata['d']} p={s.json_metadata['p']} {s.decoder}: {s.errors}/{s.shots}")
    # per-observable breakdown (Z-basis, d=5, full matching)
    s = by[("pymatching", 5, "Z")]
    print("d=5 Z full, observable error combos:", dict(s.custom_counts))


if __name__ == "__main__":
    main()
