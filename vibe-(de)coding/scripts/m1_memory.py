"""M1: threshold sweep d=3,5,7 with PyMatching via sinter. Writes figures/m1_*."""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sinter

from qecdec.memory import estimate_crossing, ler_table, memory_tasks

ROOT = pathlib.Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
DS = [3, 5, 7]
PS = [0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.010, 0.012, 0.015]


def main(max_shots=2_000_000, max_errors=1000):
    FIG.mkdir(exist_ok=True)
    stats = sinter.collect(
        num_workers=16,
        tasks=memory_tasks(DS, PS),
        decoders=["pymatching"],
        max_shots=max_shots,
        max_errors=max_errors,
        save_resume_filepath=str(ROOT / "logs" / "m1_resume.csv"),
    )
    with open(FIG / "m1_stats.csv", "w") as f:
        print(sinter.CSV_HEADER, file=f)
        for s in stats:
            print(s.to_csv_line(), file=f)
    fig, ax = plt.subplots(figsize=(6, 4.5))
    sinter.plot_error_rate(
        ax=ax, stats=stats, x_func=lambda s: s.json_metadata["p"],
        group_func=lambda s: f"d={s.json_metadata['d']}",
        highlight_max_likelihood_factor=1000,
    )
    ax.loglog()
    ax.set_xlabel("physical error rate p (circuit-level depolarizing)")
    ax.set_ylabel("logical error rate per shot (d rounds)")
    ax.set_title("Rotated surface code memory-Z, PyMatching")
    ax.grid(which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(FIG / "m1_threshold.png", dpi=150)
    t = ler_table(stats)
    for a, b in [(3, 5), (5, 7), (3, 7)]:
        print(f"crossing d={a},{b}: p* = {estimate_crossing(t, a, b)}")


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))
