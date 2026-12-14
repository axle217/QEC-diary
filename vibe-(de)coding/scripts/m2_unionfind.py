"""M2: own union-find vs PyMatching on memory circuits: LER sweep + decode time."""
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sinter

from qecdec.bench import time_decoder, write_stats
from qecdec.memory import memory_circuit, memory_tasks
from qecdec.unionfind import UnionFindDecoder

ROOT = pathlib.Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
DS = [3, 5, 7]
PS = [0.003, 0.005, 0.007, 0.009, 0.012]


def main():
    stats = sinter.collect(
        num_workers=16, tasks=memory_tasks(DS, PS), decoders=["pymatching", "uf"],
        custom_decoders={"uf": UnionFindDecoder()},
        max_shots=300_000, max_errors=300,
        save_resume_filepath=str(ROOT / "logs" / "m2_resume.csv"),
    )
    write_stats(FIG / "m2_stats.csv", stats)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.5))
    sinter.plot_error_rate(
        ax=axs[0], stats=stats, x_func=lambda s: s.json_metadata["p"],
        group_func=lambda s: f"{s.decoder} d={s.json_metadata['d']}",
        highlight_max_likelihood_factor=1000,
    )
    axs[0].loglog(); axs[0].grid(which="both", alpha=0.3); axs[0].legend(fontsize=7)
    axs[0].set_xlabel("p"); axs[0].set_ylabel("logical error rate per shot (d rounds)")
    axs[0].set_title("Union-find vs PyMatching (memory-Z)")

    rows = []
    for name, dec in [("pymatching", sinter.BUILT_IN_DECODERS["pymatching"]), ("uf", UnionFindDecoder())]:
        for p in [0.003, 0.007]:
            ts = []
            for d in DS:
                dem = memory_circuit(d, p).detector_error_model(decompose_errors=True)
                t = time_decoder(dec, dem, 2000 if name == "uf" else 20000)
                ts.append(t * 1e6)
                rows.append((name, d, p, t * 1e6))
            axs[1].plot(DS, ts, "o-", label=f"{name} p={p}")
    axs[1].set_yscale("log"); axs[1].set_xlabel("d"); axs[1].set_ylabel("decode time per shot [us], 1 thread")
    axs[1].set_title("Decode time (d rounds)"); axs[1].grid(alpha=0.3); axs[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "m2_uf_vs_pm.png", dpi=150)
    with open(FIG / "m2_timing.csv", "w") as f:
        print("decoder,d,p,us_per_shot", file=f)
        for r in rows:
            print(f"{r[0]},{r[1]},{r[2]},{r[3]:.2f}", file=f)
    by = {(s.decoder, s.json_metadata["d"], s.json_metadata["p"]): s for s in stats}
    for d in DS:
        for p in PS:
            u, m = by[("uf", d, p)], by[("pymatching", d, p)]
            print(f"d={d} p={p}: UF/PM LER ratio = {(u.errors/u.shots)/(m.errors/m.shots):.2f}")
    for r in rows:
        print(f"timing {r[0]} d={r[1]} p={r[2]}: {r[3]:.1f} us/shot")


if __name__ == "__main__":
    main()
