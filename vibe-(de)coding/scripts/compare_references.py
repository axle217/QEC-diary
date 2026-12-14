"""Quantitative inputs for the 'Comparison with the literature' chapter.

1. Extract Crumble's built-in example "Surface Code / Standard / Surgery (MZZ) / 7x3x5" (written by stim's
   author, shipped inside every Crumble page) from figures/diagrams/*_crumble.html, convert it to a stim
   circuit, and compare its structure with our zz_merge_experiment(d=3).
2. Time-like vs space-like failures of our merge vs d (from figures/m4_window_stats.csv, full-graph MWPM).
3. Distance-suppression factors Lambda = LER(d) / LER(d+2) with and without correlated matching
   (from figures/m5_stats.csv) for comparison with Fowler (2013).
Writes figures/diagrams/explanation/generated_literature.tex.
"""
import collections
import json
import pathlib
import re

import numpy as np
import sinter
import stim

from qecdec.surgery import zz_merge_experiment

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "diagrams" / "explanation" / "generated_literature.tex"


def crumble_example():
    h = (ROOT / "figures" / "diagrams" / "zz_merge_d3_Z_p0.001_crumble.html").read_text()
    i = h.index("Surgery (MZZ)")
    url = re.search(r"#circuit=([^\"\s]+)", h[i:]).group(1)
    lines = []
    for tok in url.split(";"):
        if tok.startswith(("MARKX", "MARKZ", "MARKY", "POLYGON")):
            continue  # Crumble-only Pauli marks and drawing polygons
        m = re.match(r"Q\(([^)]*)\)(\d+)$", tok)
        if m:
            lines.append(f"QUBIT_COORDS({m.group(1)}) {m.group(2)}")
            continue
        if not tok:
            continue
        m = re.match(r"([A-Z]+(?:_[A-Z]+)*)(\([^)]*\))?_?(.*)$", tok)
        name, args, rest = m.group(1), m.group(2) or "", m.group(3)
        name = {"DT": "DETECTOR", "OI": "OBSERVABLE_INCLUDE"}.get(name, name)
        lines.append(f"{name}{args} {rest.replace('_', ' ')}".strip())
    return stim.Circuit("\n".join(lines))


def structure(c):
    """Per-round summary: which qubits are reset/measured in which basis, detectors, observables."""
    rounds, cur = [], collections.defaultdict(list)
    for op in c.flattened():
        if op.name in ("R", "RX", "M", "MX"):
            cur[op.name] += [t.value for t in op.targets_copy()]
        if op.name == "DETECTOR":
            cur["DET"].append(1)
        if op.name == "OBSERVABLE_INCLUDE":
            cur["OBS"].append(1)
    return c


def summarize(c):
    co = c.get_final_qubit_coordinates()
    meas_rounds = 0
    first_r = {}
    ops = []
    for op in c.flattened():
        if op.name in ("R", "RX", "M", "MX", "MR"):
            for t in op.targets_copy():
                first_r.setdefault(t.value, (op.name, len(ops)))
        ops.append(op)
    n_m_layers = sum(1 for op in ops if op.name in ("M", "MX") and len(op.targets_copy()) >= 4)
    det, obs = c.compile_detector_sampler().sample(500, separate_observables=True)
    m = c.compile_sampler(seed=3).sample(500)
    d2, o2 = c.compile_m2d_converter(skip_reference_sample=True).convert(measurements=m, separate_observables=True)
    return dict(qubits=c.num_qubits, detectors=c.num_detectors, observables=c.num_observables,
                deterministic=not d2.any(), obs_values=o2[0].astype(int).tolist(), obs_constant=bool((o2 == o2[0]).all()),
                ticks=c.num_ticks)


def seam_and_ancilla_bases(c, seam_qubits):
    names = collections.defaultdict(set)
    for op in c.flattened():
        if op.name in ("R", "RX", "M", "MX"):
            for t in op.targets_copy():
                if t.value in seam_qubits:
                    names[op.name].add(t.value)
    return {k: sorted(v) for k, v in names.items()}


def merge_rounds(c, new_anc):
    n = 0
    for op in c.flattened():
        if op.name in ("M", "MX") and any(t.value in new_anc for t in op.targets_copy()):
            n += 1
    return n


def main():
    rows = []
    ex = crumble_example()
    ours, info = zz_merge_experiment(3, 0.0, basis="Z")
    # Crumble example: seam = data qubits that appear only from the merge on (reset in X mid-circuit)
    co = ex.get_final_qubit_coordinates()
    first_reset = {}
    k = 0
    for op in ex.flattened():
        if op.name == "TICK":
            k += 1
        if op.name in ("R", "RX"):
            for t in op.targets_copy():
                first_reset.setdefault(t.value, (op.name, k))
    late = sorted(q for q, (n, t) in first_reset.items() if t > 2)
    # seam data vs new ancillas: new ancillas are measured with M; seam with MX at the split only
    meas_count = collections.Counter()
    for op in ex.flattened():
        if op.name in ("M", "MX"):
            for t in op.targets_copy():
                meas_count[(t.value, op.name)] += 1
    seam_ex = sorted(q for q in late if meas_count[(q, "MX")] == 1 and meas_count[(q, "M")] == 0)
    newz_ex = sorted(q for q in late if meas_count[(q, "M")] >= 1)
    se, so = summarize(ex), summarize(ours)
    rows.append(("logical patch / merged size", "$3\\times3$ / $7\\times3$", "$3\\times3$ / $7\\times3$"))
    rows.append(("patch preparation", "R (all data, $|0\\rangle|0\\rangle$)", "R (all data, $|0\\rangle|0\\rangle$)"))
    rows.append(("seam data: prepared / split",
                 f"{'RX' if all(first_reset[q][0]=='RX' for q in seam_ex) else '?'} / MX ({len(seam_ex)} qubits)",
                 f"RX / MX (3 qubits)"))
    rows.append(("new seam Z checks", f"{len(newz_ex)}", f"{len(info.zz_meas)}"))
    rows.append(("merged rounds", f"{merge_rounds(ex, set(newz_ex))}", f"{merge_rounds(ours, set(range(37, 41)))}"))
    rows.append(("rounds before / after merge", "1 / 1", "3 / 3"))
    rows.append(("X-check ancillas", "RX ... MX (no H)", "R, H ... H, M"))
    rows.append(("observables", "ZZ (first merged round), $Z_A$, $Z_B$", "ZZ (first merged round), $Z_A$, $Z_B$"))
    rows.append(("ZZ observable records", "4 new seam Z + 4 old Z checks", "4 new seam Z checks"))
    rows.append(("qubits / detectors", f"{se['qubits']} / {se['detectors']}", f"{so['qubits']} / {so['detectors']}"))
    rows.append(("noiseless: detectors deterministic", str(se["deterministic"]), str(so["deterministic"])))
    rows.append(("noiseless observable values", f"{se['obs_values']} (constant: {se['obs_constant']})",
                 f"{so['obs_values']} (constant: {so['obs_constant']})"))
    # add our noise model to the example (uniform p after every gate / reset / before measurement) and get its distance
    noisy = stim.Circuit()
    for op in ex.flattened():
        if op.name in ("M", "MX"):
            noisy.append(op.name, op.targets_copy(), 0.001)
            continue
        noisy.append(op)
        if op.name == "CX":
            noisy.append("DEPOLARIZE2", op.targets_copy(), 0.001)
        elif op.name in ("H",):
            noisy.append("DEPOLARIZE1", op.targets_copy(), 0.001)
        elif op.name == "R":
            noisy.append("X_ERROR", op.targets_copy(), 0.001)
        elif op.name == "RX":
            noisy.append("Z_ERROR", op.targets_copy(), 0.001)
    dist_ex = len(noisy.shortest_graphlike_error())
    rows.append(("graphlike circuit distance (gate+SPAM noise)", str(dist_ex), "3"))

    lines = [r"\begin{tabular}{p{0.3\linewidth}p{0.3\linewidth}p{0.3\linewidth}}", r"\toprule & Crumble example \emph{Surgery (MZZ) 7x3x5} & ours (\texttt{zz\_merge\_experiment}, $d=3$) \\ \midrule"]
    lines += [f"{a} & {b} & {c} \\\\" for a, b, c in rows]
    lines.append(r"\bottomrule\end{tabular}")
    tab_crumble = "\n".join(lines)

    # 2. time-like vs space-like failures from the m4 stats (full-graph PyMatching, p = 0.5%)
    st = sinter.read_stats_from_csv_files(str(ROOT / "figures" / "m4_window_stats.csv"))
    t_rows = []
    for d in (3, 5):
        s = next(x for x in st if x.decoder == "pymatching" and x.json_metadata["d"] == d and x.json_metadata["b"] == "Z")
        cc = s.custom_counts
        zz_only = cc.get("obs_mistake_mask=E__", 0)
        before = cc.get("obs_mistake_mask=EE_", 0) + cc.get("obs_mistake_mask=E_E", 0)
        after = cc.get("obs_mistake_mask=_E_", 0) + cc.get("obs_mistake_mask=__E", 0)
        t_rows.append((d, s.shots, zz_only, before, after))
    lines = [r"\begin{tabular}{rrrrr}\toprule $d$ & shots & time-like (\texttt{ZZ} only) & before merge (\texttt{ZZ}+$Z_{A/B}$) & after split ($Z_{A/B}$ only) \\ \midrule"]
    for d, n, a, b, c in t_rows:
        f = lambda k: f"{k} ({100 * k / n:.2f}\\%)"
        lines.append(f"{d} & {n} & {f(a)} & {f(b)} & {f(c)} \\\\")
    sup = [t_rows[0][i] / t_rows[0][1] / (t_rows[1][i] / t_rows[1][1]) for i in (2, 3, 4)]
    lines.append(r"\midrule")
    lines.append(f"\\multicolumn{{2}}{{r}}{{suppression $d{{=}}3\\to5$}} & {sup[0]:.2f}$\\times$ & {sup[1]:.2f}$\\times$ & {sup[2]:.2f}$\\times$ \\\\")
    lines.append(r"\bottomrule\end{tabular}")
    tab_time = "\n".join(lines)

    # 3. Lambda with/without correlations (memory, m5)
    st5 = sinter.read_stats_from_csv_files(str(ROOT / "figures" / "m5_stats.csv"))
    by = {(s.decoder, s.json_metadata["kind"], s.json_metadata["d"], s.json_metadata["p"]): s for s in st5}
    lines = [r"\begin{tabular}{lrrrr}\toprule $p$ & $\Lambda_{3\to5}$ MWPM & $\Lambda_{3\to5}$ correlated & ratio & BP+OSD \\ \midrule"]
    for p in (0.003, 0.005, 0.007):
        lam = {}
        for dec in ("pymatching", "pymatching-correlated", "bp+osd"):
            a, b = by[(dec, "memory", 3, p)], by[(dec, "memory", 5, p)]
            lam[dec] = (a.errors / a.shots) / (b.errors / b.shots)
        lines.append(f"{p:.3f} & {lam['pymatching']:.2f} & {lam['pymatching-correlated']:.2f} & "
                     f"{lam['pymatching-correlated'] / lam['pymatching']:.2f} & {lam['bp+osd']:.2f} \\\\")
    lines.append(r"\bottomrule\end{tabular}")
    tab_lambda = "\n".join(lines)

    OUT.write_text("% generated by scripts/compare_references.py\n"
                   "\\newcommand{\\TabCrumbleCompare}{" + tab_crumble + "}\n"
                   "\\newcommand{\\TabTimelike}{" + tab_time + "}\n"
                   "\\newcommand{\\TabLambda}{" + tab_lambda + "}\n")
    print(tab_crumble, tab_time, tab_lambda, sep="\n\n")


if __name__ == "__main__":
    main()
