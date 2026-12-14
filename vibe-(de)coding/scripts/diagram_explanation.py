"""Generate LaTeX tables for figures/diagrams/explanation/ directly from the exported .stim circuits.

Everything (qubit roles, check supports, layer-by-layer schedule, detector/observable records,
match-graph colour counts) is parsed from the circuit files, so the explanation cannot drift from them.
"""
import collections
import pathlib

import stim

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "diagrams" / "explanation"
NOISE = {"DEPOLARIZE1", "DEPOLARIZE2", "X_ERROR", "Z_ERROR"}


def parse(path):
    c = stim.Circuit(path.read_text())
    coords = {q: tuple(int(v) for v in xy) for q, xy in c.get_final_qubit_coordinates().items()}
    layers = collections.defaultdict(list)  # tick -> [(name, targets, args)]
    nmeas, meas_at = 0, {}  # absolute record index -> (tick, qubit)
    tick = 0
    for op in c.flattened():
        if op.name == "TICK":
            tick += 1
            continue
        if op.name == "QUBIT_COORDS":
            continue
        tg = op.targets_copy()
        if op.name in ("M", "MX"):
            for t in tg:
                meas_at[nmeas] = (tick, t.value)
                nmeas += 1
            layers[tick].append((op.name, [t.value for t in tg], op.gate_args_copy()))
        elif op.name in ("DETECTOR", "OBSERVABLE_INCLUDE"):
            recs = sorted(nmeas + t.value for t in tg)
            layers[tick].append((op.name, recs, op.gate_args_copy()))
        else:
            layers[tick].append((op.name, [t.value for t in tg], op.gate_args_copy()))
    return c, coords, layers, meas_at, tick


def role(q, coords, seam_x2):
    x, y = coords[q]
    if x % 2 == 0 and y % 2 == 0:
        if x == seam_x2:
            return "seam data"
        return "data A" if x < seam_x2 else "data B"
    return "ancilla"


def esc(s):
    return s.replace("_", r"\_")


def qlist(qs):
    return ",".join(str(q) for q in qs)


def tables_for(path, d, tag):
    c, coords, layers, meas_at, last_tick = parse(path)
    seam_x2 = 2 * d
    rl = {q: role(q, coords, seam_x2) for q in coords}
    rounds_per_phase = d
    ticks_per_round = 8

    def round_of(t):
        return None if t == 0 else (t - 1) // ticks_per_round

    def phase_of(k):
        if k is None:
            return "init"
        return ["separate", "merge", "split/separate"][min(k // rounds_per_phase, 2)]

    # ancilla supports and types, from the CX layers of the rounds in which each ancilla is measured
    hq = {q for t, ops in layers.items() for n, tg, _ in ops if n == "H" for q in tg}
    support = collections.defaultdict(lambda: collections.defaultdict(list))  # anc -> round -> [data in order]
    for t, ops in sorted(layers.items()):
        for n, tg, _ in ops:
            if n == "CX":
                for a, b in zip(tg[::2], tg[1::2]):
                    anc, dq = (a, b) if rl[a] == "ancilla" else (b, a)
                    support[anc][round_of(t)].append(dq)
    measured_rounds = collections.defaultdict(set)
    for t, ops in layers.items():
        for n, tg, _ in ops:
            if n == "M":
                for q in tg:
                    if rl[q] == "ancilla":
                        measured_rounds[q].add(round_of(t))

    out = []
    parts = {}
    # ---- qubit table
    rows = []
    for q in sorted(coords):
        x, y = coords[q]
        r = rl[q]
        if r == "ancilla":
            typ = "X" if q in hq else "Z"
            sup = {tuple(v) for v in support[q].values()}
            phases = sorted({phase_of(k) for k in measured_rounds[q]}, key=["separate", "merge", "split/separate"].index)
            if len(sup) > 1:
                desc = "X check: 2-body $\\to$ 4-body during merge"
                sup_s = " / ".join(qlist(s) for s in sorted(sup, key=len))
            else:
                s = next(iter(sup))
                if phases == ["merge"]:
                    desc = "new seam Z check (merge only)"
                else:
                    desc = f"{len(s)}-body {typ} check" + (" (boundary)" if len(s) == 2 else " (bulk)")
                sup_s = qlist(s)
            rows.append(f"{q} & ({x},{y}) & ancilla {typ} & {esc(desc)} & {sup_s} \\\\")
        else:
            rows.append(f"{q} & ({x},{y}) & {r} & lattice site ({x // 2},{y // 2}) & \\\\")
    out.append(r"\begin{longtable}{rllll}")
    out.append(r"\caption{Every qubit of \texttt{" + esc(path.name) + r"}: index used in all diagrams, stim coordinates, role, and (for ancillas) the data qubits it couples to, in CNOT order (\emph{generated}).}\label{tab:qubits}\\")
    out.append(r"\toprule idx & coords & role & meaning & data support (CNOT order) \\ \midrule \endfirsthead")
    out.append(r"\toprule idx & coords & role & meaning & data support \\ \midrule \endhead")
    out += rows
    out.append(r"\bottomrule\end{longtable}")
    parts["qubits"], out = "\n".join(out), []

    # ---- layer table
    def summarize(ops):
        gates, noise, ann = [], [], []
        for n, tg, args in ops:
            if n in NOISE:
                kinds = collections.Counter(rl[q].split()[0] for q in tg)
                if n == "DEPOLARIZE2":
                    noise.append(f"DEP2 on {len(tg) // 2} pairs")
                else:
                    noise.append(f"{n.replace('DEPOLARIZE1', 'DEP1')} on " + ", ".join(f"{v} {k}" for k, v in sorted(kinds.items())))
            elif n == "DETECTOR":
                ann.append(("D", len(tg), args))
            elif n == "OBSERVABLE_INCLUDE":
                ann.append(("L", len(tg), args))
            else:
                kinds = collections.Counter(rl[q] for q in tg)
                if n == "CX":
                    pairs = list(zip(tg[::2], tg[1::2]))
                    xa = sum(1 for a, b in pairs if rl[a] == "ancilla")
                    gates.append(f"CX $\\times${len(pairs)} ({xa} anc$\\to$data, {len(pairs) - xa} data$\\to$anc)")
                else:
                    who = ", ".join(f"{v} {k}" for k, v in sorted(kinds.items()))
                    flip = f" (flip p={args[0]:g})" if args else ""
                    gates.append(f"{n} on {who}{flip}")
        dets = [a for a in ann if a[0] == "D"]
        obs = [a for a in ann if a[0] == "L"]
        a = []
        if dets:
            tvals = sorted({int(x[2][2]) for x in dets})
            sizes = collections.Counter(x[1] for x in dets)
            a.append(f"{len(dets)} DETECTORs (t={','.join(map(str, tvals))}; \\#recs: " + ", ".join(f"{k}:{v}" for k, v in sorted(sizes.items())) + ")")
        for _, nrec, args in obs:
            a.append(f"OBS L{int(args[0])} += {nrec} recs")
        return esc("; ".join(gates)), esc("; ".join(noise)), "; ".join(a)

    out.append(r"\begin{longtable}{p{0.06\linewidth}p{0.13\linewidth}p{0.33\linewidth}p{0.2\linewidth}p{0.2\linewidth}}")
    out.append(r"\caption{Layer-by-layer schedule of \texttt{" + esc(path.name) + r"}. ``Layer'' = stim tick index = Crumble layer number (Crumble shows the gates column only, without the flip probabilities; it drops all noise). ``anc'' = ancilla (\emph{generated}).}\label{tab:layers" + tag + r"}\\")
    out.append(r"\toprule layer & round / phase & gates & noise & annotations \\ \midrule \endfirsthead")
    out.append(r"\toprule layer & round / phase & gates & noise & annotations \\ \midrule \endhead")
    for t in range(0, last_tick + 1):
        g, nz, a = summarize(layers.get(t, []))
        k = round_of(t)
        rp = "init" if k is None else f"R{k} {phase_of(k)}"
        out.append(f"{t} & {rp} & {g} & {nz} & {a} \\\\")
        if t > 0 and t % ticks_per_round == 0:
            out.append(r"\midrule")
    out.append(r"\bottomrule\end{longtable}")

    # ---- CX pairs for one separate round and the first merge round
    for k in (0, rounds_per_phase):
        out.append(r"\begin{longtable}{lp{0.82\linewidth}}")
        out.append(r"\caption{CX pairs (control$\to$target) in the four entangling layers of round " + f"{k} ({phase_of(k)})" + r". Ancillas of X checks are controls, ancillas of Z checks are targets (\emph{generated}).}\label{tab:cx" + str(k) + r"}\\")
        out.append(r"\toprule layer & pairs \\ \midrule \endfirsthead \toprule layer & pairs \\ \midrule \endhead")
        for t in range(ticks_per_round * k + 3, ticks_per_round * k + 7):
            for n, tg, _ in layers[t]:
                if n == "CX":
                    out.append(f"{t} & " + ", ".join(f"{a}$\\to${b}" for a, b in zip(tg[::2], tg[1::2])) + r" \\")
        out.append(r"\bottomrule\end{longtable}")

    parts["rest"], out = "\n".join(out), []
    # ---- observables
    out.append(r"\begin{longtable}{lp{0.75\linewidth}}")
    out.append(r"\caption{Logical observables of \texttt{" + esc(path.name) + r"}: which measurements (layer:qubit) are XORed (\emph{generated}).}\label{tab:obs" + tag + r"}\\")
    out.append(r"\toprule obs & measurements (layer:qubit) \\ \midrule \endfirsthead")
    for t, ops in sorted(layers.items()):
        for n, recs, args in ops:
            if n == "OBSERVABLE_INCLUDE":
                ms = ", ".join(f"{meas_at[r][0]}:q{meas_at[r][1]} ({esc(rl[meas_at[r][1]])})" for r in recs)
                out.append(f"L{int(args[0])} & {ms} \\\\")
    out.append(r"\bottomrule\end{longtable}")
    parts["obs"] = "\n".join(out)
    return parts


def matchgraph_stats(path):
    """Counts matching the colours of stim's matchgraph-3d rendering (verified against the glTF)."""
    c = stim.Circuit(path.read_text())
    dem = c.detector_error_model(decompose_errors=True)
    e2, e1 = {}, {}
    n2 = n1 = n2o = n1o = 0
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        comp, o = [], False
        for t in inst.targets_copy() + [stim.DemTarget.separator()]:
            if t.is_separator():
                if len(comp) == 2:
                    k = tuple(sorted(comp)); e2[k] = e2.get(k, False) | o; n2 += 1; n2o += o
                elif len(comp) == 1:
                    e1[comp[0]] = e1.get(comp[0], False) | o; n1 += 1; n1o += o
                comp, o = [], False
            elif t.is_relative_detector_id():
                comp.append(t.val)
            elif t.is_logical_observable_id():
                o = True
    return dict(dets=dem.num_detectors, obs=dem.num_observables, uniq2=len(e2), uniq2_obs=sum(e2.values()),
                uniq1=len(e1), pink=sum(e1.values()), seg2=n2, seg2_red=n2o, seg1=n1, seg1_red=n1o)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for f in OUT.glob("generated_*.tex"):
        f.unlink()
    z = tables_for(ROOT / "circuits" / "zz_merge_d3_Z_p0.001.stim", 3, "Z")
    x = tables_for(ROOT / "circuits" / "zz_merge_d3_X_p0.001.stim", 3, "X")
    (OUT / "generated_d3_Z_qubits.tex").write_text(z["qubits"] + "\n")
    (OUT / "generated_d3_Z_rest.tex").write_text(z["rest"] + "\n" + z["obs"] + "\n")
    (OUT / "generated_d3_X_obs.tex").write_text(x["obs"] + "\n")
    rows = [r"\begin{tabular}{lrrrrrr}\toprule file & detectors & obs & node pairs (red) & boundary dets (pink) & black segs & red segs \\ \midrule"]
    for p in sorted((ROOT / "circuits").glob("*.stim")):
        s = matchgraph_stats(p)
        rows.append(f"\\texttt{{{esc(p.stem)}}} & {s['dets']} & {s['obs']} & {s['uniq2']} ({s['uniq2_obs']}) & {s['uniq1']} ({s['pink']}) & "
                    f"{s['seg2'] - s['seg2_red'] + s['seg1'] - s['seg1_red']} & {s['seg2_red'] + s['seg1_red']} \\\\")
    rows.append(r"\bottomrule\end{tabular}")
    (OUT / "generated_matchgraph.tex").write_text("\n".join(rows) + "\n")
    print("wrote", sorted(f.name for f in OUT.glob("generated_*.tex")))


if __name__ == "__main__":
    main()
