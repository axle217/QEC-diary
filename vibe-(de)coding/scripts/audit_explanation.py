"""Audit figures/diagrams/explanation/diagrams_explained.tex against the code and the diagram files.

Writes, into figures/diagrams/explanation/:
  generated_audit.tex   table of automated checks (claim -> what was checked -> result)
  snip_*.tex            code snippets extracted from the source with `ast` (so they track edits)
Exits non-zero if any check fails.
"""
import ast
import base64
import collections
import html
import json
import pathlib
import re
import sys

import numpy as np
import stim

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "diagrams" / "explanation"
DIAG = ROOT / "figures" / "diagrams"
CIRC = ROOT / "circuits"
NOISE = {"DEPOLARIZE1", "DEPOLARIZE2", "X_ERROR", "Z_ERROR"}
ANNOT = {"DETECTOR", "OBSERVABLE_INCLUDE", "QUBIT_COORDS", "TICK"}
results = []


def check(section, claim, how, ok, found):
    results.append((section, claim, how, bool(ok), str(found)))


def load(d, basis):
    return stim.Circuit((CIRC / f"zz_merge_d{d}_{basis}_p0.001.stim").read_text())


def ticks(c):
    """[(tick, name, targets(list[int] or rec offsets), args)] with absolute record indices for annotations."""
    out, t, nm = [], 0, 0
    for op in c.flattened():
        if op.name == "TICK":
            t += 1
            continue
        tg = op.targets_copy()
        if op.name in ("DETECTOR", "OBSERVABLE_INCLUDE"):
            out.append((t, op.name, [nm + x.value for x in tg], op.gate_args_copy()))
        else:
            out.append((t, op.name, [x.value for x in tg], op.gate_args_copy()))
            if op.name in ("M", "MX"):
                nm += len(tg)
    return out, t


def meas_index(ops):
    m = []
    for t, n, tg, _ in ops:
        if n in ("M", "MX"):
            m += [(t, q) for q in tg]
    return m


# ---------------------------------------------------------------- circuit structure
def audit_circuits():
    from qecdec.surgery import X_ORDER, Z_ORDER
    # 1. CNOT orders identical to stim's own rotated-code generator
    g = stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=2)
    co = g.get_final_qubit_coordinates()
    hset, layers, seen_cx = set(), [], 0
    for op in g.flattened():
        if op.name == "H" and seen_cx == 0:
            hset |= {t.value for t in op.targets_copy()}
        if op.name == "CX":
            seen_cx += 1
            if seen_cx <= 4:
                v = [t.value for t in op.targets_copy()]
                xs, zs = set(), set()
                for a, b in zip(v[::2], v[1::2]):
                    anc, dq = (a, b) if a in hset else (b, a)
                    off = tuple(int(np.sign(co[dq][i] - co[anc][i])) for i in (0, 1))
                    (xs if a in hset else zs).add(off)
                layers.append((xs, zs))
    stim_x = [next(iter(x)) if len(x) == 1 else x for x, _ in layers]
    stim_z = [next(iter(z)) if len(z) == 1 else z for _, z in layers]
    mine_x = [(2 * dx - 1, 2 * dy - 1) for dx, dy in X_ORDER]
    mine_z = [(2 * dx - 1, 2 * dy - 1) for dx, dy in Z_ORDER]
    tr = lambda o: [(y, x) for x, y in o]
    meas, zl = [], None
    for op in g.flattened():
        if op.name in ("M", "MR", "MX"):
            meas += [t.value for t in op.targets_copy()]
        if op.name == "OBSERVABLE_INCLUDE":
            zl = [co[meas[len(meas) + t.value]] for t in op.targets_copy()]
    stim_zl_is_row = len({p[1] for p in zl}) == 1
    check("4", "CNOT orders = stim's generator with $x\\leftrightarrow y$ (stim's patch is transposed: its $Z_L$ is a row)",
          "offsets data$-$ancilla in the 4 CX layers of \\texttt{rotated\\_memory\\_z} vs.\\ \\texttt{X\\_ORDER}/\\texttt{Z\\_ORDER}",
          tr(stim_x) == mine_x and tr(stim_z) == mine_z and stim_zl_is_row,
          f"stim X {stim_x}, Z {stim_z}; stim Z_L is a row: {stim_zl_is_row}")

    for d in (3, 5):
        for basis in ("Z", "X"):
            c = load(d, basis)
            ops, last = ticks(c)
            tag = f"d={d} {basis}"
            # 2. no qubit in two gates within one layer
            per = collections.defaultdict(list)
            for t, n, tg, _ in ops:
                if n not in NOISE and n not in ANNOT:
                    per[t] += tg
            clash = [t for t, qs in per.items() if len(qs) != len(set(qs))]
            check("4", "no qubit is used twice in one layer", f"{tag}: all gate targets per tick", not clash, f"clashes at ticks {clash}")
            # 3. tick structure
            anc_m = sorted({t for t, n, tg, _ in ops if n == "M" and t % 8 == 0})
            rx = sorted({t for t, n, tg, _ in ops if n == "RX" and t > 0})
            mx = sorted({t for t, n, tg, _ in ops if n == "MX" and t < last})
            ok = last == 24 * d and anc_m == [8 * (k + 1) for k in range(3 * d)] and rx == [8 * d] and mx == [16 * d]
            check("2,5", "8 layers/round; seam RX at $8d$, split MX at $16d$, readout at $24d$", tag, ok,
                  f"last tick {last}, seam RX {rx}, seam MX {mx}")
            if d == 3:
                # 4. detectors per round
                tdist = collections.Counter(int(a[2]) for t, n, tg, a in ops if n == "DETECTOR")
                exp = [8, 16, 16, 16, 20, 20, 16, 16, 16, 8]
                check("8", "detectors per $t$: 8,16,16,16,20,20,16,16,16,8", tag,
                      [tdist[k] for k in range(10)] == exp, [tdist[k] for k in range(10)])
    # 5. record histogram and observables (d=3)
    c = load(3, "Z")
    ops, _ = ticks(c)
    meas = meas_index(ops)
    hist = collections.Counter(len(tg) for t, n, tg, a in ops if n == "DETECTOR")
    check("4,6", "detector record counts 134$\\times$2, 8$\\times$1, 2$\\times$4, 4$\\times$3, 4$\\times$5", "d=3 Z",
          hist == {2: 134, 1: 8, 4: 2, 3: 4, 5: 4}, dict(sorted(hist.items())))
    obs = collections.defaultdict(list)
    for t, n, tg, a in ops:
        if n == "OBSERVABLE_INCLUDE":
            obs[int(a[0])] += [meas[r] for r in tg]
    exp = {0: [(32, q) for q in (37, 38, 39, 40)], 1: [(72, q) for q in (0, 1, 2)], 2: [(72, q) for q in (9, 10, 11)]}
    check("3,5", "Z: L0 = q37--q40 @32, L1 = q0--q2 @72, L2 = q9--q11 @72", "d=3 Z",
          {k: sorted(v) for k, v in obs.items()} == exp, {k: sorted(v) for k, v in obs.items()})
    ops_x, _ = ticks(load(3, "X"))
    meas_x = meas_index(ops_x)
    ox = sorted(meas_x[r] for t, n, tg, a in ops_x if n == "OBSERVABLE_INCLUDE" for r in tg)
    check("3,5", "X: L0 = q34 @48 + row $2y=0$ of A, B @72", "d=3 X",
          ox == sorted([(48, 34)] + [(72, q) for q in (0, 3, 6, 9, 12, 15)]), ox)
    # 6. qubit roles
    co = c.get_final_qubit_coordinates()
    seam = sorted(q for q, (x, y) in co.items() if x == 6 and y % 2 == 0)
    only_merge = sorted(q for q in co if {t for t, n, tg, _ in ops if n == "M" and q in tg and t % 8 == 0} <= set(range(32, 49, 8))
                        and any(n == "M" and q in tg for t, n, tg, _ in ops))
    cx_sup = collections.defaultdict(lambda: collections.defaultdict(set))
    for t, n, tg, _ in ops:
        if n == "CX":
            for a, b in zip(tg[::2], tg[1::2]):
                for anc, dq in ((a, b), (b, a)):
                    if co[anc][0] % 2 == 1:
                        cx_sup[anc][(t - 1) // 8].add(dq)
    changed = sorted(q for q, r in cx_sup.items() if len({frozenset(s) for s in r.values()}) > 1)
    check("3", "seam = q34--q36, new Z ancillas = q37--q40, extended X = q25, q26", "d=3 Z, from coordinates and CX supports",
          seam == [34, 35, 36] and only_merge == [37, 38, 39, 40] and changed == [25, 26],
          f"seam {seam}, merge-only {only_merge}, changed {changed}")
    # 7. noiseless determinism and distance (the claims behind Sec. 2)
    for d in (3, 5):
        for basis in ("Z", "X"):
            cc = load(d, basis)
            det = cc.without_noise().compile_detector_sampler().sample(200)
            dist = len(cc.shortest_graphlike_error())
            check("2", "deterministic detectors, graphlike distance $d$", f"d={d} {basis}", not det.any() and dist == d, f"distance {dist}")


# ---------------------------------------------------------------- diagram files
def audit_svg():
    svg = (DIAG / "zz_merge_d3_Z_p0.001_timeline.svg").read_text()
    dets = re.findall(r">(D\d+ = [^<]*)<", svg)
    hist = collections.Counter(s.count("rec[") for s in dets)
    check("6", "timeline DETECTOR labels \\texttt{Dn = rec[a]*...} match the circuit", "label record counts",
          hist == {2: 134, 1: 8, 4: 2, 3: 4, 5: 4}, dict(sorted(hist.items())))
    sub = collections.Counter(re.findall(r"<tspan[^>]*>([^<]*)</tspan>", svg))
    c = load(3, "Z")
    n = collections.Counter()
    for op in c.flattened():
        if op.name in ("X_ERROR", "RX", "MX", "Z_ERROR"):
            n[op.name] += len(op.targets_copy())
    ok = sub["X"] == n["X_ERROR"] + n["RX"] + n["MX"] and sub["Z"] == n["Z_ERROR"]
    check("6", "R, M, ERR carry an $X$/$Z$ subscript for RX, MX, X\\_ERROR, Z\\_ERROR", "count of subscripts",
          ok, f"X: {sub['X']} = {n['X_ERROR']}+{n['RX']}+{n['MX']}; Z: {sub['Z']}")
    probe = stim.Circuit("QUBIT_COORDS(0, 0) 0\nQUBIT_COORDS(0, 4) 1\nH 0\nS 1")
    s = str(probe.diagram("timeslice-svg"))
    yh = float(re.search(r'<text[^>]*y="([\d.]+)"[^>]*>H<', s).group(1))
    ys = float(re.search(r'<text[^>]*y="([\d.]+)"[^>]*>S<', s).group(1))
    check("3", "stim SVGs draw $y$ downwards", "probe: qubit at $y=0$ vs.\\ $y=4$", yh < ys, f"y(H)={yh}, y(S)={ys}")


def audit_crumble():
    h = (DIAG / "zz_merge_d3_Z_p0.001_crumble.html").read_text()
    m = re.search(r'<textarea id="txtDefaultCircuit"[^>]*>(.*?)</textarea>', h, re.S)
    emb = stim.Circuit(html.unescape(m.group(1)))
    check("5", "Crumble page embeds exactly the exported circuit", "hidden textarea vs.\\ .stim file",
          emb == load(3, "Z"), "equal" if emb == load(3, "Z") else "differs")
    src = h[: m.start()] + h[m.end():]  # Crumble's code, without the embedded circuit
    drop = all(f'"{g}",{{rt:!0}}' in src for g in ("DEPOLARIZE1", "DEPOLARIZE2", "X_ERROR", "Z_ERROR"))
    check("5", "Crumble drops noise instructions", "import table marks them \\texttt{rt} (skip)", drop, drop)
    margs = '-1!==["M","MX","MY","MZ","MR","MRX","MRY","MRZ","MPP","MPAD"].indexOf(s)&&(a=[])' in src
    check("5", "Crumble drops the flip probability of M/MX", "import code clears args of measurements", margs, margs)
    tick = 'if("TICK"===s)return T.push(new U)' in src
    check("5", "Crumble layer = stim TICK", "a TICK starts a new layer", tick, tick)
    det = 'if("DETECTOR"===s||"OBSERVABLE_INCLUDE"===s)' in src and "T[Y.bt].it.push" in src
    check("5", "Crumble attaches detectors/observables to the measurement layer", "record target $\\to$ layer of that measurement", det, det)


def audit_matchgraph():
    for d in (3, 5):
        for basis in ("Z", "X"):
            h = (DIAG / f"zz_merge_d{d}_{basis}_p0.001_matchgraph3d.html").read_text()
            g = json.loads(base64.b64decode(re.search(r'href="data:text/plain;base64,([^"]+)"', h).group(1)))
            dem = load(d, basis).detector_error_model(decompose_errors=True)
            co = np.array([dem.get_detector_coordinates()[i] for i in range(dem.num_detectors)]) * 3
            bufs = [base64.b64decode(b["uri"].split(",", 1)[1]) for b in g["buffers"]]

            def verts(a):
                A, V = g["accessors"][a], g["bufferViews"][g["accessors"][a]["bufferView"]]
                return np.frombuffer(bufs[V["buffer"]], np.float32, A["count"] * 3, V.get("byteOffset", 0) + A.get("byteOffset", 0)).reshape(-1, 3)

            def det(p):
                k = np.flatnonzero((np.abs(co - p) < 1e-2).all(1))
                return int(k[0]) if len(k) else None

            colour = {i: tuple(m["pbrMetallicRoughness"]["baseColorFactor"][:3]) for i, m in enumerate(g["materials"])}
            nodes = collections.defaultdict(set)
            segs = collections.Counter()
            for nd in g["nodes"]:
                if "mesh" not in nd:
                    continue
                prim = g["meshes"][nd["mesh"]]["primitives"]
                col = colour[prim[0]["material"]]
                if prim[0].get("mode") == 6:
                    nodes[col].add(det(np.array(nd["translation"], float)))
                else:
                    segs[col] += len(verts(prim[0]["attributes"]["POSITION"])) // 2
            e1 = collections.defaultdict(bool)
            n_obs = n_plain = 0
            for inst in dem.flattened():
                if inst.type != "error":
                    continue
                comp, o = [], False
                for t in inst.targets_copy() + [stim.DemTarget.separator()]:
                    if t.is_separator():
                        if comp:
                            n_obs += o
                            n_plain += not o
                            if len(comp) == 1:
                                e1[comp[0]] |= o
                        comp, o = [], False
                    elif t.is_relative_detector_id():
                        comp.append(t.val)
                    elif t.is_logical_observable_id():
                        o = True
            pink, red, black = (1.0, 0.5, 0.5), (1.0, 0.0, 0.0), (0.0, 0.0, 0.0)
            ok = (nodes[pink] == {k for k, v in e1.items() if v} and len(nodes[pink]) + len(nodes[black]) == dem.num_detectors
                  and segs[red] == n_obs and segs[black] == n_plain)
            check("8", "red = observable-flipping, black = not; pink node = has red boundary edge",
                  f"glTF of d={d} {basis} vs.\\ DEM", ok,
                  f"pink {len(nodes[pink])}, red segs {segs[red]}={n_obs}, black segs {segs[black]}={n_plain}")


# ---------------------------------------------------------------- snippets
def snippets():
    src = (ROOT / "src" / "qecdec" / "surgery.py").read_text()
    tree = ast.parse(src)
    seg = lambda node: ast.get_source_segment(src, node, padded=True)
    found = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and node.targets[0].id in ("X_ORDER", "Z_ORDER"):
            found.setdefault("orders", []).append(seg(node))
        if isinstance(node, ast.FunctionDef):
            found[node.name] = seg(node)
        if isinstance(node, ast.ClassDef) and node.name == "Builder":
            for m in node.body:
                if isinstance(m, ast.FunctionDef):
                    found["Builder." + m.name] = seg(m)
    found["orders"] = "\n".join(found["orders"])
    zz = found["zz_merge_experiment"]
    marks = ["    r = rounds or d", "    # Phase 1", "    # Phase 2", "    # Phase 3", "    info.zz_meas", None]
    names = ["zz_setup", "zz_phase1", "zz_phase2", "zz_phase3", "zz_final"]
    for nm, a, b in zip(names, marks, marks[1:]):
        i = zz.index(a)
        j = zz.index(b) if b else len(zz)
        found[nm] = "\n".join(l[4:] if l.startswith("    ") else l for l in zz[i:j].rstrip().splitlines())
    m3 = (ROOT / "scripts" / "m3_surgery.py").read_text()
    i = m3.index("    for d in (3, 5):")
    found["export"] = m3[i: m3.index("            dem = c.detector_error_model", i)].rstrip()
    dg = (ROOT / "scripts" / "m3_diagrams.py").read_text()
    found["diagrams"] = seg_of(dg, "main")
    keep = ["orders", "region_stabilizers", "Builder.q", "Builder.reset", "Builder.measure", "Builder.syndrome_round",
            "Builder.detector", "Builder.observable", "_round_detectors", "_final_detectors", "_split_seam_terms",
            "zz_setup", "zz_phase1", "zz_phase2", "zz_phase3", "zz_final", "export", "diagrams"]
    for k in keep:
        code = found[k]
        assert "\\end{lstlisting}" not in code and all(ord(ch) < 128 for ch in code), k
        (OUT / f"snip_{k.replace('.', '_')}.tex").write_text("\\begin{lstlisting}\n" + code.strip("\n") + "\n\\end{lstlisting}\n")
    return keep


def seg_of(src, fname):
    for node in ast.parse(src).body:
        if isinstance(node, ast.FunctionDef) and node.name == fname:
            return ast.get_source_segment(src, node)
    raise KeyError(fname)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for f in OUT.glob("snip_*.tex"):
        f.unlink()
    snippets()
    audit_circuits()
    audit_svg()
    audit_crumble()
    audit_matchgraph()
    esc = lambda s: s.replace("_", "\\_").replace("#", "\\#").replace("{", "\\{").replace("}", "\\}").replace("$\\-$", "-")
    rows = [r"\begin{longtable}{p{0.04\linewidth}p{0.3\linewidth}p{0.25\linewidth}p{0.27\linewidth}p{0.05\linewidth}}",
            r"\caption{Automated audit (\texttt{scripts/audit\_explanation.py}): each claim of this note, what was checked, and the value found (\emph{generated}).}\label{tab:audit}\\",
            r"\toprule Sec. & claim & check & found & ok \\ \midrule \endfirsthead \toprule Sec. & claim & check & found & ok \\ \midrule \endhead"]
    for sec, claim, how, ok, found in results:
        rows.append(f"{sec} & {claim} & {how} & {{\\scriptsize {esc(found)}}} & {'yes' if ok else '\\textbf{NO}'} \\\\")
    rows.append(r"\bottomrule\end{longtable}")
    (OUT / "generated_audit.tex").write_text("\n".join(rows) + "\n")
    bad = [r for r in results if not r[3]]
    print(f"{len(results)} checks, {len(bad)} failed")
    for r in bad:
        print("FAILED:", r[1], "|", r[2], "|", r[4])
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
