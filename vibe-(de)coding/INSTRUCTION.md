# vibe-(de)coding: surface-code and lattice-surgery decoding under circuit-level noise

A small, tested research codebase that:

1. benchmarks rotated surface-code memory under circuit-level depolarizing noise (stim + sinter + PyMatching),
2. implements a **weighted union-find decoder from scratch** (growth, merging, peeling) on stim detector error models,
3. **hand-builds a Z_A Z_B lattice-surgery merge** (two distance-d patches, merge, split) as a stim circuit with carefully defined detectors and observables,
4. decodes the merge with full-graph matching, a **sliding-window decoder** (own implementation), and the union-find decoder,
5. compares MWPM, correlated MWPM, BP+OSD and union-find for accuracy and decode time.

All numbers and plots below come from the scripts in `scripts/`. The raw sinter statistics are in `figures/*.csv`.

## Install

Everything runs in Docker (rootless Docker works; nothing is installed on the host):

```bash
cd "vibe-(de)coding"
docker compose build                 # python:3.12-slim + pinned wheels from requirements.lock
docker compose run --rm dev pytest   # full test suite (50 tests, ~15 s on 16 cores)
```

Pinned stack: stim 1.16.0, sinter 1.16.0, PyMatching 2.4.0, ldpc 2.4.1, numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2.
Monte Carlo uses 16 worker processes (`num_workers=16` in the scripts). Change it to match your machine.

## Layout

| path | content |
|---|---|
| `src/qecdec/memory.py` | stim memory circuits, threshold-crossing estimate |
| `src/qecdec/unionfind.py` | DEM → decoding graph; weighted union-find; `sinter.Decoder` wrapper |
| `src/qecdec/surgery.py` | own rotated-code circuit generator; ZZ merge experiment |
| `src/qecdec/window.py` | sliding-window matching decoder (`sinter.Decoder`) |
| `src/qecdec/bposd.py` | BP+OSD (ldpc) as a `sinter.Decoder` with per-shot compile/decoding |
| `tests/test_m*.py` | acceptance tests per milestone |
| `scripts/m*.py` | figure and data generation |
| `circuits/` | exported merge circuits (`.stim`, p = 0.001) |

## Reproducing each figure

| command | runtime (16 cores) | outputs |
|---|---|---|
| `make m1` | ~5 s | `figures/m1_threshold.png`, `m1_stats.csv` |
| `make m2` | ~20 s | `figures/m2_uf_vs_pm.png`, `m2_stats.csv`, `m2_timing.csv` |
| `make m3` | ~3 s | `figures/m3_layout.png`, `circuits/*.stim` |
| `make diagrams` | ~5 s | `figures/diagrams/`: stim diagrams of `circuits/*.stim` (below) |
| `make m4` | ~15 s | `figures/m4_window.png`, `m4_window_stats.csv`, `m4_merge_stats.csv` |
| `make m5` | ~20 min (BP+OSD dominates) | `figures/m5_compare.png`, `m5_stats.csv`, `m5_summary.md` |

`make test` runs all tests. Sinter resume files go to `logs/` (gitignored). Delete them to force fresh sampling.

### Circuit diagrams (`figures/diagrams/`, stim's built-in renderers)

- `*_matchgraph3d.html`: the 3D space-time decoding graph, with time as the vertical axis. The seam nodes appear only during the merge rounds. Open it in a browser.
- `*_crumble.html`: interactive step-through of the whole circuit in Crumble, stim's circuit editor. Open it in a browser.
- `*_timeline.svg` (d = 3): gate timeline of the whole experiment.
- `*_round_{1-separate,2-merge-first,2-merge-last,3-split-first}.svg` (d = 3): one syndrome round per phase. Each shows its gates and the detecting regions active during that round.

## Noise model

The noise model is uniform circuit-level depolarizing noise of strength p, identical to stim's `generated` circuits:
- DEPOLARIZE1(p) on data qubits before every round
- X/Z flips with probability p after resets
- DEPOLARIZE1(p) after H, DEPOLARIZE2(p) after CX
- outcome flips with probability p on measurements

Each figure states its logical error rate (LER) as per *experiment* (one shot = the whole circuit). Error bars are sinter's binomial likelihood-ratio intervals (likelihood factor 1000, roughly ±3.7σ).

## Results

**M1, threshold.** Rotated memory-Z, d rounds, d = 3/5/7, PyMatching. Below threshold, LER falls with d; above it, LER rises. Pairwise crossings: p*(3,5) = 0.63%, p*(5,7) = 0.76%, p*(3,7) = 0.71%. The drift upward with d is the usual finite-size effect.

**M2, own union-find.** Weighted union-find versus PyMatching on the same circuits, for d = 3/5/7 and p = 0.3–1.2%:
- LER ratio UF/MWPM is 0.9–1.33, with a typical ±8% statistical error per point.
- Decode time (single thread, pure Python): UF takes 5 / 42 / 200 µs per shot at d = 3/5/7, p = 0.3%, against 0.1 / 0.8 / 2.6 µs for PyMatching (C++).
- Both scale super-linearly in the number of detection events. UF's asymptotic advantage is invisible behind the interpreter overhead.

**M3, merge circuit.** For d = 3 and 5, the noiseless circuit has deterministic detectors:
- The merge outcome is 0 for |00⟩ and 1 for |01⟩.
- On |++⟩ the merge outcome is 50/50, while X_A X_B is preserved through merge and split.
- The noisy circuit has graphlike circuit distance d.

**M4, windowed decoding of the merge.** At p = 0.5% with commit c = w//2, the LER ratio window/full for d = 5 is:

| w (rounds) | 2 | 3 | 4 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|
| ZZ merge, Z basis | 2.78 | 1.61 | 1.28 | 1.10 | 1.08 | 1.04 | 1.05 |
| ZZ merge, X basis | 1.86 | 1.25 | 1.14 | 1.00 | 0.98 | 0.91 | 1.00 |

Statistical error on each ratio is about ±5%. Accuracy is lost only when the buffer (w − c) is much shorter than d. For w ≳ d the window decoder matches the full graph within statistics. At d = 3 every window size is within ~13% of the full graph.

**M5, decoder comparison.** See `figures/m5_compare.png` and the full table in `figures/m5_summary.md`.

LER at p = 0.5%, per experiment (sinter 1000× likelihood intervals), and single-thread decode time per shot:

| decoder | memory d=3 | memory d=5 | ZZ merge d=3 | ZZ merge d=5 | time: mem d=5 / merge d=5 |
|---|---|---|---|---|---|
| PyMatching (MWPM) | 0.0166 [0.0152, 0.0181] | 0.0144 [0.0130, 0.0158] | 0.100 [0.092, 0.109] | 0.085 [0.079, 0.092] | 1.5 µs / 11 µs |
| PyMatching correlated | 0.0167 [0.0151, 0.0183] | 0.0109 [0.0098, 0.0120] | 0.102 [0.096, 0.108] | **0.057** [0.053, 0.062] | 4.0 µs / 31 µs |
| BP+OSD (ldpc, OSD-CS 7) | 0.0149 [0.0122, 0.0178] | **0.0098** [0.0076, 0.0125] | **0.079** [0.063, 0.096] | 0.070 [0.055, 0.086] | 2.3 ms / 164 ms |
| union-find (own, Python) | 0.0160 [0.0137, 0.0185] | 0.0156 [0.0132, 0.0181] | 0.106 [0.096, 0.116] | 0.090 [0.077, 0.105] | 81 µs / 1.2 ms |
| window(2d, d) + MWPM | n/a | n/a | 0.105 [0.096, 0.114] | 0.085 [0.078, 0.091] | n/a / 21 µs |

Takeaways:
- **Own UF ≈ MWPM.** The union-find decoder is statistically indistinguishable from MWPM on memory and on the merge.
- **Correlations matter more on the merge.** Decoders that use X–Z (Y-error) correlations win at d = 5. Correlated matching cuts the merge LER by ~33% (0.057 vs 0.085) and the memory LER by ~25%, for ~3× the time. The merge benefits more, plausibly because its seam has more Y/hook mechanisms that are split into independent X and Z edges.
- **BP+OSD.** BP+OSD is best at d = 3, where it gains ~20% on the merge. At d = 5 it is comparable to correlated matching, but it is 10⁴× slower than MWPM on the d = 5 merge.
- **Windowing is free at this size.** The (2d, d) sliding window costs no accuracy and only ~2× the time of one full-graph call.

Note: sinter's 16 parallel workers overshoot the `max_errors` cap with large batches, so several rows have 2× the nominal error count.

## The lattice-surgery decoding graph: what changes at the seam

Geometry (`surgery.py`):
- Data qubits sit at integer (x, y). Plaquette (x, y) acts on the four qubits at its corners. It is Z-type if x + y is even.
- Top and bottom boundaries keep 2-body Z checks; left and right boundaries keep 2-body X checks. So Z_L is a column and X_L is a row.
- Patch A occupies x ∈ [0, d−1], the seam column is x = d, and patch B occupies x ∈ [d+1, 2d]. d odd keeps B's checkerboard aligned with A's.

What happens to the checks, phase by phase (see `figures/m3_layout.png`):

- **Merge.** Seam qubits are prepared in |+⟩ and the stabilizers of the (2d+1) × d merged patch are measured.
  - The seam creates **d+1 new Z checks**: d−1 four-body checks straddling the seam, plus one 2-body check at the top and one at the bottom. Individually their first outcomes are random, so they get no detector in the first merge round. Their product is Z_A Z_B, which is the logical measurement (observable `ZZ_merge`).
  - The 2-body X boundary checks of A and B facing the seam become **4-body X checks**. They stay deterministic because X_seam = +1. Their first-round detector compares the new 4-body outcome with the old 2-body one.
  - Everything else is unchanged.
- **Split.** MX on the seam. In the first post-split round, each 2-body X boundary check's detector is (new 2-body) ⊕ (last merged 4-body) ⊕ (the two seam MX outcomes). The merge-only Z checks simply stop being measured.

Consequences for the decoding graph:

1. **Time-like logical.** In space-time, the new seam Z checks have no detector at the start of the merge and none at the end. For these nodes the merge window is an open time-like strip: a chain of d measurement errors on one seam check flips `ZZ_merge` and is undetectable. This is why d merge rounds are needed. In the matching graph, this is a time-like boundary at both ends of the merge. A measurement error in the first merge round gives a boundary edge that carries `ZZ_merge`, because the observable is read from that round. One in the last merge round gives a boundary edge without it.
2. **Spatial graph changes in time.** For Z-type checks (which detect X errors), the seam column adds nodes and edges that exist only during the merge. A's and B's X-error graphs become one connected graph, and the X boundary checks change weight. Before and after the merge, the right boundary of A is an open boundary for X-error strings; during the merge it is not.
3. **Hyperedges.** Y errors and hook errors on seam qubits touch both X and Z checks. Stim decomposes them into graphlike pieces (`^`). The matching, union-find and window decoders treat the pieces independently. Correlated matching and BP+OSD exploit the correlation.
4. **Observables.** In the Z-basis experiment, `ZZ_merge`, `Z_A` and `Z_B` are three observables on one graph. An X-logical error on A before the merge flips both `Z_A` and `ZZ_merge`, which is one of the four comparably frequent failure patterns (`ZZ_merge`+`Z_B`, `ZZ_merge`+`Z_A`, `Z_B` alone, `Z_A` alone) in the observable breakdown printed by `scripts/m4_window.py`.

## Sliding window

Windows tile detector time t (stim's third detector coordinate).
- Window k covers t ∈ [kc, kc+w). Edges into the committed past are dropped; edges into the future become boundary edges.
- After matching, edges whose earliest endpoint lies in the commit region [kc, kc+c) are committed. Their future endpoints are toggled as artificial defects for the next window. The last window commits everything.
- All shots are processed in one batch: each committed edge's PyMatching `fault_ids` are its observable bits plus one bit per future endpoint. A single `decode_batch` call per window therefore returns both the observable flips and the defect updates.

## Limitations (honest)

- **Union-find speed.** UF is pure Python and is about 50–100× slower than PyMatching's C++. Its speed numbers say nothing about the algorithmic complexity of UF versus MWPM in a fair implementation. Monte Carlo statistics for UF are smaller (≤ 300 errors per point).
- **Union-find features.** UF uses event-driven weighted growth with float weights, union by size and BFS-forest peeling. It does not implement Delfosse–Nickerson's boundary-list optimisation or the almost-linear bookkeeping. Parallel edges with conflicting observables keep the likelier mask, as PyMatching does.
- **Merge circuit scope.** One ZZ merge orientation, d rounds per phase, d odd, square patches, uniform depolarizing noise. No idle noise on waiting qubits beyond the per-round data depolarization. No leakage, no measurement-induced crosstalk, no realistic hardware schedule. tqec was not used (it installed but pulled a large dependency tree), so the circuit is hand-built and validated against stim's generator only for single-patch memory.
- **Experiment design.** The merge experiment is a fixed-length 3d-round experiment with |00⟩/|++⟩ inputs. It is not a full logical-gate (e.g. CNOT) benchmark.
- **Sliding window.** The windowed decoder is sequential (not the parallel/sandwich variant). It uses MWPM inside each window and approximates future-crossing edges as boundary edges. Results are for c = w//2 only.
- **BP+OSD.** BP+OSD uses ldpc's product-sum BP (30 iterations) + OSD-CS order 7 on the undecomposed DEM. Min-sum BP (scale 0.625) converged to wrong high-weight solutions on ~0.7% of single faults on the merge DEM, so product-sum is the default. Its accuracy depends on these parameters; no tuning sweep was done. Its runtime for the d = 5 merge (~0.3 s/shot) limited its statistics to a few hundred errors per point.
- **Statistics.** Statistics are modest (300–1000 errors per point; 200 for BP+OSD), so ratios closer than ~10% are not resolved.
