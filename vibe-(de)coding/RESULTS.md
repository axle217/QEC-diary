# Results: decoding surface-code memory and a ZZ lattice-surgery merge under circuit-level noise

This document explains what was built and what the data show. How to install and reproduce everything is in [INSTRUCTION.md](INSTRUCTION.md), including its limitations section.

All numbers come from Monte Carlo runs in this repo, with stim for circuits and sampling and sinter for orchestration. Unless stated otherwise:
- the noise is **uniform circuit-level depolarizing noise of strength p** (DEPOLARIZE1/2 after every gate, flips after resets and before measurements, DEPOLARIZE1 on data at the start of each round), the same model as stim's `generated` circuits;
- the logical error rate (LER) is **per experiment**, i.e. per shot of the whole circuit;
- brackets are sinter's binomial likelihood-ratio intervals (factor 1000, about ±3.7σ).

## Summary

| what | result |
|---|---|
| Threshold of the rotated code + MWPM (M1) | crossings at p ≈ 0.63% (d=3/5) and 0.76% (d=5/7) |
| Own weighted union-find (M2) | LER within 0.9–1.33× of MWPM for d = 3–7; ~100× slower (pure Python) |
| Hand-built ZZ merge (M3) | deterministic detectors and correct logical behaviour; circuit distance d for d = 3, 5 |
| Sliding-window decoding of the merge (M4) | no measurable loss for window w ≥ d; 1.3–2.8× loss for w = 2–4 at d = 5 |
| Decoder comparison on the merge (M5) | correlated MWPM best at d = 5 (−33% vs MWPM); BP+OSD best at d = 3 but 10⁴× slower |

---

## M1: Baseline. Memory threshold with MWPM

**Setup.**
- Circuits: stim's `surface_code:rotated_memory_z`, d = 3, 5, 7, with d rounds.
- Sweep: p from 0.3% to 1.5%.
- Decoder: PyMatching (MWPM) on the decomposed detector error model.

![threshold](figures/m1_threshold.png)

**Result.** Below threshold the LER falls with d; above it the LER rises. The tests require both to hold at >3σ at p = 0.3% and p = 1.5%. Pairwise crossings, interpolated in log–log:

| pair | p* |
|---|---|
| d = 3 / 5 | 0.63% |
| d = 5 / 7 | 0.76% |
| d = 3 / 7 | 0.71% |

The upward drift with d is the usual finite-size effect. The values are consistent with the ~0.7% circuit-level threshold usually quoted for this noise model with MWPM.

## M2: Own decoder. Weighted union-find

**What was implemented** ([unionfind.py](src/qecdec/unionfind.py)), from scratch:

- **Decoding graph from the DEM.**
  - Each error mechanism is split at stim's `^` separators into graphlike components, with one or two detectors each. Each component becomes an independent edge with the mechanism's probability. This is the same approximation matching decoders make.
  - Parallel edges are combined as independent XOR channels, p = p₁(1−p₂) + p₂(1−p₁). Edge weights are w = log((1−p)/p).
  - A component with more than two detectors is rejected (non-graphlike).
- **Weighted growth.** Growth is event-driven. At each step every odd cluster not touching the boundary grows all its frontier edges. An edge grown from both sides grows at twice the rate. The step size is chosen so the next edge becomes fully grown exactly. This is the Huang–Newman–Brown weighted variant of Delfosse–Nickerson.
- **Cluster merging.** Union-find with union by size and path compression, tracking parity and boundary contact. Clusters stop growing when they are even or touch the boundary.
- **Peeling.** Build a BFS spanning forest of the grown edges, rooted at the boundary when present. Then peel leaves in reverse BFS order.
- **sinter interface.** `sinter.Decoder` / `sinter.CompiledDecoder.decode_shots_bit_packed`, so it runs inside `sinter.collect` like any built-in decoder.

**Unit tests** on hand-built graphs cover:
- growth pairing adjacent defects;
- weighted growth preferring a cheaper boundary over a long bulk edge;
- three-cluster merging;
- peeling on a cycle.

On real d = 3 and d = 5 surface-code DEMs, the returned correction reproduces the input syndrome exactly on every sampled shot.

![uf vs pm](figures/m2_uf_vs_pm.png)

**Accuracy.** The LER ratio UF/MWPM over d = 3, 5, 7 and p = 0.3–1.2% lies between 0.9 and 1.33. Each point has 300–1000 errors, so a single ratio carries roughly ±8% statistical error. The largest gap is d = 5, p = 0.3% (1.33). Weighted union-find is expected to sit slightly above MWPM: it is not a minimum-weight decoder, but it uses the same weights.

**Speed** (single thread, µs per shot, d rounds):

| | d=3 | d=5 | d=7 |
|---|---|---|---|
| UF, p = 0.3% | 4.9 | 42 | 200 |
| UF, p = 0.7% | 10.6 | 131 | 715 |
| PyMatching, p = 0.3% | 0.1 | 0.8 | 2.6 |
| PyMatching, p = 0.7% | 0.2 | 2.3 | 8.2 |

The ~50–100× gap is Python interpreter overhead against a C++ sparse-blossom implementation. It says nothing about the asymptotic complexity of the two algorithms.

## M3: Lattice-surgery data. A hand-built Z_A Z_B merge

**Circuit generator** ([surgery.py](src/qecdec/surgery.py)).
- **Geometry.**
  - Data qubits sit at integer (x, y). Plaquette (x, y) acts on the four qubits at its corners. It is Z-type if x + y is even.
  - Top and bottom boundaries carry 2-body Z checks; left and right boundaries carry 2-body X checks. So Z_L is a column and X_L is a row.
- **Schedule.** The CNOT order is stim's generator order with x and y exchanged. stim's patch is the transpose of this one (its Z_L is a row, here a column), so the hook errors are oriented the same way relative to the logicals: perpendicular to the logical each check type protects.
- **Validation.** A single-patch memory experiment built with this generator has the same graphlike circuit distance (d, for d = 3, 5, both bases) as stim's generated circuit. Its LER at d = 3, p = 0.6% agrees with stim's within statistics (2000 errors each).

**The experiment**, d rounds per phase:

1. **Separate.** Patches A (x ∈ [0, d−1]) and B (x ∈ [d+1, 2d]) are prepared, in |0⟩|0⟩ (Z basis) or |+⟩|+⟩ (X basis), and run for d rounds.
2. **Merge.** The seam column x = d is prepared in |+⟩, and the (2d+1) × d merged patch runs for d rounds.
3. **Split.** MX on the seam, d more rounds on the separate patches, then transversal readout.

**Detectors.** Each check is compared with its previous value, with three special cases at the seam (see [m3_layout.png](figures/m3_layout.png)):

![layout](figures/m3_layout.png)

- **New seam Z checks** (d−1 four-body checks plus one 2-body check at the top and one at the bottom) are random in their first round, so they get no detector there. Their product is Z_A Z_B, the logical measurement.
- **X boundary checks facing the seam** grow from 2-body to 4-body. They stay deterministic because X_seam = +1. Their first merge-round detector compares the new 4-body value with the old 2-body value.
- **At the split**, each restored 2-body X check is compared with (last merged 4-body value) ⊕ (the two seam MX outcomes).

**Observables.**
- Z basis: `ZZ_merge` (product of the new Z checks in the first merge round), `Z_A`, `Z_B` (final column readout).
- X basis: `X_A X_B`, the final X rows of A and B times the seam MX outcome on that row. This follows the merged logical X = X_A X_seam X_B through the split.

**Checks (all pass):**
- **Noiseless, d = 3 and 5.** Every detector has deterministic, even raw parity. This was checked on raw measurement records, not reference-relative ones.
- **Z basis.** `ZZ_merge` = 0, `Z_A` = 0, `Z_B` = 0 for |00⟩, and `ZZ_merge` = 1, `Z_B` = 1 for |01⟩. These are exact over 2000 shots.
- **X basis.** `X_A X_B` is preserved through merge and split, while the Z_A Z_B outcome on |++⟩ is random (mean within 0.4–0.6). So the merge really measures ZZ and does not just reproduce a fixed value.
- **Noisy.** stim builds the decomposed DEM with no non-deterministic detectors. The shortest undetectable graphlike error has weight exactly d for d = 3, 5, in both bases.

| | qubits | detectors | circuit distance |
|---|---|---|---|
| d = 3 | 41 | 152 | 3 |
| d = 5 | 109 | 744 | 5 |

Stim's own diagrams of these circuits (3D space-time decoding graph, Crumble view, per-phase detector slices) are in [figures/diagrams/](figures/diagrams/).

## M4: Decoding the merge. Full graph vs sliding window

**Full-graph decoding.** PyMatching runs on the whole 3d-round DEM.

**Sliding window** ([window.py](src/qecdec/window.py)). Windows tile detector time.
- **Window graph.** A window covers w rounds; the first c rounds are committed. Edges into the committed past are dropped; edges into the uncommitted future become boundary edges.
- **Commit.** Matched edges whose earliest endpoint lies in the commit region are applied. Their future endpoints become artificial defects for the next window. The last window commits everything.
- **Batching.** Each committed edge's PyMatching fault IDs encode both its observable bits and one bit per future endpoint. One `decode_batch` call per window therefore returns both the observable flips and the defect updates for all shots at once.

**Tests:**
- A single window covering the whole circuit agrees with full-graph PyMatching on more than 99.5% of shots.
- Every single fault mechanism, including those crossing window and commit boundaries, is decoded exactly.
- A large window (w = 10, c = 5) at d = 5 is within statistics of the full graph.

![window](figures/m4_window.png)

**Accuracy lost vs window size** (p = 0.5%, c = w//2), as the ratio LER(window)/LER(full), with about ±5% statistical error per entry:

| d = 5, w (rounds) | 2 | 3 | 4 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|
| Z-basis merge (full LER 0.080) | 2.78 | 1.61 | 1.28 | 1.10 | 1.08 | 1.04 | 1.05 |
| X-basis merge (full LER 0.118) | 1.86 | 1.25 | 1.14 | 1.00 | 0.98 | 0.91 | 1.00 |

- **The buffer is what matters.** The loss is controlled by the buffer w − c. When the buffer is much shorter than d, the window is forced to commit to chains whose continuation it cannot see. Once w ≳ d (buffer ≳ d/2 here), windowing costs nothing measurable.
- **d = 3.** Every window size from w = 2 to 10 is within ~13% of the full graph, because time-like chains are short.

**Which observables fail.** For d = 5, Z basis, full graph, p = 0.5%, the failures out of 25,326 shots break down as:

| failure pattern | count | interpretation |
|---|---|---|
| `ZZ_merge` + `Z_B` | 237 | X-logical on B before the merge |
| `ZZ_merge` + `Z_A` | 218 | X-logical on A before the merge |
| `Z_B` only | 247 | X-logical on B after the split |
| `Z_A` only | 208 | X-logical on A after the split |
| `ZZ_merge` only | 78 | time-like failure of the merge outcome |
| `Z_A` + `Z_B` | 8 | X-logical across the merged patch (length 2d+1) |
| all three | 7 | |

The counts match the expected structure:
- An X-logical error on one patch before the merge flips both that patch's Z and the merge outcome; one after the split flips only the patch.
- The before and after classes are equally frequent (455 vs 455), as they should be given the symmetric phase lengths.
- Failures of `ZZ_merge` alone are the time-like ones: a chain of d measurement errors on one seam check, which the merge's d rounds protect against.
- Errors across the merged patch are rare because the merged X-logical has length 2d+1.

The union-find decoder also runs on the merge graph, which is graphlike after decomposition. Its results are in M5.

## M5: Decoder comparison

**Decoders compared:**
- **PyMatching (MWPM).**
- **Correlated PyMatching.** sinter's built-in `pymatching-correlated`, which re-weights using correlations between the decomposed pieces of each hyperedge.
- **BP+OSD.** ldpc 2.4.1, product-sum BP, 30 iterations, OSD-CS order 7, on the undecomposed DEM. I wrapped it with `compile_decoder_for_dem` so it can be timed per shot.
- **Own union-find.**
- **Sliding window** (w = 2d, c = d) with MWPM inside, for the merge only.

![compare](figures/m5_compare.png)

**Results at p = 0.5%** (single-thread decode time in the last column). The full table, including p = 0.3% and 0.7%, is in [figures/m5_summary.md](figures/m5_summary.md).

| decoder | memory d=3 | memory d=5 | ZZ merge d=3 | ZZ merge d=5 | time: memory d=5 / merge d=5 |
|---|---|---|---|---|---|
| MWPM | 0.0166 [0.0152, 0.0181] | 0.0144 [0.0130, 0.0158] | 0.100 [0.092, 0.109] | 0.085 [0.079, 0.092] | 1.5 µs / 11 µs |
| correlated MWPM | 0.0167 [0.0151, 0.0183] | 0.0109 [0.0098, 0.0120] | 0.102 [0.096, 0.108] | **0.057** [0.053, 0.062] | 4.0 µs / 31 µs |
| BP+OSD | 0.0149 [0.0122, 0.0178] | **0.0098** [0.0076, 0.0125] | **0.079** [0.063, 0.096] | 0.070 [0.055, 0.086] | 2.3 ms / 164 ms |
| union-find (own) | 0.0160 [0.0137, 0.0185] | 0.0156 [0.0132, 0.0181] | 0.106 [0.096, 0.116] | 0.090 [0.077, 0.105] | 81 µs / 1.2 ms |
| window (2d, d) | n/a | n/a | 0.105 [0.096, 0.114] | 0.085 [0.078, 0.091] | n/a / 21 µs |

**Interpretation:**
- **Correlations matter, and more so on the merge.** Treating X and Z pieces of Y and hook errors independently (MWPM, UF, window) leaves accuracy on the table. At d = 5, correlated matching cuts the LER by ~25% on memory and ~33% on the merge, for ~3× the decode time.
  - At p = 0.3% the memory gain is similar: 0.0024 vs 0.0033.
  - At d = 3 the gain is invisible, consistent with the few correlated error configurations that matter at d = 3.
- **BP+OSD.** BP+OSD uses the full hypergraph, so it also captures correlations.
  - It is the most accurate decoder at d = 3, about 20% below MWPM on the merge.
  - At d = 5 it is statistically tied with correlated matching on memory and between MWPM and correlated matching on the merge.
  - It costs ~165 ms per shot on the d = 5 merge, about 10⁴× MWPM. This is impractical for real-time decoding, and it limited the statistics (≥200 errors per point).
- **Own union-find ≈ MWPM** everywhere, within error bars. That is the expected quality for weighted UF.
- **Windowing is free here.** The (2d, d) window matches full-graph MWPM, at about 2× the cost of a single full-graph call.

## Comparison with published work

The detailed comparison, with quotes, section pointers and full references, is the chapter "Comparison with the literature" of [figures/diagrams/explanation/diagrams_explained.pdf](figures/diagrams/explanation/diagrams_explained.pdf). In short:

| quantity | published | here | verdict |
|---|---|---|---|
| MWPM threshold, rotated memory | 0.70% (uniform circuit noise, Tan et al. arXiv:2209.09219); 0.817% (reset/measurement flips 2p/3, Higgott et al. PRX 13, 031007) | crossings 0.63–0.76% | consistent |
| weighted UF vs MWPM | 0.795% vs 0.817% threshold (Higgott et al.), i.e. an expected LER ratio of ≈1.06–1.11 at d=3–7 | mean LER ratio 1.01 / 1.10 / 1.06 | consistent |
| correlated matching | Λ(3→5) improved ≈2× at p≈1e-4 (Fowler arXiv:1310.0863) | 1.24× → 1.46× as p goes 0.7% → 0.3% | consistent trend |
| BP-based decoding | belief-matching 0.94% vs 0.82%, which predicts ≈0.66× LER at d=5 | BP+OSD 0.68× (memory, d=5, p=0.5%) | consistent (different BP decoder) |
| MWPM speed | < 1 µs/round, d=17, p=0.1% (sparse blossom, Quantum 9, 1600) | 0.3–0.4 µs/round | consistent |
| sliding window | n_buf = n_com = d: no loss (Skoric et al. Nat. Commun. 14, 7040) | (2d, d): no loss; small buffers up to 2.8× worse | consistent |
| ZZ merge | outcome = product of new ZZ stabilizers over d cycles (Litinski, Quantum 3, 128); Crumble's "Surgery (MZZ)" reference circuit | same construction, checked structurally | consistent |
| time-like failures | exponentially suppressed in merge rounds d_m (Chamberland & Campbell arXiv:2109.02746) | ZZ-only failures 1.25% → 0.62% for d=3→5 | consistent |

## Issues found along the way

- **BP+OSD min-sum failures.** With min-sum BP (scaling 0.625), BP converged to a valid but wrong weight-5 solution on about 0.7% of single faults of the d = 3 merge DEM. Because BP had converged, OSD never ran. Product-sum BP has no such failures in 1000 sampled faults, so it is the default. The acceptance test was not relaxed.
- **Sinter results file in M5.** The first M5 run collected every decoder into a single resume file and concatenated the stats each call returned, which duplicated rows in the summary table. Stats are now read back from that file, which merges rows of the same task. The underlying samples were unaffected. Sinter's parallel workers also overshoot `max_errors`, so some points have about 2× the nominal number of errors.
- **Rootless Docker.** Running as a non-root container user broke writes to the mounted repo. On rootless Docker, container root maps to the host user, so the container runs as root.

## What this does not show

See the limitations section of [INSTRUCTION.md](INSTRUCTION.md). In short:
- Only one merge type (ZZ), with fixed d rounds per phase, and only d ≤ 5.
- The noise model is idealized.
- The union-find speed reflects Python, not the algorithm.
- The window decoder is sequential, with c = w//2 only.
- BP+OSD parameters were not tuned.
- Differences below about 10% are generally not resolved by these statistics.
