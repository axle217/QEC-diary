# STATUS

Run everything from `vibe-(de)coding/` via `docker compose run --rm dev <cmd>` (or `make <target>`).

| Milestone | State | Tag |
|---|---|---|
| M0 env | DONE (2/2 tests) | decoder-m0-done |
| M1 baseline | DONE (7/7 tests) | decoder-m1-done |
| M2 union-find | DONE (12/12 tests) | decoder-m2-done |
| M3 lattice surgery | DONE (17/17 tests) | decoder-m3-done |
| M4 windowed decoding | DONE (9/9 tests) | decoder-m4-done |
| M5 comparison + write-up | DONE (3/3 tests; full suite 50/50) | decoder-m5-done |

## Notes
- Image: python:3.12-slim + build-essential/cmake/git/pkg-config; all packages from prebuilt wheels, pinned in `requirements.lock`.
- tqec 0.2.0 installs, but is NOT used (pulls Sphinx/pyzx etc.); M3 merge circuit is hand-built.
- Docker is rootless here: container root == host uid, so compose has no `user:` override.
- M1 (2M shots / 1000 errors cap): crossings p*(3,5)=0.63%, p*(5,7)=0.76%, p*(3,7)=0.71%. LER is per shot (d rounds). `figures/m1_threshold.png`, `figures/m1_stats.csv`.
- M2: pure-Python weighted UF (event-driven growth, half-edge rates, BFS-forest peeling), `^` components split into independent edges. UF/PM LER ratio 0.9-1.33 over d=3,5,7, p=0.3-1.2% (300-error caps). Decode time (1 thread): UF 5/42/200 us vs PM 0.1/0.8/2.6 us per shot at d=3/5/7, p=0.3%. `figures/m2_*`.
- M3: own rotated-code generator (`surgery.py`), validated vs stim's generated circuit (same graphlike distance, LER within stat. error). ZZ merge hand-built: A=[0,d-1], seam x=d in |+>, B=[d+1,2d]; d rounds per phase (separate/merged/split). Observables: Z-basis {ZZ_merge, Z_A, Z_B}; X-basis {X_A X_B}. Graphlike distance = d for d=3,5. Circuits in `circuits/`, layout `figures/m3_layout.png`. tqec not used.
- M4: sliding window in detector time coord (`window.py`), batched via PyMatching fault ids (obs bits + artificial-defect bits). ZZ merge, p=0.5%, c=w//2: d=5 LER ratio window/full = 2.8 (w=2), 1.6 (w=3), 1.28 (w=4), ~1.0-1.1 for w>=5; d=3 all within ~13%. UF on merge: ~1.3x PM at d=3, ~1.0-1.3x at d=5. `figures/m4_*`.
- M5: PM, PM-correlated (sinter built-in), BP+OSD (own sinter wrapper around ldpc.BpOsdDecoder, product-sum BP: min-sum 0.625 failed 0.7% of single faults on merge DEM), UF, window. At p=0.5% d=5 merge: corr-PM 0.057 < BP+OSD 0.070 < PM 0.085 ~ window 0.085 ~ UF 0.090. BP+OSD 164 ms/shot on d=5 merge. `make m5` ~20 min (BP+OSD dominates); `python scripts/m5_compare.py --plot-only` replots from `logs/m5_resume.csv` + `figures/m5_timing.csv`.
- Known issue (fixed): m5 first run appended sinter results from a shared resume file per collect call -> duplicate table rows; stats are now read back with `sinter.read_stats_from_csv_files`. Timings in `m5_timing.csv` were recovered from that run's table (same values).
- Sinter overshoots max_errors with 16 workers (large batches); some points have ~2x nominal errors.
- Verification tests added: UF decodes every single DEM fault exactly (memory d=3,5; merge d=3); UF double-rate growth unit test; `tests/test_mutations.py` confirms deliberate bugs (split without seam MX terms, swapped CNOT orders -> distance 3 at d=5, partial ZZ observable) are caught; a rate-1 UF growth bug was checked by hand to fail 5 tests. No-buffer window (w4c4) LER 0.175 vs 0.105 for w4c2 at d=5, p=0.5%.
- Diagram explanation: `figures/diagrams/explanation/diagrams_explained.tex` (+PDF), tables generated from the .stim files by `scripts/diagram_explanation.py`; `make explanation` regenerates tables, PNGs (throwaway container with cairosvg) and the PDF (host pdflatex). Everything needed to compile is tracked (tex, generated/snippet tex, img/*.png, steps.sh, pdf); only LaTeX byproducts are ignored. `steps.sh` (= `make explanation`) reruns the whole pipeline incl. `scripts/audit_explanation.py` (31 automated checks of the note vs code/diagrams; all pass). Audit found one false claim (CNOT order "same as stim's generator": it is stim's order with x<->y, since stim's patch is transposed) -> fixed in surgery.py comment, RESULTS.md, tex; circuit unaffected.
- Literature comparison: chapter in the diagram-explanation PDF + table in RESULTS.md; inputs from `scripts/compare_references.py` (decodes Crumble's built-in "Surgery (MZZ)" reference circuit and compares it structurally with ours; time-like failure and Λ tables from the committed stats). All comparisons consistent; references verified by reading the papers.
- Logs go to `logs/` (gitignored).

## Next step
All milestones done; nothing blocked. Possible extensions: XX merge, parallel window decoding, compiled UF (C++/numba), BP+OSD parameter sweep, d=7 merge.
