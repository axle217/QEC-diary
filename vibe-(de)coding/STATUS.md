# STATUS

Run everything from `vibe-(de)coding/` via `docker compose run --rm dev <cmd>` (or `make <target>`).

| Milestone | State | Tag |
|---|---|---|
| M0 env | DONE (2/2 tests) | decoder-m0-done |
| M1 baseline | DONE (7/7 tests) | decoder-m1-done |
| M2 union-find | TODO | |
| M3 lattice surgery | TODO | |
| M4 windowed decoding | TODO | |
| M5 comparison + write-up | TODO | |

## Notes
- Image: python:3.12-slim + build-essential/cmake/git/pkg-config; all packages from prebuilt wheels, pinned in `requirements.lock`.
- tqec 0.2.0 installs, but is NOT used (pulls Sphinx/pyzx etc.); M3 merge circuit is hand-built.
- Docker is rootless here: container root == host uid, so compose has no `user:` override.
- M1 (2M shots / 1000 errors cap): crossings p*(3,5)=0.63%, p*(5,7)=0.76%, p*(3,7)=0.71%. LER is per shot (d rounds). `figures/m1_threshold.png`, `figures/m1_stats.csv`.
- Logs go to `logs/` (gitignored).

## Next step
M2: union-find decoder on graphlike DEM + sinter wrapper.
