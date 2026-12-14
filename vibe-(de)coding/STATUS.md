# STATUS

Run everything from `vibe-(de)coding/` via `docker compose run --rm dev <cmd>` (or `make <target>`).

| Milestone | State | Tag |
|---|---|---|
| M0 env | DONE (2/2 tests) | decoder-m0-done |
| M1 baseline | TODO | |
| M2 union-find | TODO | |
| M3 lattice surgery | TODO | |
| M4 windowed decoding | TODO | |
| M5 comparison + write-up | TODO | |

## Notes
- Image: python:3.12-slim + build-essential/cmake/git/pkg-config; all packages from prebuilt wheels, pinned in `requirements.lock`.
- tqec 0.2.0 installs, but is NOT used (pulls Sphinx/pyzx etc.); M3 merge circuit is hand-built.
- Logs go to `logs/` (gitignored).

## Next step
M1: memory-experiment harness + threshold plot.
