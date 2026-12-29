# AGENTS.md

For agents working in this repository. `docs/repository.md` has the arrangement; `r/AGENTS.md` has the rules for the R package.

- Private for now: nothing is published, uploaded or sent to outside check services.
- Edit the solver only in `core/`, then run `sh tools/sync-core.sh`. Never edit `r/src/` (except `glue.cpp`) or `python/core/`.
- Before a merge: `sh tools/check.sh`. Choose a Python with `PYTHON=...`.
- The tag `v0.1.0` and everything in `study/results/` stay as they are. Results are of `v0.1.0` unless they say otherwise.
- A change to the search changes `docs/algorithm.md` in the same commit. A change to what a package promises changes `docs/library-design.md`.
