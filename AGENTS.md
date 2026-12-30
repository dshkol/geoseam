# AGENTS.md

For agents working in this repository. `design/repository.md` has the arrangement; `design/r-package.md` has the rules for the R package, `design/python-design.md` those for Python.

- Nothing is submitted to CRAN or uploaded to PyPI without the owner's word. The steps of a release are in `design/release.md`.
- `docs/` is the website, built by pkgdown from `r/`. Do not edit it by hand.
- Edit the solver only in `core/`, then run `sh tools/sync-core.sh`. Never edit `r/src/` (except `glue.cpp`) or `python/core/`.
- Before a merge: `sh tools/check.sh`. Choose a Python with `PYTHON=...`.
- The tag `v0.1.0` and everything in `study/results/` stay as they are. Results are of `v0.1.0` unless they say otherwise; those of 0.2.0 are in `study/results/0.2.0/`.
- A change to the search changes `design/algorithm.md` in the same commit. A change to what a package promises changes `design/library-design.md`.
- The two packages give the same regions for the same seed. A change to neighbours, seams, links, prices or scaling in one is made in the other too; `tools/against_r.py` compares them.
- Python: `ruff check` and `ruff format` in `python/`. `_core.cpp` is the only file there that knows the core.
