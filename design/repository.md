# How the repository is arranged

One repository holds the solver and both packages, because both hold the same solver. A change to the solver, the two packages that carry it and the description of it go in together, and cannot drift apart. Both packages are called `geoseam`.

| Folder | What is in it |
|---|---|
| `core/` | The C++ solver: `src/`, a command line in `cli/`, and its own `tests/`. The only place to edit the solver |
| `r/` | The R package |
| `python/` | The Python package |
| `design/` | [algorithm.md](algorithm.md), enough to rebuild the solver from; [library-design.md](library-design.md), what the packages promise; [python-design.md](python-design.md), what is particular to Python; [r-package.md](r-package.md), rules and pitfalls of the R code; [speed.md](speed.md), how it was made faster; [release.md](release.md), the steps of a release; this file |
| `docs/` | The website of the R package, built by pkgdown. Generated: do not edit |
| `study/` | The tests on 18 real maps: scripts for the maps, the benchmark, the results; and in `speed/` how long a call takes |
| `tools/` | `sync-core.sh`, `check.sh`, and `against_r.py`, which compares the two packages |

Exploration stays out: ideas, trials and the record of who decided what are kept in a separate repository. A thing comes here once it has been tested and chosen.

## The solver is copied, not linked

R and Python each build a package from its own folder, without the rest of the repository. So `r/src/` and `python/core/src/` hold copies of `core/src/`. One file in each package calls it: `r/src/glue.cpp` and `python/src/geoseam/_core.cpp`. The command line is not copied; it is for the benchmark. After a change to `core/`, run `sh tools/sync-core.sh`; a test fails while a copy is out of date.

## Checks

`sh tools/check.sh` runs the tests of the core and the command line, the tests of the Python package and `R CMD check`, side by side, and then compares the regions of the two packages on generated maps. It takes about a minute on an Apple M4 Pro. Run it before every merge into `main`.

- The Python package is built the way others get it: the source archive first, then a wheel from that archive alone.
- Nothing is downloaded. What Python needs is in `python/pyproject.toml`, under `[build-system]`, the dependencies and the group `test`; the script says what is missing.
- `python tools/against_r.py tracts.gpkg --variables ... --group ... --weight ...` makes the comparison on a real map.

GitHub runs the same on Linux and Windows after each push to `main` and on pull requests (`.github/workflows/check.yml`), without the comparison, and the Python package once more with the oldest versions it allows.

## Versions

- Both packages have the same version number, in `r/DESCRIPTION` and `python/src/geoseam/_version.py`; a test compares them. The same number means the same solver.
- A release is one tag for both, such as `v0.2.0`. If only one package changed, the other is raised with it.
- A change that gives different regions for the same seed raises the middle number, and says so in the notes.
- `r/NEWS.md` has the changes to R. Python follows the same numbers.
- `v0.1.0` is the solver that was first tested on real maps, before there were packages. It is never moved. The first release is `v0.2.0`.
- During development the packages carried the numbers 0.3.0 to 0.5.1, which some commits and notes still name. They were never released.

## Branches

`main` always passes the checks. Work is done on short branches and merged.
