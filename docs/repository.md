# How the repository is arranged

One repository holds the solver and both packages, because both hold the same solver. A change to the solver, the two packages that carry it and the description of it go in together, and cannot drift apart. Both packages are called `geoseam`.

| Folder | What is in it |
|---|---|
| `core/` | The C++ solver: `src/`, a command line in `cli/`, and its own `tests/`. The only place to edit the solver |
| `r/` | The R package |
| `python/` | The Python package |
| `docs/` | [algorithm.md](algorithm.md), enough to rebuild the solver from; [library-design.md](library-design.md), what the packages promise; this file |
| `study/` | The test of `v0.1.0` on 18 real maps: scripts for the maps, the benchmark, the results |
| `tools/` | `sync-core.sh` and `check.sh` |

Exploration stays out: ideas, trials and the record of who decided what are in the separate lab repository. A thing comes here once it has been tested and chosen.

## The solver is copied, not linked

R and Python each build a package from its own folder, without the rest of the repository. So `r/src/` and `python/core/` hold copies of `core/`. After a change to `core/`, run `sh tools/sync-core.sh`; a test fails while a copy is out of date.

## Checks

`sh tools/check.sh` runs the tests of the core, the tests of the installed Python package and `R CMD check`, side by side, in under a minute on the lab machine. Run it before every merge into `main`.

GitHub runs the same on Linux and Windows after each push to `main` and on pull requests (`.github/workflows/check.yml`), except the Python package on Windows, which waits for the package to call the core directly. This uses the account's Actions minutes.

## Versions

- Both packages have the same version number, in `r/DESCRIPTION` and `python/geoseam/_version.py`; a test compares them. The same number means the same solver.
- A release is one tag for both, `v0.4.0`. If only one package changed, the other is raised with it.
- A change that gives different regions for the same seed raises the middle number, and says so in the notes.
- `r/NEWS.md` has the changes to R. Python gets its own notes with its first release on the new core.
- `v0.1.0` is the solver that was tested on real maps, and is never moved.

## Branches

`main` always passes the checks. Work is done on short branches and merged.
