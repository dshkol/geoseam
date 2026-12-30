# Releases

## Every release

1. The same new number in `r/DESCRIPTION`, `python/src/geoseam/_version.py` and `CITATION.cff`, and an entry in `r/NEWS.md`.
2. In `r/`: `Rscript -e 'devtools::document(); devtools::build_readme(); spelling::spell_check_package(vignettes = TRUE); urlchecker::url_check()'`.
3. `sh tools/check.sh` passes, and so does the run `check` on GitHub.
4. If the search changed: the benchmark in `study/`, in a new folder of `study/results/`.
5. The website: `Rscript -e 'pkgdown::build_site()'` in `r/`, which writes `docs/`. GitHub Pages serves it from `main`.
6. A tag for both packages, such as `v0.2.0`. It starts the run `wheels`, which builds the Python package for each system and keeps the files with the run.
7. Install from the public address in an empty library, in R and in Python.

## Not done yet

- [ ] CRAN: `devtools::check_win_devel()` and `check_mac_release()`, then submit. The maintainer confirms by mail.
- [ ] PyPI: the name, and letting the workflow publish there.
