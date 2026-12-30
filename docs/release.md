# Before a release

What is still to do before the first public release, and the steps of every release. Nothing here is done without the owner's word.

## Only the owner can decide or do

- [ ] A maintainer address in `r/DESCRIPTION`. CRAN prints it and sends its mail there; now it is a placeholder.
- [ ] Make the repository public. All links in the packages point to it and work only then.
- [ ] The website: `https://dshkol.github.io/geoseam/` is in `r/DESCRIPTION` and `r/_pkgdown.yml`. Turn on GitHub Pages, or change both.
- [ ] Submit to CRAN, and answer the mail that confirms it.
- [ ] Reserve the name on PyPI, and let the workflow publish there.

## Before the repository becomes public

- [ ] Remove the merged branches from GitHub.
- [ ] `AGENTS.md` and `CLAUDE.md`: keep, or take out. The website would show those in `r/`, so remove them before it is built.

## Every release

1. The same new number in `r/DESCRIPTION`, `python/src/geoseam/_version.py` and `CITATION.cff`, and an entry in `r/NEWS.md`.
2. `sh tools/check.sh` passes, and so do the runs `check` and `wheels` on GitHub.
3. `Rscript -e 'devtools::document(); devtools::build_readme(); spelling::spell_check_package(vignettes = TRUE); pkgdown::check_pkgdown()'` in `r/`.
4. Once public: `urlchecker::url_check("r")`, and the checks of CRAN's own machines, `devtools::check_win_devel("r")` and `check_mac_release("r")`.
5. If the search changed: the benchmark in `study/`, in a new folder of `study/results/`.
6. A tag for both packages, `v0.5.1`.
7. Install from the public address on a computer that has never had it, in R and in Python.
