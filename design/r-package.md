# Working on the R package

For whoever changes `r/`, people and agents. Commands and paths start from that folder.

## Constraints
- The owner's rules: "maximize compatibilty with sf+tidy workflows", and be friendly to people who use base R or data.table. When in doubt, do what sf and dplyr users expect, and test the same with names in quotes (`test-plain.R`).
- `../design/library-design.md` is the specification. Behaviour it fixes has a test; change both together.
- R floor 4.1: `|>` and `\()` are allowed, `_` is not. The C++ is C++14, so that no standard needs to be named in DESCRIPTION.
- Imports: cli, generics, Rcpp, rlang, sf, tibble, tidyselect, all of which sf and tidyverse users have. Do not add any. data.table, dplyr and ggplot2 stay in Suggests, for tests, examples and vignettes. The data come from `data-raw/philadelphia.R`.
- The website is built from here into `../docs`. The steps of a release are in `../design/release.md`.

## The core
- `src/*.h` and `src/geoseam.cpp` are copies of `../core/src`, because the package must build alone. Never edit them here: edit `../core/src`, run `sh ../tools/sync-core.sh`, and `../core/tests/test_core.py` checks that they are equal.
- `src/glue.cpp` is the only file that includes Rcpp. Exports use `rng = false`: with the default, Rcpp writes `.Random.seed` on every call, and a call with a seed must leave R's generator alone.
- Interrupts: the core asks a callback, which runs `R_CheckUserInterrupt()` under `R_ToplevelExec()` so that no longjmp crosses C++ frames.
- Changing a weight in `src/meter.h` changes every answer for a given seed and effort. Say so in NEWS.

## Conventions
- Tidyverse style, because the package lives in tidy pipelines: `<-`, `|>`, `$`, snake_case, `pkg::fun()`. Only `%||%` and `enquo` are imported from rlang.
- Errors through `stop_geoseam()`, which gives every one a class `geoseam_error_<what>` and reports the user's call. Messages and warnings have classes too. Tests match the class; wording only where the wording is the point, such as row numbers.
- Say what is wrong in the user's terms (`min_size`, `k`, row numbers), then what to do.
- air is not installed on the owner's machine, so formatting is by hand: two spaces, lines up to about 120.

## Commands
- Tests: `Rscript -e 'devtools::test()'`, one file: `devtools::test(filter = '^seam')`
- Documents: `Rscript -e 'devtools::document()'`. After a change in `glue.cpp`, first `Rcpp::compileAttributes()`.
- Check: `R CMD build . && R CMD check --as-cran geoseam_*.tar.gz`, in a temporary folder.
- The line rule against real county lines: `Rscript tools/check-lines.R <tracts.geojson>`

## Generated, do not edit
`NAMESPACE`, `man/`, `R/RcppExports.R`, `src/RcppExports.cpp`, `src/` copies of the core.

## Validation
- The solver is a method of its own (see `../design/algorithm.md`), so there is no oracle. The evidence is: every answer listed on small maps, costs worked out from the definition, repeatability, and a comparison with an earlier build. The first three run in `../core/tests` and here.
- "Variance explained", "border complexity", "sprawl" and `tidy()` totals are recomputed in tests from their definitions.

## Pitfalls
- Topology is worked out with the CRS taken off, so that the answer does not depend on `sf_use_s2()`. With s2 on, sf refuses many real layers as invalid, and with it off it prints a message each time. Lengths alone go through s2, which is switched on for that call and put back.
- `augment()` rebuilds the attributes by hand. `$<-` methods for sf, grouped and other classes may reorder or recompute what they are given.
- sf's `agr` names leave out the active geometry column and possibly others: copy them, do not derive them from `names(data)`.
- `segments_between()` shifts all inner points by a millionth of the map's size. Without it, a line exactly through the centres of a grid marks both sides of the column and the pairs within it.
- `st_intersects(x, y)` prepares and indexes `x`. Put the layer with the long lines first.
- `pick(everything())` in a mutate on sf data contains the geometry; `as_values()` drops all sfc columns.
- Without `devtools::clean_dll()`, `R CMD INSTALL .` reuses the unoptimised objects of `devtools::load_all()`. Build the tarball when timing anything.
