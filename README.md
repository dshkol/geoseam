# geoSEAM

Divides places on a map into connected regions that are as alike inside as possible. You choose the number of regions, and can set limits on the total weight of each, such as a minimum population.

The name is the search: **s**plit, **e**xchange, **a**nneal, **m**erge.

## Install

You need a C++17 compiler, zlib and Python 3.10 or later. Tested on macOS with Apple silicon; Linux has not been tried yet.

```sh
git clone --branch v2 https://github.com/dshkol/geoseam
cd geoseam
pip install .
```

## Use

```python
import geoseam

labels = geoseam.regions(X, neighbours, k=12)
geoseam.cost(X, labels)         # variation left inside regions, % of all there is
geoseam.cost(X_again, labels)   # the same regions, judged on a second measurement of the same places
```

`X` has one row per place and one column per variable. `neighbours` can be pairs of row numbers, a square matrix, a libpysal `W`, or a list of each row's neighbours. Columns are given equal spread unless you pass `standardize=False`.

Use zero-based row numbers in Python. Square arrays and square nested lists are adjacency matrices, including 2 by 2. For exactly as many pairs as places use a two-column NumPy array (for two places give the single undirected edge once). For neighbour lists with exactly two neighbours per row use a dict keyed by row number. Keep matrix rows and columns in the same order as X. In R give a list of one-based neighbour vectors.

Supply finite observations without masked entries. Rescale nonzero observations outside 1e−100 to 1e100 before use. Weights and limits must be nonnegative and at most 1e100. Both interfaces check the returned region count, connectivity and totals. Failure to find a valid map within the budget does not prove one is impossible.

With a minimum population, and somewhere between 8 and 15 regions:

```python
labels = geoseam.regions(X, neighbours, k=(8, 15), weights=population, lower=50_000)
```

From R, with neighbours from `spdep::poly2nb` (build the solver first with `sh src/build.sh`):

```r
source("r/geoseam.R")
labels <- geoseam(X, nb, k = 12)
geoseam_cost(X, labels)
```

The search uses a wall-clock budget of 5 seconds plus 5 for every 1,000 places unless you set `seconds` (minimum 0.3). Individual operations can overrun this budget. The same seed can therefore give a slightly different answer each time.

## How it searches

It starts from random connected regions and improves them by simulated annealing, with three kinds of change:

- **Exchange:** one place moves to a neighbouring region.
- **Merge:** two neighbouring regions become one.
- **Split:** one region is cut in two, at the best edge of a random spanning tree that favours links between similar places.

The number of regions may be off by one during the search, at a price; the answer always has the number you asked for. Several searches are run, and their answers are then combined. On the real maps, combining added little once splits and merges were in place, and splits and merges added little once answers were combined. Without both, most of the lead below is lost.

The full description, meant to be enough to rebuild it from, is in [docs/algorithm.md](docs/algorithm.md).

## Results for the frozen v0.1.0 solver

The v2 branch keeps two-parent recombination and removes the global region pool. The following results apply to the original solver. Relative reductions are computed per task against each rival and averaged within maps first.

On 18 real maps of 160 to 10,849 places, each measured twice. Regions were made from one measurement and scored on the other, with equal time for every method. The solver was frozen and the pass mark written down before the first run.

| geoSEAM against | Less variation left inside regions | Maps where geoSEAM is ahead |
|---|--:|--:|
| AZP annealing started from REDCAP, the strongest established variant run | 8% [5, 12] | 17 of 18 |
| Ward with contiguity | 12% [8, 15] | 17 of 18 |
| SKATER | 21% [15, 27] | 17 of 18 |

Brackets are 95% intervals from resampling maps. The one loss, deaths in European districts, is the noisiest map. [results/](results/README.md) has every map, the rivals added later, and the limits of the test.

## When to use something else

A lower cost does not show that a region is real. On generated maps with distinct regions hidden under noise, Ward's method agreed better with the true regions than geoSEAM did, and longer searches agreed less. Use geoSEAM to **design** regions. To **discover** regions that may exist in noisy data, use Ward's method or a statistical model with a noise term.

## What is borrowed

None of the parts is new.

- Merging two regions and splitting them along a spanning tree: ReCom, from redistricting (DeFord, Duchin and Solomon 2021, [doi:10.1162/99608f92.eb30390f](https://doi.org/10.1162/99608f92.eb30390f)). Martínez-Bernabeu, Flórez-Revuelta and Casado-Díaz (2012) merge and split labour market areas, and combine whole regions of two solutions.
- Overlaying two solutions and searching on the pieces: KaFFPaE, from graph partitioning (Sanders and Schulz 2012).
- Annealing with one place moved at a time: AZP (Openshaw 1977; Openshaw and Rao 1995).

## Formalizing it

Everything here is an experiment, not a proof. If you want to analyse the method, extend it or write it up, please do. See [src/](src) for the solver. [Maps](maps/README.md) and the [benchmark](benchmark/run.py) provide a smaller comparison with different timing and seeds.

## Who made it

Dmitry Shkolnik directed the project, set its aims and chose the name. Claude wrote the original code under that direction. OpenAI Codex reviewed and revised it for v2.
