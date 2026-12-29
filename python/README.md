# geoseam for Python

Divides places on a map into connected regions that are as alike inside as possible.

```python
import geoseam

labels = geoseam.regions(X, neighbours, k=12)
geoseam.cost(X, labels)         # variation left inside regions, % of all there is
geoseam.cost(X_again, labels)   # the same regions, judged on a second measurement of the same places
```

`X` has one row per place and one column per variable. `neighbours` can be pairs of row numbers, a square matrix, a libpysal `W`, a dict keyed by row number, or a list of each row's neighbours. Columns are given equal spread unless you pass `standardize=False`. Square arrays and square nested lists are treated as adjacency matrices (including 2 by 2). For a plain list of exactly *n* edge pairs pass a two-column NumPy array; for a 2-regular neighbour list pass a dict. Masked arrays, non-finite values, and DataFrames are rejected. Inputs are checked, and so are the region count, connections and weight limits of the answer.

With a minimum population, and somewhere between 8 and 15 regions:

```python
labels = geoseam.regions(X, neighbours, k=(8, 15), weights=population, lower=50_000)
```

[examples/quickstart.py](examples/quickstart.py) runs as it is.

## Not here yet

Compactness, seams and repeatable answers (`effort`) are in the C++ core and in the R package, but not in this one, which still runs the solver as a separate program. The next step is to call the core directly.
