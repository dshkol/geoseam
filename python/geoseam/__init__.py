"""geoSEAM: connected regions of similar places, by Split, Exchange, Anneal, Merge.

    labels = geoseam.regions(X, neighbours, k=12)
    geoseam.cost(X, labels)          # variation left inside regions, % of all there is
    geoseam.cost(X_again, labels)    # the same regions judged on a second measurement of the same places
"""
from __future__ import annotations
import json, os, subprocess, tempfile
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, issparse
from scipy.sparse.csgraph import connected_components

__all__ = ["regions", "cost", "check", "edges_of"]
__version__ = "0.1.0"


def _binary() -> str:
    b = os.environ.get("GEOSEAM_BIN") or str(Path(__file__).with_name("geoseam-solver"))
    if not Path(b).is_file():
        raise RuntimeError(f"the compiled solver is not at {b}; reinstall the package, or build it with src/build.sh and set GEOSEAM_BIN")
    return b


def _unmasked(value):
    if np.ma.isMaskedArray(value) and np.ma.getmaskarray(value).any():
        raise ValueError("masked entries must be filled or removed")
    return value


def _columns(X, standardize: bool) -> np.ndarray:
    X = np.asarray(_unmasked(X), dtype=float)
    X = X[:, None] if X.ndim == 1 else X
    if X.ndim != 2 or X.size == 0:
        raise ValueError("X must have one row per place and one column per variable")
    if not np.isfinite(X).all():
        raise ValueError("X has missing or infinite values; fill them or leave those places out first")
    if np.any((abs(X) > 1e100) | ((X != 0) & (abs(X) < 1e-100))):
        raise ValueError("rescale extreme values in X before use")
    constant = (X == X[0]).all(axis=0)
    X = X - X.mean(0)
    X[:, constant] = 0
    if standardize:
        s = X.std(0)
        X = X / np.where(s > 0, s, 1)
    return X


def edges_of(neighbours, n: int) -> np.ndarray:
    """Pairs of neighbours, each once, as an m x 2 array of row numbers.

    Takes an m x 2 array of pairs, a square matrix (dense or scipy sparse, non-zero means neighbours),
    a libpysal W, or a list or dict giving each row's neighbours."""
    _unmasked(neighbours)
    if hasattr(neighbours, "columns") and hasattr(neighbours, "to_numpy"):
        if not neighbours.index.equals(neighbours.columns) or not neighbours.index.is_unique:
            raise ValueError("use a square matrix with matching unique row and column IDs in X order")
        neighbours = neighbours.to_numpy()
    if isinstance(neighbours, (list, tuple)):
        widths = {len(_unmasked(row)) for row in neighbours}
        if len(neighbours) == n and widths == {n}:
            neighbours = np.asarray(neighbours)
        elif widths == {2}:
            if len(neighbours) == n:
                raise ValueError("ambiguous pairs: use an array of edges or a dict of neighbours")
            neighbours = np.asarray(neighbours)
    if hasattr(neighbours, "neighbors") and hasattr(neighbours, "id_order"):      # libpysal W
        at = {name: i for i, name in enumerate(neighbours.id_order)}
        if len(at) != n:
            raise ValueError("id_order must contain one distinct ID per place")
        pairs = [(at[a], at[b]) for a, bs in neighbours.neighbors.items() for b in bs]
    elif issparse(neighbours):
        if neighbours.shape != (n, n):
            raise ValueError(f"the neighbour matrix is {neighbours.shape}, for {n} places")
        m = neighbours.tocoo(copy=True)
        m.sum_duplicates()
        if not np.isfinite(m.data).all():
            raise ValueError("nonfinite adjacency")
        keep = m.data != 0; pairs = np.column_stack([m.row[keep], m.col[keep]])
    elif isinstance(neighbours, dict):
        pairs = [(a, b) for a, bs in neighbours.items() for b in bs]
    elif isinstance(neighbours, np.ndarray) and neighbours.ndim == 2 and neighbours.shape[1] == 2 and neighbours.shape != (n, n):
        pairs = neighbours
    elif isinstance(neighbours, np.ndarray) and neighbours.shape == (n, n):
        if neighbours.dtype.kind not in "biuf" or not np.isfinite(neighbours).all():
            raise ValueError("adjacency must be finite and numeric")
        pairs = np.argwhere(neighbours != 0)
    elif not isinstance(neighbours, np.ndarray) and len(neighbours) == n:
        pairs = [(a, b) for a, bs in enumerate(neighbours) for b in bs]
    else:
        raise ValueError("neighbours must be an m x 2 array of pairs, a square matrix, a libpysal W, or each row's neighbours")
    if not len(pairs):
        return np.empty((0, 2), dtype=np.int64)
    if isinstance(pairs, list) and any(isinstance(x, (bool, np.bool_)) for row in pairs for x in row):
        raise ValueError("boolean flags belong in a square adjacency matrix")
    raw = np.asarray(pairs)
    if raw.dtype.kind not in "iuf" or not np.isfinite(raw).all() or (raw != np.floor(raw)).any():
        raise ValueError("neighbours must be integer row numbers")
    e = raw.astype(np.int64)
    if len(e) and (e.min() < 0 or e.max() >= n):
        raise ValueError(f"neighbours must be row numbers from 0 to {n - 1}")
    e = e[e[:, 0] != e[:, 1]]
    return np.unique(np.sort(e, axis=1), axis=0)


def _pieces(e: np.ndarray, n: int) -> tuple[int, np.ndarray]:
    return connected_components(coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(n, n)), directed=False)


def cost(X, labels, standardize: bool = True) -> float:
    """Variation left inside regions, as a percentage of all the variation in X. Lower is better."""
    X = _columns(X, standardize); _, g = np.unique(np.asarray(labels), return_inverse=True)
    if len(g) != len(X):
        raise ValueError(f"{len(g)} labels for {len(X)} places")
    size = np.bincount(g); means = np.column_stack([np.bincount(g, weights=c) / size for c in X.T])
    total = (X ** 2).sum()
    return 100 * float(((X - means[g]) ** 2).sum() / total) if total > 0 else 0.0


def check(neighbours, labels, k=None, weights=None, lower=None, upper=None) -> list[str]:
    """What is wrong with a set of regions; an empty list if nothing is."""
    labels = np.asarray(labels); n = len(labels); e = edges_of(neighbours, n); _, g = np.unique(labels, return_inverse=True); m = g.max() + 1; bad = []
    lo, hi = (1, n) if k is None else (k, k) if np.isscalar(k) else k
    if not lo <= m <= (n if hi is None else hi):
        bad.append(f"{m} regions where {k} were asked for")
    if _pieces(e[g[e[:, 0]] == g[e[:, 1]]], n)[0] != m:
        bad.append("a region is in more than one piece")
    w = np.bincount(g, weights=np.ones(n) if weights is None else np.asarray(weights, float))
    if lower is not None and (w < lower * (1 - 1e-9)).any():
        bad.append(f"a region is under the lower limit: {w.min():g} against {lower:g}")
    if upper is not None and (w > upper * (1 + 1e-9)).any():
        bad.append(f"a region is over the upper limit: {w.max():g} against {upper:g}")
    return bad


def regions(X, neighbours, k, weights=None, lower=None, upper=None, seconds=None, seed=0, standardize: bool = True) -> np.ndarray:
    """Divide places into k connected regions, as alike inside as possible.

    X            one row per place, one column per variable, nothing missing
    neighbours   see edges_of; the places must form one connected map
    k            the number of regions, or (fewest, most)
    weights      one number per place, such as population; 1 if left out
    lower, upper limits on the total weight of each region
    seconds      how long to search; 5 plus 5 per 1,000 places if left out. More is not always better: see README.md
    seed         the search also stops by the clock, so the same seed can give a slightly different answer
    standardize  give every column the same spread first

    Returns an array of region numbers, 0 to k - 1. Raises RuntimeError if no valid answer was found."""
    X = _columns(X, standardize); n = len(X); e = edges_of(neighbours, n)
    pieces = _pieces(e, n)[0]
    if pieces > 1:
        raise ValueError(f"the map is in {pieces} separate pieces; link them or run each on its own")
    lo, hi = (k, k) if np.isscalar(k) else k
    if not (1 <= lo <= (n if hi is None else hi) <= n):
        raise ValueError(f"cannot make {k} regions from {n} places")
    if any(v is not None and (isinstance(v, (bool, np.bool_)) or int(v) != v) for v in (lo, hi)):
        raise ValueError("k must contain whole numbers")
    lower = None if lower is None else float(lower)
    upper = None if upper is None else float(upper)
    if any(v is not None and not 0 <= v <= 1e100 for v in (lower, upper)) or (
            lower is not None and upper is not None and lower > upper):
        raise ValueError("invalid weight limits")
    w = np.ones(n) if weights is None else np.asarray(_unmasked(weights), dtype=float)
    if w.shape != (n,) or not np.isfinite(w).all() or (w < 0).any() or (w > 1e100).any():
        raise ValueError("weights must be one number per place, none negative or missing")
    total = w.sum()
    if upper is not None:
        largest = int(w.argmax())
        if w[largest] > upper * (1 + 1e-9):
            raise RuntimeError(f"no valid regions: place {largest} weighs {w[largest]:g}, above {upper:g}")
        if total > (n if hi is None else hi) * upper * (1 + 1e-9):
            raise RuntimeError(f"no valid regions: total weight {total:g} exceeds available capacity")
    if lower is not None and total < lo * lower * (1 - 1e-9):
        raise RuntimeError(f"no valid regions: total weight {total:g} cannot supply {lo} regions of {lower:g}")
    seconds = 5 + 5 * n / 1000 if seconds is None else float(seconds)
    if not np.isfinite(seconds) or seconds < 0.3:
        raise ValueError("seconds must be at least 0.3")
    task = {"problem": {"k": int(lo) if lo == hi else [int(lo), None if hi is None else int(hi)], "lower": lower, "upper": upper},
            "instance": {"n": n, "edges": e.tolist(), "x": X.tolist(), "w": w.tolist()}}
    with tempfile.TemporaryDirectory() as d:
        t, o = Path(d) / "task.json", Path(d) / "labels.json"; t.write_text(json.dumps(task))
        r = subprocess.run([_binary(), "--method", "evolve", "--task", str(t), "--out", str(o), "--seed", str(int(seed)), "--deadline", str(seconds)], capture_output=True, text=True, timeout=seconds * 3 + 60)
        if r.returncode or not o.exists():
            raise RuntimeError(f"no valid regions found in {seconds:g} seconds: {r.stderr.strip()}. With limits on weight, try more time or looser limits")
        g = np.asarray(json.loads(o.read_text()))
    if g.shape != (n,) or g.dtype.kind not in "iu":
        raise RuntimeError("expected one integer region label per place")
    g = np.unique(g, return_inverse=True)[1]
    bad = check(e, g, k, w, lower, upper)
    if bad:
        raise RuntimeError("the solver returned an invalid answer, which is a bug: " + "; ".join(bad))
    return g
