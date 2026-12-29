"""geoSEAM: connected regions of similar places, by Split, Exchange, Anneal, Merge.

    labels = geoseam.regions(X, neighbours, k=12)
    geoseam.cost(X, labels)          # variation left inside regions, % of all there is
    geoseam.cost(X_again, labels)    # the same regions judged on a second measurement of the same places
"""
from __future__ import annotations
import json, math, os, subprocess, tempfile
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, issparse
from scipy.sparse.csgraph import connected_components

__all__ = ["regions", "cost", "check", "edges_of"]
from ._version import __version__


def _binary() -> str:
    b = os.environ.get("GEOSEAM_BIN") or str(Path(__file__).with_name("geoseam-solver"))
    if not Path(b).is_file():
        raise RuntimeError(f"the compiled solver is not at {b}; reinstall the package, or build it with core/cli/build.sh and set GEOSEAM_BIN")
    return b


def _columns(X, standardize: bool) -> np.ndarray:
    if np.ma.isMaskedArray(X):
        raise ValueError("X must not be a masked array; fill missing values or leave those places out first")
    X = np.asarray(X, dtype=float)
    X = X[:, None] if X.ndim == 1 else X
    if X.ndim != 2 or X.size == 0:
        raise ValueError("X must have one row per place and one column per variable")
    if not np.isfinite(X).all():
        raise ValueError("X has missing or infinite values; fill them or leave those places out first")
    out = np.empty_like(X, dtype=float)
    for c in range(X.shape[1]):
        col = X[:, c]
        if col.min() == col.max():
            out[:, c] = 0.0
            continue
        mx = float(np.max(np.abs(col)))
        scaled = col / mx
        centered = scaled - scaled.mean()
        if standardize:
            s = float(np.sqrt(np.mean(centered * centered)))
            out[:, c] = centered / s if s > 0 else 0.0
        else:
            out[:, c] = centered * mx
    return out


def _as_int_index(v, n: int) -> int:
    if isinstance(v, (bool, np.bool_)):
        raise ValueError("neighbour indices must be integers, not booleans")
    if isinstance(v, (int, np.integer)):
        iv = int(v)
    elif isinstance(v, (float, np.floating)):
        raise ValueError("neighbour indices must be integers, not floats")
    else:
        raise ValueError("neighbour indices must be integers")
    if iv < 0 or iv >= n:
        raise ValueError(f"neighbours must be row numbers from 0 to {n - 1}")
    return iv


def _matrix_pairs(mat: np.ndarray, n: int) -> np.ndarray:
    if mat.shape != (n, n):
        raise ValueError(f"the neighbour matrix is {mat.shape}, for {n} places")
    if mat.dtype == object:
        raise ValueError("neighbour matrix must contain numeric or boolean values")
    if np.issubdtype(mat.dtype, np.floating) and not np.isfinite(mat).all():
        raise ValueError("neighbour matrix has missing or infinite values")
    return np.argwhere(mat != 0)


def edges_of(neighbours, n: int) -> np.ndarray:
    """Pairs of neighbours, each once, as an m x 2 array of row numbers.

    Takes an m x 2 array of pairs, a square matrix (dense or scipy sparse, non-zero means neighbours),
    a libpysal W, a dict keyed by row number, or a list of each row's neighbours."""
    if hasattr(neighbours, "neighbors") and hasattr(neighbours, "id_order"):      # libpysal W
        at = {name: i for i, name in enumerate(neighbours.id_order)}
        pairs = [(at[a], at[b]) for a, bs in neighbours.neighbors.items() for b in bs]
    elif issparse(neighbours):
        if neighbours.shape != (n, n):
            raise ValueError(f"the neighbour matrix is {neighbours.shape}, for {n} places")
        m = neighbours.tocoo()
        if not np.isfinite(m.data).all():
            raise ValueError("neighbour matrix has missing or infinite values")
        keep = m.data != 0
        pairs = np.column_stack([m.row[keep], m.col[keep]])
    elif hasattr(neighbours, "columns") and hasattr(neighbours, "index"):
        raise ValueError("pass a NumPy array (.to_numpy()), sparse matrix, dict, or libpysal W instead of a DataFrame")
    elif isinstance(neighbours, dict):
        pairs = [(_as_int_index(a, n), _as_int_index(b, n)) for a, bs in neighbours.items() for b in bs]
    elif isinstance(neighbours, np.ndarray):
        if np.ma.isMaskedArray(neighbours):
            raise ValueError("neighbours must not be a masked array")
        if neighbours.ndim == 2 and neighbours.shape == (n, n):
            pairs = _matrix_pairs(neighbours, n)
        elif neighbours.ndim == 2 and neighbours.shape[1] == 2:
            if neighbours.dtype == bool or not np.issubdtype(neighbours.dtype, np.integer):
                raise ValueError("neighbour edge pairs must be an integer array")
            pairs = neighbours
        else:
            raise ValueError("neighbours must be an m x 2 integer array of pairs or an n x n adjacency matrix")
    elif isinstance(neighbours, (list, tuple)):
        if len(neighbours) == 0:
            pairs = np.empty((0, 2), dtype=np.int64)
        elif len(neighbours) == n and n >= 2 and all(isinstance(row, (list, tuple, np.ndarray)) and len(row) == n for row in neighbours):
            # In a simple graph on n places no adjacency list has degree n; an n x n nested list is a matrix.
            mat = np.asarray(neighbours)
            pairs = _matrix_pairs(mat, n)
        elif len(neighbours) != n and all(isinstance(row, (list, tuple, np.ndarray)) and len(row) == 2 for row in neighbours):
            pairs = [(_as_int_index(row[0], n), _as_int_index(row[1], n)) for row in neighbours]
        elif len(neighbours) == n:
            if n > 2 and all(isinstance(row, (list, tuple, np.ndarray)) and len(row) == 2 for row in neighbours):
                raise ValueError("ambiguous list of n pairs: pass a two-column NumPy array for edge pairs or a dict for a 2-regular neighbour list")
            pairs = []
            for a, bs in enumerate(neighbours):
                if isinstance(bs, (str, bytes)) or not hasattr(bs, "__iter__"):
                    raise ValueError("each entry in a neighbour list must be an iterable of row numbers")
                for b in bs:
                    pairs.append((a, _as_int_index(b, n)))
        else:
            raise ValueError("neighbours must be an m x 2 array of pairs, a square matrix, a libpysal W, or each row's neighbours")
    else:
        raise ValueError("neighbours must be an m x 2 array of pairs, a square matrix, a libpysal W, or each row's neighbours")

    e = np.asarray(pairs if len(pairs) else np.empty((0, 2)), dtype=np.int64).reshape(-1, 2)
    if len(e) and (e.min() < 0 or e.max() >= n):
        raise ValueError(f"neighbours must be row numbers from 0 to {n - 1}")
    e = e[e[:, 0] != e[:, 1]]
    return np.unique(np.sort(e, axis=1), axis=0)


def _pieces(e: np.ndarray, n: int) -> tuple[int, np.ndarray]:
    return connected_components(coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(n, n)), directed=False)


def _parse_k(k, n: int) -> tuple[int, int | None]:
    def _int_val(v):
        if isinstance(v, (bool, np.bool_)) or not isinstance(v, (int, np.integer)):
            raise ValueError("k must be a whole number or a pair of whole numbers")
        return int(v)
    if np.isscalar(k):
        lo = hi = _int_val(k)
    elif isinstance(k, (list, tuple, np.ndarray)) and len(k) == 2:
        lo = _int_val(k[0])
        hi = None if k[1] is None else _int_val(k[1])
    else:
        raise ValueError("k must be a whole number or a pair (fewest, most)")
    if not (1 <= lo <= (n if hi is None else hi) <= n):
        raise ValueError(f"cannot make {k} regions from {n} places")
    return lo, hi


def _parse_limit(val, name: str) -> float | None:
    if val is None:
        return None
    if isinstance(val, (bool, np.bool_)) or not isinstance(val, (int, float, np.number)):
        raise ValueError(f"{name} must be a finite non-negative number")
    v = float(val)
    if not math.isfinite(v) or v < 0:
        raise ValueError(f"{name} must be a finite non-negative number")
    return v


def cost(X, labels, standardize: bool = True) -> float:
    """Variation left inside regions, as a percentage of all the variation in X. Lower is better."""
    X = _columns(X, standardize); _, g = np.unique(np.asarray(labels), return_inverse=True)
    if len(g) != len(X):
        raise ValueError(f"{len(g)} labels for {len(X)} places")
    mx = float(np.max(np.abs(X)))
    if mx == 0.0:
        return 0.0
    Xs = X / mx
    size = np.bincount(g); means = np.column_stack([np.bincount(g, weights=c) / size for c in Xs.T])
    total = float((Xs ** 2).sum())
    return 100.0 * float(((Xs - means[g]) ** 2).sum() / total) if total > 0 else 0.0


def check(neighbours, labels, k=None, weights=None, lower=None, upper=None) -> list[str]:
    """What is wrong with a set of regions; an empty list if nothing is."""
    labels = np.asarray(labels); n = len(labels); e = edges_of(neighbours, n); _, g = np.unique(labels, return_inverse=True); m = g.max() + 1; bad = []
    if k is None:
        lo, hi = 1, n
    else:
        lo, hi = (k, k) if np.isscalar(k) else k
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
    lo, hi = _parse_k(k, n)
    lower = _parse_limit(lower, "lower")
    upper = _parse_limit(upper, "upper")
    if lower is not None and upper is not None and lower > upper:
        raise ValueError("lower cannot exceed upper")
    if weights is not None and np.ma.isMaskedArray(weights):
        raise ValueError("weights must not be a masked array")
    w = np.ones(n) if weights is None else np.asarray(weights, dtype=float)
    if w.shape != (n,) or not np.isfinite(w).all() or (w < 0).any():
        raise ValueError("weights must be one number per place, none negative or missing")
    seconds = 5 + 5 * n / 1000 if seconds is None else float(seconds)
    if not math.isfinite(seconds) or seconds < 0.3:
        raise ValueError("seconds must be finite and at least 0.3")
    if isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer)):
        raise ValueError("seed must be an integer")
    task = {"problem": {"k": int(lo) if lo == hi else [int(lo), None if hi is None else int(hi)], "lower": lower, "upper": upper},
            "instance": {"n": n, "edges": e.tolist(), "x": X.tolist(), "w": w.tolist()}}
    with tempfile.TemporaryDirectory() as d:
        t, o = Path(d) / "task.json", Path(d) / "labels.json"; t.write_text(json.dumps(task))
        r = subprocess.run([_binary(), "--method", "evolve", "--task", str(t), "--out", str(o), "--seed", str(int(seed)), "--deadline", str(seconds)], capture_output=True, text=True, timeout=seconds * 3 + 60)
        if r.returncode or not o.exists():
            raise RuntimeError(f"no valid regions found in {seconds:g} seconds: {r.stderr.strip()}. With limits on weight, try more time or looser limits")
        g = np.asarray(json.loads(o.read_text()))
    g = np.unique(g, return_inverse=True)[1]
    bad = check(e, g, (lo, hi), w, lower, upper)
    if bad:
        raise RuntimeError("the solver returned an invalid answer, which is a bug: " + "; ".join(bad))
    return g
