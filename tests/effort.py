"""How much work small maps need. The rule for choosing is in docs/library-design.md, written before the first run.

    python tests/effort.py SOLVER choose|confirm [a ...]

SOLVER is the command line of a build in which effort 1 is 5 + 5 n / 1000 seconds at every size (before commit
"Less work on small maps"); amounts are asked for as fractions of that."""
import json, subprocess, sys, tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from scipy.spatial import Delaunay

SIZES, KS, PRICES, MAPS = (20, 50, 100, 200, 350, 500, 700, 850), (3, 8, 20), (0.0, 0.1), 16


def make(n, seed):
    """Random places joined to those around them, with values that change smoothly or in patches, plus noise."""
    r = np.random.default_rng([n, seed]); at = r.random((n, 2)); t = Delaunay(at).simplices
    e = np.unique(np.sort(np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [0, 2]]]), axis=1), axis=0)
    p = int(r.choice([2, 4, 8])); X = np.empty((n, p))
    for c in range(p):
        if r.random() < 0.5: X[:, c] = sum(np.sin(at @ r.normal(size=2) * f + r.random() * 6) for f in (3, 6, 12))
        else: X[:, c] = r.normal(size=9)[((at[:, None] - r.random((9, 2))[None]) ** 2).sum(2).argmin(1)]
    X = X / X.std(0) + r.normal(size=X.shape) * r.choice([0.3, 0.7, 1.5])
    return e, (X - X.mean(0)) / X.std(0)


def cost(e, X, g, price):
    g = np.asarray(g); size = np.bincount(g); m = np.column_stack([np.bincount(g, c) / size for c in X.T])
    return 100 * ((X - m[g]) ** 2).sum() / (X ** 2).sum() + 100 * price * (g[e[:, 0]] != g[e[:, 1]]).mean()


def work(n, a): return 5 * (min(1, n / 1000) ** a if a else 1) + 5 * n / 1000


def main():
    solver, step, arms = sys.argv[1], sys.argv[2], [float(a) for a in sys.argv[3:]] or [0.5, 1, 2, 4]
    seeds = range(MAPS) if step == "choose" else range(100, 100 + MAPS); D = {}
    with tempfile.TemporaryDirectory() as d:
        def one(q):
            n, s, k, price, a = q; e, X = make(n, s); f = f"{d}/{n}.{s}.{k}.{price}.{a}"
            Path(f).write_text(json.dumps({"problem": {"k": k, "lambda": price}, "instance": {"n": n, "edges": e.tolist(), "x": X.tolist()}}))
            subprocess.run([solver, "--task", f, "--out", f + ".out", "--effort", repr(work(n, a) / work(n, 0)), "--seed", str(s + 1)], check=True)
            return q, cost(e, X, json.loads(Path(f + ".out").read_text()), price)
        todo = [(n, s, k, price, a) for n in SIZES[::-1] for s in seeds for k in KS if k <= n / 2 for price in PRICES for a in [0.0] + arms]
        with ThreadPoolExecutor(12) as ex: D = dict(ex.map(one, todo))
    print("Mean cost above the present amount, points (standard error), and the largest mean over any k and price")
    for a in arms:
        ok = True
        for n in SIZES:
            v = defaultdict(list)
            for (m, s, k, price, b), c in D.items():
                if m == n and b == a: v[k, price].append(c - D[n, s, k, price, 0.0])
            x = np.concatenate(list(v.values())); by_map = np.mean(list(v.values()), axis=0); ok &= x.mean() <= 0.05
            print(f"a {a:3g}  n {n:4d}  work {work(n, a):5.2f} of {work(n, 0):5.2f} s  {x.mean():+.4f} ({by_map.std(ddof=1) / MAPS ** .5:.4f})  worst cell {max(map(np.mean, v.values())):+.3f}")
        print(f"a {a:g}: {'within' if ok else 'NOT within'} 0.05 points at every size\n")


if __name__ == "__main__":
    main()
