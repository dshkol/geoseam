"""Fits the weights in core/src/meter.h: nanoseconds for each kind of work, on generated maps. Run on a quiet machine.

    python core/tests/calibrate.py            # about a minute on ten processes"""
import itertools, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from scipy.optimize import nnls

HERE = Path(__file__).resolve().parent
NAMES = "proposals scored scoredValues visited kept tree treeValues scanned".split()


def main():
    with tempfile.TemporaryDirectory() as d:
        exe = f"{d}/calibrate"
        subprocess.run([os.environ.get("CXX", "c++"), "-std=c++14", "-O2", "-o", exe, HERE / "calibrate.cpp"], check=True)
        runs = [(r, c, p, k, price, lim, 1 + 2 * (r * c > 2000)) for (r, c), p, k, (price, lim) in itertools.product(
            [(12, 15), (25, 32), (50, 62), (90, 110)], (2, 8, 24, 80), (8, 40), ((0, 0), (0.1, 0), (0.1, 1)))]
        with ThreadPoolExecutor(8) as ex:
            out = list(ex.map(lambda a: subprocess.run([exe, *map(str, a), "7"], capture_output=True, text=True).stdout.split(), runs))
    ok = [(a, o) for a, o in zip(runs, out) if o]
    D = np.array([[float(v) for v in o] for _, o in ok]); t, W = D[:, 0], D[:, 3:]
    b, _ = nnls(W / t[:, None], np.ones(len(t)))      # relative errors, so that long runs do not decide alone
    for name, v in zip(NAMES, b): print(f"{name:14s} {v * 1e9:7.1f} ns")
    r = W @ b / t
    print(f"counted over real time: mean {r.mean():.2f}, from {r.min():.2f} to {r.max():.2f}")
    for n in sorted(set(D[:, 1])): print(f"  {int(n):6d} places: {r[D[:, 1] == n].mean():.2f}")
    for p in sorted(set(D[:, 2])): print(f"  {int(p):6d} variables: {r[D[:, 2] == p].mean():.2f}")


if __name__ == "__main__":
    main()
