import json, os, shutil, subprocess, itertools
from pathlib import Path
import numpy as np, pytest
from scipy.sparse import coo_matrix
import geoseam

ROOT = Path(__file__).resolve().parents[1]


def grid(rows, cols):
    g = np.arange(rows * cols).reshape(rows, cols)
    return np.vstack([np.c_[g[:, :-1].ravel(), g[:, 1:].ravel()], np.c_[g[:-1].ravel(), g[1:].ravel()]])


def noisy(rows, cols, seed, columns=2):
    r = np.random.default_rng(seed); return r.normal(size=(rows * cols, columns)) + np.linspace(0, 3, rows * cols)[:, None]


@pytest.mark.parametrize("seed", range(4))
def test_finds_the_best_answer_on_small_maps(seed):
    """3 x 4 places in 3 regions, against every possible answer."""
    e, X = grid(3, 4), noisy(3, 4, seed); best = np.inf
    for lab in itertools.product(range(3), repeat=11):
        lab = (0,) + lab
        if len(set(lab)) == 3 and lab.index(1) < lab.index(2):
            c = geoseam.cost(X, lab)
            if c < best - 1e-12 and not geoseam.check(e, lab, 3): best = c
    assert geoseam.cost(X, geoseam.regions(X, e, 3, seconds=0.5, seed=seed)) == pytest.approx(best, abs=1e-9)


def test_recovers_clear_regions():
    e = grid(20, 20); truth = (np.arange(400) // 20 // 10) * 2 + np.arange(400) % 20 // 10
    X = np.eye(4)[truth] * 5 + np.random.default_rng(1).normal(size=(400, 4)) * .3
    got = geoseam.regions(X, e, 4, seconds=1)
    assert len({(a, b) for a, b in zip(truth, got)}) == 4


def test_limits_and_a_range_of_k():
    e, X = grid(20, 25), noisy(20, 25, 5); w = np.random.default_rng(2).integers(1, 9, 500).astype(float)
    lo, hi = .7 * w.sum() / 10, 1.4 * w.sum() / 10
    assert geoseam.check(e, geoseam.regions(X, e, 10, weights=w, lower=lo, upper=hi, seconds=2), 10, w, lo, hi) == []
    assert geoseam.check(e, geoseam.regions(X, e, (4, 9), seconds=1), (4, 9)) == []


def test_every_way_to_give_neighbours():
    e, n = grid(4, 5), 20; want = geoseam.edges_of(e, n); m = coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(n, n)); full = (m + m.T)
    lists = [np.flatnonzero(row).tolist() for row in full.toarray()]

    class W:                      # what libpysal's W offers
        id_order = [f"p{i}" for i in range(n)]
        neighbors = {f"p{i}": [f"p{j}" for j in js] for i, js in enumerate(lists)}
    for form in (e[::-1, ::-1], m, full, full.toarray(), lists, dict(enumerate(lists)), W()):
        assert np.array_equal(geoseam.edges_of(form, n), want)


def test_cost_and_check():
    X = np.array([0., 0, 1, 1]); e = [[1], [0, 2], [1, 3], [2]]
    assert geoseam.cost(X, [0, 0, 1, 1]) == 0 and geoseam.cost(X, [0, 0, 0, 0]) == pytest.approx(100)
    assert geoseam.check(e, [0, 1, 0, 1], 2) == ["a region is in more than one piece"]
    assert len(geoseam.check(e, [0, 0, 0, 1], 3, lower=2)) == 2


def test_says_what_is_wrong():
    e, X = grid(5, 5), noisy(5, 5, 1); bad = X.copy(); bad[3, 0] = np.nan
    for a, k, why in ((bad, 3, "missing"), (X, 26, "cannot make"), (X, 0, "cannot make")):
        with pytest.raises(ValueError, match=why): geoseam.regions(a, e, k, seconds=.3)
    with pytest.raises(ValueError, match="separate pieces"): geoseam.regions(X, e[e[:, 1] != 24], 3, seconds=.3)
    with pytest.raises(ValueError, match="from 0 to"): geoseam.regions(X, e + 1, 3, seconds=.3)
    with pytest.raises(RuntimeError, match="no valid"): geoseam.regions(X, e, 5, lower=20, seconds=.3)


def test_running_totals_inside_the_solver(tmp_path):
    """Costs, weights and connections kept up to date move by move, against a full recount."""
    b = tmp_path / "selftest"; subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O2", "-o", b, ROOT / "src/selftest.cpp", "-lz"], check=True)
    for seed, (k, lo) in enumerate(((8, None), ([5, 12], None), (8, 20.0))):
        t = tmp_path / f"{seed}.json"; X = noisy(15, 20, seed)
        t.write_text(json.dumps({"problem": {"k": k, "lower": lo, "lambda": .5}, "instance": {"n": 300, "edges": grid(15, 20).tolist(), "x": X.tolist()}}))
        r = subprocess.run([b, t, str(seed)], capture_output=True, text=True); assert r.returncode == 0 and r.stdout.startswith("ok"), r.stdout


@pytest.mark.skipif(not shutil.which("Rscript"), reason="R is not installed")
def test_from_r(tmp_path):
    e, X = grid(12, 12), noisy(12, 12, 3); np.savetxt(tmp_path / "x.csv", X, delimiter=","); np.savetxt(tmp_path / "e.csv", e + 1, fmt="%d", delimiter=",")
    s = tmp_path / "t.R"; s.write_text(f'''source("{ROOT / 'r' / 'geoseam.R'}"); X <- as.matrix(read.csv("{tmp_path}/x.csv", header = FALSE)); e <- as.matrix(read.csv("{tmp_path}/e.csv", header = FALSE))
nb <- lapply(1:144, function(i) c(e[e[, 1] == i, 2], e[e[, 2] == i, 1])); l <- geoseam(X, nb, 6, seconds = 1); cat(format(geoseam_cost(X, l), digits = 12), l)
if (!inherits(try(geoseam(X, nb[-1], 6), silent = TRUE), "try-error")) stop("wrong input was accepted")''')
    r = subprocess.run(["Rscript", s], capture_output=True, text=True, env={**os.environ, "GEOSEAM_BIN": geoseam._binary()}); assert r.returncode == 0, r.stderr
    c, *l = r.stdout.split(); assert geoseam.check(e, [int(v) for v in l], 6) == [] and float(c) == pytest.approx(geoseam.cost(X, l), abs=1e-8)
