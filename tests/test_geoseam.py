import json, os, subprocess, itertools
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


@pytest.fixture(scope="session")
def core_test(tmp_path_factory):
    exe = tmp_path_factory.mktemp("core") / "core_test"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++14", "-O2", "-pthread", "-o", exe, ROOT / "tests/core_test.cpp", ROOT / "src/geoseam.cpp"], check=True)
    return exe


@pytest.mark.parametrize("name", ["totals", "hub", "start", "small", "answers", "same", "stop", "refused"])
def test_core(core_test, name):
    """What each one checks is written in core_test.cpp."""
    r = subprocess.run([core_test, name], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.endswith("ok\n"), r.stdout


def test_effort_gives_the_same_answer_each_time(tmp_path):
    e, X = grid(15, 15), noisy(15, 15, 4); t = tmp_path / "t.json"
    t.write_text(json.dumps({"problem": {"k": 7, "lambda": 0.1}, "instance": {"n": 225, "edges": e.tolist(), "x": X.tolist()}})); got = set()
    for i in range(3):
        subprocess.run([geoseam._binary(), "--task", t, "--out", tmp_path / f"{i}.json", "--effort", "0.1", "--seed", "3"], check=True); got.add((tmp_path / f"{i}.json").read_text())
    assert len(got) == 1 and geoseam.check(e, json.loads(got.pop()), 7) == []


def test_the_r_package_holds_the_same_core():
    """r/ must build alone, so it keeps a copy, made by r/tools/copy-core.sh."""
    want = {f.name: f.read_bytes() for f in (ROOT / "src").iterdir() if f.suffix in (".hpp", ".cpp")}
    assert want and all((ROOT / "r/src" / name).read_bytes() == text for name, text in want.items()), "run: sh r/tools/copy-core.sh"
    ours = {"glue.cpp", "RcppExports.cpp"}
    assert {f.name for f in (ROOT / "r/src").iterdir() if f.suffix in (".hpp", ".cpp")} == set(want) | ours
