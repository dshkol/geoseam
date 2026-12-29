"""The command line in core/cli. Each test up to the last failed on v0.1.0 before the fault was fixed. Two that need C++
are `hub` and `start` in core_test.cpp. Needs pytest, numpy, a C++14 compiler and zlib."""
import json, subprocess, sys, time
from pathlib import Path
import numpy as np, pytest

ROOT = Path(__file__).resolve().parents[2]
pytestmark = pytest.mark.skipif(sys.platform == "win32", reason="the command line is written for macOS and Linux")


@pytest.fixture(scope="session")
def solver(tmp_path_factory):
    exe = tmp_path_factory.mktemp("cli") / "geoseam"
    subprocess.run(["sh", ROOT / "core/cli/build.sh", exe], check=True)
    return exe


@pytest.fixture
def run(solver, tmp_path):
    def run(task, deadline=0.5, seed=1):
        t, o = tmp_path / "task.json", tmp_path / "out.json"
        t.write_text(json.dumps(task))
        t0 = time.perf_counter()
        r = subprocess.run([solver, "--method", "evolve", "--task", t, "--out", o, "--seed", str(seed), "--deadline", str(deadline)],
                           capture_output=True, text=True, timeout=30)
        return r.returncode, time.perf_counter() - t0, json.loads(o.read_text()) if o.exists() else None, r.stderr.strip()
    return run


def pieces(edges, lab):
    """In how many pieces the regions are; as many as there are regions if each is connected."""
    up = list(range(len(lab)))
    def top(v):
        while up[v] != v: v = up[v]
        return v
    for a, b in edges:
        if lab[a] == lab[b]: up[top(a)] = top(b)
    return len({top(v) for v in range(len(lab))})


def test_wide_two_sided_weight_bounds_enforced(run):
    """Wide lower/upper bounds must not let partViol/wscale accept an invalid lower-bound violation."""
    edges = [[i, i + 1] for i in range(9)]
    w = [9.99] + [1e8] * 9
    x = [[-1000.0]] + [[0.0]] * 4 + [[1000.0]] * 5
    rc, dt, lab, err = run({"format": "regalgo-task/1", "problem": {"k": 3, "lower": 10.0, "upper": 6e8},
                            "instance": {"n": 10, "edges": edges, "x": x, "w": w}})
    assert rc == 0 and lab is not None, err
    assert len(set(lab)) == 3 and pieces(edges, lab) == 3
    sizes = [sum(v for v, l in zip(w, lab) if l == r) for r in set(lab)]
    assert min(sizes) >= 10 * (1 - 1e-9) and max(sizes) <= 6e8 * (1 + 1e-9)


def test_infeasible_upper_bound_respects_kmax(run):
    """When upper bound forces more regions than kmax, solver must reject instead of raising kmax."""
    rc, dt, lab, err = run({"format": "regalgo-task/1", "problem": {"k": [1, 3], "upper": 2.0},
                            "instance": {"n": 10, "edges": [[i, i + 1] for i in range(9)], "x": [[float(i)] for i in range(10)], "w": [1.0] * 10}})
    assert rc == 3 and lab is None, f"expected infeasible (rc=3), got rc={rc} lab={lab}"
    assert dt < 0.25, f"should reject infeasible task immediately, took {dt:.3f}s"


def test_zero_upper_bound_infeasible_fast(run):
    """upper=0 with positive weights must reject immediately without division by zero."""
    rc, dt, lab, err = run({"format": "regalgo-task/1", "problem": {"k": 2, "upper": 0.0},
                            "instance": {"n": 6, "edges": [[i, i + 1] for i in range(5)], "x": [[float(i)] for i in range(6)], "w": [1.0] * 6}})
    assert rc == 3 and lab is None
    assert dt < 0.25, f"should reject immediately, took {dt:.3f}s"


def test_star_graph_linear_startup_and_growth(run):
    """A 60,000-vertex star graph must not hit O(n^2) in Prob::prep or grow()."""
    n = 60000
    rc, dt, lab, err = run({"format": "regalgo-task/1", "problem": {"k": 2},
                            "instance": {"n": n, "edges": [[0, i] for i in range(1, n)], "x": [[float(i % 2)] for i in range(n)]}}, deadline=0.8)
    assert rc == 0 and lab is not None, f"rc={rc}, dt={dt:.3f}s, err={err}"
    assert dt < 1.1, f"star graph overran deadline: {dt:.3f}s"
    assert len(set(lab)) == 2


def test_coverpair_labels_stay_compact(run):
    """Labels output by evolve must remain compact in 0..k-1 even after many coverPair recombinations."""
    rng = np.random.default_rng(7)
    X = []
    for s in range(150):
        base = s * 100.0
        X.extend([[base + rng.normal() * 0.5], [base + rng.normal() * 0.5],
                  [base + 10.0 + rng.normal() * 0.5], [base + 10.0 + rng.normal() * 0.5]])
    rc, dt, lab, err = run({"format": "regalgo-task/1", "problem": {"k": 300},
                            "instance": {"n": 600, "edges": [[i, i + 1] for i in range(599)], "x": X}}, deadline=1.5, seed=2)
    assert rc == 0 and lab is not None
    assert min(lab) == 0 and max(lab) == 299, f"uncompacted labels: min={min(lab)} max={max(lab)}"


@pytest.mark.parametrize("scale", [1e160, 1e-170])
def test_extreme_x_scales(run, scale):
    """Extreme coordinate magnitudes (1e160, 1e-170) must not overflow/underflow to zero."""
    rc, dt, lab, err = run({"format": "regalgo-task/1", "problem": {"k": 2},
                            "instance": {"n": 10, "edges": [[i, i + 1] for i in range(9)], "x": [[-scale]] * 5 + [[scale]] * 5}})
    assert rc == 0 and lab == [0] * 5 + [1] * 5


def test_malformed_inputs_and_instance_file(run, solver, tmp_path):
    """CLI must not crash on malformed flags or k:[], and must support instance_file."""
    r = subprocess.run([solver, "x", "1"], capture_output=True, text=True)
    assert r.returncode == 2, f"expected clean exit 2, got {r.returncode}"
    rc, _, _, _ = run({"format": "regalgo-task/1", "problem": {"k": []},
                       "instance": {"n": 4, "edges": [[0, 1], [1, 2], [2, 3]], "x": [[0], [1], [2], [3]]}}, deadline=0.4)
    assert rc == 2, f"expected clean exit 2 on k:[], got {rc}"
    (tmp_path / "inst.json").write_text(json.dumps({"n": 4, "edges": [[0, 1], [1, 2], [2, 3]], "x": [[0], [0], [1], [1]]}))
    rc, _, lab, err = run({"format": "regalgo-task/1", "problem": {"k": 2}, "instance_file": "inst.json"}, deadline=0.4)
    assert rc == 0 and lab == [0, 0, 1, 1], f"instance_file failed: rc={rc} err={err}"


def test_effort_gives_the_same_answer_with_any_number_of_cores(solver, tmp_path):
    g = np.arange(225).reshape(15, 15); r = np.random.default_rng(4)
    e = np.vstack([np.c_[g[:, :-1].ravel(), g[:, 1:].ravel()], np.c_[g[:-1].ravel(), g[1:].ravel()]]).tolist()
    X = (r.normal(size=(225, 2)) + np.linspace(0, 3, 225)[:, None]).tolist(); got = set()
    (tmp_path / "t.json").write_text(json.dumps({"problem": {"k": 7, "lambda": 0.1}, "instance": {"n": 225, "edges": e, "x": X}}))
    for i in range(3):
        subprocess.run([solver, "--task", tmp_path / "t.json", "--out", tmp_path / f"{i}.json", "--effort", "0.2", "--seed", "3", "--cores", str(i + 1)], check=True)
        got.add((tmp_path / f"{i}.json").read_text())
    lab = json.loads(got.pop())
    assert not got and len(set(lab)) == 7 and pieces(e, lab) == 7
