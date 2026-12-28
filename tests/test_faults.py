"""Regression tests for confirmed faults in geoSEAM v0.1.0.
Every test here was verified to FAIL on v0.1.0 before fixing. Two that need C++ are `hub` and `start` in core_test.cpp."""
import json, subprocess, time
import numpy as np, pytest
import geoseam


def _run_cli(task, tmp_path, deadline=0.5, seed=1, extra=None):
    t = tmp_path / "task.json"
    o = tmp_path / "out.json"
    t.write_text(json.dumps(task))
    cmd = [geoseam._binary(), "--method", "evolve", "--task", str(t), "--out", str(o),
           "--seed", str(seed), "--deadline", str(deadline)] + (extra or [])
    t0 = time.perf_counter()
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
    dt = time.perf_counter() - t0
    lab = json.loads(o.read_text()) if o.exists() else None
    return r.returncode, dt, lab, r.stderr.strip()


def test_wide_two_sided_weight_bounds_enforced(tmp_path):
    """Wide lower/upper bounds must not let partViol/wscale accept an invalid lower-bound violation."""
    edges = [[i, i + 1] for i in range(9)]
    w = [9.99] + [1e8] * 9
    x = [[-1000.0]] + [[0.0]] * 4 + [[1000.0]] * 5
    task = {"format": "regalgo-task/1", "problem": {"k": 3, "lower": 10.0, "upper": 6e8},
            "instance": {"n": 10, "edges": edges, "x": x, "w": w}}
    rc, dt, lab, err = _run_cli(task, tmp_path, deadline=0.5, seed=1)
    assert rc == 0 and lab is not None, err
    assert geoseam.check(np.array(edges), lab, 3, weights=w, lower=10.0, upper=6e8) == []


def test_infeasible_upper_bound_respects_kmax(tmp_path):
    """When upper bound forces more regions than kmax, solver must reject instead of raising kmax."""
    task = {"format": "regalgo-task/1", "problem": {"k": [1, 3], "upper": 2.0},
            "instance": {"n": 10, "edges": [[i, i + 1] for i in range(9)],
                         "x": [[float(i)] for i in range(10)], "w": [1.0] * 10}}
    rc, dt, lab, err = _run_cli(task, tmp_path, deadline=0.5)
    assert rc == 3 and lab is None, f"expected infeasible (rc=3), got rc={rc} lab={lab}"
    assert dt < 0.25, f"should reject infeasible task immediately, took {dt:.3f}s"


def test_zero_upper_bound_infeasible_fast(tmp_path):
    """upper=0 with positive weights must reject immediately without division by zero."""
    task = {"format": "regalgo-task/1", "problem": {"k": 2, "upper": 0.0},
            "instance": {"n": 6, "edges": [[i, i + 1] for i in range(5)],
                         "x": [[float(i)] for i in range(6)], "w": [1.0] * 6}}
    rc, dt, lab, err = _run_cli(task, tmp_path, deadline=0.5)
    assert rc == 3 and lab is None
    assert dt < 0.25, f"should reject immediately, took {dt:.3f}s"


def test_star_graph_linear_startup_and_growth(tmp_path):
    """A 60,000-vertex star graph must not hit O(n^2) in Prob::prep or grow()."""
    n = 60000
    edges = [[0, i] for i in range(1, n)]
    task = {"format": "regalgo-task/1", "problem": {"k": 2},
            "instance": {"n": n, "edges": edges, "x": [[float(i % 2)] for i in range(n)]}}
    rc, dt, lab, err = _run_cli(task, tmp_path, deadline=0.8, seed=1)
    assert rc == 0 and lab is not None, f"rc={rc}, dt={dt:.3f}s, err={err}"
    assert dt < 1.1, f"star graph overran deadline: {dt:.3f}s"
    assert len(set(lab)) == 2


def test_coverpair_labels_stay_compact(tmp_path):
    """Labels output by evolve must remain compact in 0..k-1 even after many coverPair recombinations."""
    rng = np.random.default_rng(7)
    X = []
    for s in range(150):
        base = s * 100.0
        X.extend([[base + rng.normal() * 0.5], [base + rng.normal() * 0.5],
                  [base + 10.0 + rng.normal() * 0.5], [base + 10.0 + rng.normal() * 0.5]])
    task = {"format": "regalgo-task/1", "problem": {"k": 300},
            "instance": {"n": 600, "edges": [[i, i + 1] for i in range(599)], "x": X}}
    rc, dt, lab, err = _run_cli(task, tmp_path, deadline=1.5, seed=2)
    assert rc == 0 and lab is not None
    assert min(lab) == 0 and max(lab) == 299, f"uncompacted labels: min={min(lab)} max={max(lab)}"


def test_extreme_x_scales_in_cli_and_python(tmp_path):
    """Extreme coordinate magnitudes (1e160, 1e-170) must not overflow/underflow to zero."""
    edges = np.array([[i, i + 1] for i in range(9)])
    for scale in (1e160, 1e-170):
        task = {"format": "regalgo-task/1", "problem": {"k": 2},
                "instance": {"n": 10, "edges": edges.tolist(),
                             "x": [[-scale]] * 5 + [[scale]] * 5}}
        rc, dt, lab, err = _run_cli(task, tmp_path, deadline=0.5, seed=1)
        assert rc == 0 and lab is not None
        assert geoseam.cost(np.array([-1.0] * 5 + [1.0] * 5), lab) == pytest.approx(0.0, abs=1e-9)
        X = np.array([[-scale]] * 5 + [[scale]] * 5)
        g = geoseam.regions(X, edges, 2, seconds=0.4, seed=1, standardize=False)
        assert geoseam.cost(np.array([-1.0] * 5 + [1.0] * 5), g) == pytest.approx(0.0, abs=1e-9)


def test_cli_malformed_inputs_and_instance_file(tmp_path):
    """CLI must not crash on malformed flags or k:[], and must support instance_file."""
    r = subprocess.run([geoseam._binary(), "x", "1"], capture_output=True, text=True)
    assert r.returncode == 2, f"expected clean exit 2, got {r.returncode}"

    rc, _, _, _ = _run_cli({"format": "regalgo-task/1", "problem": {"k": []},
                            "instance": {"n": 4, "edges": [[0, 1], [1, 2], [2, 3]], "x": [[0], [1], [2], [3]]}},
                           tmp_path, deadline=0.4)
    assert rc == 2, f"expected clean exit 2 on k:[], got {rc}"

    inst = {"n": 4, "edges": [[0, 1], [1, 2], [2, 3]], "x": [[0], [0], [1], [1]]}
    (tmp_path / "inst.json").write_text(json.dumps(inst))
    t = tmp_path / "ref.json"
    o = tmp_path / "ref_out.json"
    t.write_text(json.dumps({"format": "regalgo-task/1", "problem": {"k": 2}, "instance_file": "inst.json"}))
    r2 = subprocess.run([geoseam._binary(), "--method", "evolve", "--task", str(t), "--out", str(o), "--deadline", "0.4"],
                        capture_output=True, text=True)
    assert r2.returncode == 0 and o.exists(), f"instance_file failed: rc={r2.returncode} err={r2.stderr}"


def test_python_edges_of_faults():
    """edges_of must handle 2x2 matrices, nested list matrices, bools, pairs, and reject NaN/ambiguous/DataFrames."""
    # 2x2 zero adjacency matrix has no edges
    assert len(geoseam.edges_of(np.zeros((2, 2), dtype=int), 2)) == 0
    # 2x2 connected adjacency matrix has [0, 1]
    assert np.array_equal(geoseam.edges_of(np.array([[0, 1], [1, 0]]), 2), [[0, 1]])
    # 3x3 nested list adjacency matrix for 0-1-2
    assert np.array_equal(geoseam.edges_of([[0, 1, 0], [1, 0, 1], [0, 1, 0]], 3), [[0, 1], [1, 2]])
    # 3x3 boolean adjacency matrix
    assert np.array_equal(geoseam.edges_of([[False, True, False], [True, False, True], [False, True, False]], 3),
                          [[0, 1], [1, 2]])
    # Matrix with NaN must raise ValueError
    bad_m = np.array([[0.0, np.nan, 0.0], [np.nan, 0.0, 1.0], [0.0, 1.0, 0.0]])
    with pytest.raises(ValueError):
        geoseam.edges_of(bad_m, 3)
    # Plain list of m != n pairs must work
    assert np.array_equal(geoseam.edges_of([[0, 1], [1, 2], [2, 3]], 4), [[0, 1], [1, 2], [2, 3]])
    # Ambiguous plain list of n length-2 rows (could be pairs or 2-regular adj list) must raise ValueError
    with pytest.raises(ValueError):
        geoseam.edges_of([[0, 2], [2, 1], [1, 3], [3, 0]], 4)
    # Pandas-like DataFrame with string columns must raise ValueError
    class FakeDF:
        columns = ["a", "b", "c"]
        index = ["a", "b", "c"]
        def __len__(self): return 3
        def __iter__(self): return iter(self.columns)
    with pytest.raises(ValueError):
        geoseam.edges_of(FakeDF(), 3)


def test_python_validation_and_constant_rounding():
    """Python regions/_columns must reject MaskedArrays, bad k/limits/seconds, and zero constant columns."""
    e = np.array([[0, 1], [1, 2], [2, 3]])
    X = np.array([[0.0], [0.0], [1.0], [1.0]])
    # Constant column with non-exact IEEE mean (0.1 for n=3: 0.30000000000000004/3 != 0.1) must become exact zeros
    c01 = geoseam._columns(np.full((3, 1), 0.1), standardize=True)
    assert np.all(c01 == 0.0), f"constant 0.1 column blew up to max {np.max(np.abs(c01))}"
    # MaskedArray must raise ValueError
    xm = np.ma.array(X, mask=[[True], [False], [False], [False]])
    with pytest.raises(ValueError):
        geoseam.regions(xm, e, 2, seconds=0.4)
    # Float k, NaN lower, lower > upper, NaN seconds must raise ValueError
    with pytest.raises(ValueError):
        geoseam.regions(X, e, 2.5, seconds=0.4)
    with pytest.raises(ValueError):
        geoseam.regions(X, e, 2, lower=float("nan"), seconds=0.4)
    with pytest.raises(ValueError):
        geoseam.regions(X, e, 2, lower=5.0, upper=1.0, seconds=0.4)
    with pytest.raises(ValueError):
        geoseam.regions(X, e, 2, seconds=float("nan"))
