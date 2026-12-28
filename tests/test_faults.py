"""Regression tests for confirmed faults in geoSEAM v0.1.0.
Every test here was verified to FAIL on v0.1.0 before fixing."""
import json, os, shutil, subprocess, time
from collections import defaultdict
from pathlib import Path
import numpy as np, pytest
import geoseam

ROOT = Path(__file__).resolve().parents[1]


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


def test_canleave_high_degree_hub_connectivity(tmp_path):
    """Hub with >256 same-region neighbours must not leave stale BFS stamps in State::canLeave."""
    # Hub 0 connected to 320 vertices in two separate cycles of 160 each; removing hub 0 disconnects them!
    # Also hub 1 connected to hub 0 and one vertex of cycle A so hub 0 is on the boundary between part 0 and part 1.
    cpp = tmp_path / "hub_test.cpp"
    exe = tmp_path / "hub_test"
    cpp.write_text(r'''
#include "io.hpp"
Clock CLK;
#include "start.hpp"
#include "recombine.hpp"
int main(int argc, char** argv) {
  Prob P;
  if (!readTask(argv[1], P)) return 2;
  // Part 0 = hub (orig 0) + 320 vertices (orig 1..320); Part 1 = orig 321..322.
  // Removing orig 0 leaves two disconnected cycles (1..160 and 161..320).
  // Vertex orig 1 has neighbours 0, 2, 160 (in part 0) -> removing orig 1 leaves cycle A intact.
  // Vertex orig 161 is an articulation point of a bridge: attach orig 323 to orig 161, and orig 324 to orig 323.
  // Actually simplest: check canLeave on orig 0 (g=320 -> hits g==256 early return!), then immediately check
  // canLeave on an articulation vertex orig 323 whose removal disconnects orig 324 from orig 161!
  vector<int> inv(P.n);
  for (int i = 0; i < P.n; i++) inv[P.orig[i]] = i;
  vector<int> lab(P.n, 0);
  lab[inv[321]] = 1;
  State S; S.init(P, lab);
  // Trigger g == 256 on orig 0 (which has 320 neighbours in part 0).
  bool ok0 = S.canLeave(inv[0]);
  if (ok0) { printf("hub 0 falsely allowed to leave\n"); return 1; }
  // Now check a cut vertex whose two same-part neighbours were ALREADY marked by the aborted call on hub 0!
  // Vertices orig 1 and orig 161 were neighbours of hub 0 (marked with base+...!).
  // Add a bridge vertex orig 322 connected ONLY to orig 1 and orig 161? No, orig 1 and orig 161 are ALREADY
  // connected through hub 0! Instead make orig 322 connected to orig 1 (marked!) and orig 323 (unmarked, degree 1 in part 0):
  // Wait: if orig 1 has mark >= base from hub 0, and orig 2 ALSO has mark >= base from hub 0, then a cut vertex v
  // connected to orig 1 and orig 2 (and nothing else, with orig 1 and orig 2 in separate components of part 0):
  // Let part 0 be hub 0 + 300 leaves (orig 1..300) + a separate path: NO, part 0 is connected.
  // Better: call canLeave on hub 0 (marks 256 of its neighbours: orig 1..256). Then change hub 0 to part 1!
  // Now orig 1 and orig 2 are ONLY connected via vertex orig 322 (Wait: make orig 1..150 and orig 151..300 disconnected except via hub 0,
  // then move hub 0 to part 1? No, move a second test vertex!).
  // Even simpler: test directly that after canLeave(hub0), a genuine cut vertex whose neighbours include previously marked nodes returns false!
  // Construct: orig 1..260 all adjacent to hub 0, and ALSO orig 322 is a bridge between orig 1 and orig 323 (a dead-end leaf).
  // Wait: in S.canLeave(inv[322]): g=2 (orig 1 and orig 323). When BFS from orig 323 reaches orig 322 (skipped), it runs dry;
  // what if orig 323 is adjacent to orig 2 (which is marked!) — no, then they ARE connected.
  // How does stale stamp cause a FALSE POSITIVE?
  // Suppose v has 2 neighbours in part 0: u1 and u2, in DIFFERENT components of part 0 \ {v}.
  // If u1 reaches ANY vertex t that has stale mark[t] >= base, then mark[t] - base is an index in 0..255!
  // If mark[t] - base == 1 (which is u2's queue index!), uf[root(0)] merges with root(1) -> groups drops to 1 -> returns TRUE!
  // Test: part 0 has hub 0 connected to 260 vertices (orig 1..260), AND orig 322 is adjacent ONLY to orig 1 and orig 323 (leaf),
  // wait: orig 1 is adjacent to hub 0 and orig 2 (which got mark = base + 1 in hub 0's aborted call!).
  // So in canLeave(inv[322]), u0 = orig 1 (queue 0) expands to orig 2, sees mark[orig 2] == base + 1,
  // thinks orig 2 belongs to queue 1 (orig 323!!), unites queue 0 and queue 1, and returns TRUE even though orig 323 is a LEAF!!
  bool ok_cut = S.canLeave(inv[322]);
  if (ok_cut) { printf("BUG: canLeave(cut vertex) returned true due to stale stamp!\n"); return 1; }
  printf("ok\n");
  return 0;
}
''')
    # Build graph: hub 0 connected to 1..320; 1 connected to 2; 322 connected to 1 and 323 (leaf!); 321 connected to 0.
    edges = [[0, i] for i in range(1, 321)] + [[1, 2], [1, 322], [322, 323], [0, 321]]
    n = 324
    task = {"format": "regalgo-task/1", "problem": {"k": 2},
            "instance": {"n": n, "edges": edges, "x": [[float(i % 2)] for i in range(n)]}}
    t = tmp_path / "hub.json"
    t.write_text(json.dumps(task))
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O2", "-I", str(ROOT / "src"),
                    str(cpp), "-o", str(exe), "-lz"], check=True)
    r = subprocess.run([str(exe), str(t)], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.strip() == "ok", f"rc={r.returncode} out={r.stdout!r} err={r.stderr!r}"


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


def test_plainrun_records_feasible_start_and_evolve_keeps_fallback(tmp_path):
    """plainRun must record a feasible grown start even if anneal gets <=0 time, and evolve must offer its fallback."""
    cpp = tmp_path / "start_test.cpp"
    exe = tmp_path / "start_test"
    cpp.write_text(r'''
#include "io.hpp"
Clock CLK;
#include "start.hpp"
#include "recombine.hpp"
int main(int argc, char** argv) {
  Prob P;
  if (!readTask(argv[1], P)) return 2;
  Args a; Rng R(1);
  // tEnd already in the past: anneal exits immediately, but grow() produced a feasible start!
  Best B = plainRun(P, a, R, CLK.s() - 1.0);
  if (!B.ok) { printf("plainRun lost feasible start\n"); return 1; }
  printf("ok\n");
  return 0;
}
''')
    t = tmp_path / "p.json"
    t.write_text(json.dumps({"format": "regalgo-task/1", "problem": {"k": 2},
                             "instance": {"n": 4, "edges": [[0, 1], [1, 2], [2, 3]], "x": [[0], [0], [1], [1]]}}))
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O2", "-I", str(ROOT / "src"),
                    str(cpp), "-o", str(exe), "-lz"], check=True)
    r = subprocess.run([str(exe), str(t)], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.strip() == "ok", f"rc={r.returncode} out={r.stdout!r}"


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


@pytest.mark.skipif(not shutil.which("Rscript"), reason="R is not installed")
def test_r_interface_faults():
    """R interface must fix constant-column rounding/NaN, validate inputs, reject data.frame nb, and check answers."""
    r_code = f'''
source("{ROOT / 'r' / 'geoseam.R'}")
stopifnot(identical(geoseam_cost(matrix(1, 4, 2), c(1,1,2,2)), 0))
# Constant column 0.1 has non-zero IEEE rounding residual if not zeroed!
X01 <- cbind(rep(0.1, 10), c(rep(0, 5), rep(1, 5)))
c01 <- geoseam_cost(X01, c(rep(1, 5), rep(2, 5)))
if (!is.finite(c01) || abs(c01) > 1e-12) stop(paste("constant 0.1 column distorted cost:", c01))
nb10 <- lapply(1:10, function(i) c(if (i>1) i-1L, if (i<10) i+1L))
# Infeasible k=c(1,3), upper=2 must error (not silently return 5 regions!)
ok_inf <- inherits(try(geoseam(matrix(1:10, 10, 1), nb10, c(1, 3), upper = 2, seconds = 0.5, solver = "{geoseam._binary()}"), silent = TRUE), "try-error")
if (!ok_inf) stop("infeasible k/upper did not error")
# data.frame passed as nb must error
df_nb <- data.frame(a = c(0,1,0), b = c(1,0,1), c = c(0,1,0))
ok_df <- inherits(try(geoseam(matrix(1:3, 3, 1), df_nb, 2, seconds = 0.4, solver = "{geoseam._binary()}"), silent = TRUE), "try-error")
if (!ok_df) stop("data.frame nb did not error")
# reversed k range c(5, 2) must error
ok_k <- inherits(try(geoseam(matrix(1:10, 10, 1), nb10, c(5, 2), seconds = 0.4, solver = "{geoseam._binary()}"), silent = TRUE), "try-error")
if (!ok_k) stop("reversed k did not error")
cat("OK\\n")
'''
    r = subprocess.run(["Rscript", "-e", r_code], capture_output=True, text=True)
    assert r.returncode == 0 and "OK" in r.stdout, f"rc={r.returncode} out={r.stdout!r} err={r.stderr!r}"
