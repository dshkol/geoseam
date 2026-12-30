"""The answers: the best there is on small maps, valid, repeatable, and the search can be stopped."""

import _thread
import signal
import subprocess
import sys
import textwrap
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from itertools import product

import numpy as np
import pytest
from maps import connected, irregular, left_inside, numbers, quick, sharing, squares

import geoseam
from geoseam import seam


@pytest.fixture(scope="module")
def divisions():
    """Every way to put 12 places in 1, 2 or 3 groups, numbered in order of first appearance."""
    rest = np.array(list(product(range(3), repeat=11)), np.int8)
    every = np.column_stack([np.zeros(len(rest), np.int8), rest])
    highest = np.maximum.accumulate(every, axis=1)
    return every[(every[:, 1:] <= highest[:, :-1] + 1).all(axis=1)]


def in_one_piece(divisions, pairs):
    """Which divisions have connected regions: numbers spread along the pairs until nothing changes."""
    piece = np.tile(np.arange(12), (len(divisions), 1))
    same = divisions[:, pairs[:, 0]] == divisions[:, pairs[:, 1]]
    while True:
        before = piece.copy()
        for j, (a, b) in enumerate(pairs):
            low = np.minimum(piece[:, a], piece[:, b])
            piece[:, a] = np.where(same[:, j], low, piece[:, a])
            piece[:, b] = np.where(same[:, j], low, piece[:, b])
        if (piece == before).all():
            return (piece == np.arange(12)).sum(axis=1) == divisions.max(axis=1) + 1


def inside(divisions, z):
    """Variation left inside the regions of each division, in percent. `z` is centred."""
    kept = sum(
        ((these @ z) ** 2).sum(1) / np.maximum(these.sum(1), 1) for these in ((divisions == r).astype(float) for r in range(3))
    )
    return 100 * (1 - kept / (z**2).sum())


def costs(divisions, x, pairs, price):
    cut = divisions[:, pairs[:, 0]] != divisions[:, pairs[:, 1]]
    return inside(divisions, (x - x.mean(0)) / x.std(0)) + cut @ price


@pytest.mark.parametrize("way", ["geoseam", "regions"])
@pytest.mark.parametrize("seed", range(4))
def test_the_best_of_all_answers_is_found_on_small_maps(divisions, seed, way):
    r = np.random.default_rng(seed)
    data = squares(3, 4)
    x = r.normal(size=(12, 2)) + np.linspace(0, 3, 12)[:, None]
    at = np.column_stack([data["col"], data["row"]]).astype(float)
    data["a"], data["b"] = x.T
    weight = r.integers(1, 9, 12).astype(float)
    pairs = sharing(data)
    side = data["col"] > 2
    on = side.to_numpy()[pairs[:, 0]] != side.to_numpy()[pairs[:, 1]]
    whole = in_one_piece(divisions, pairs)
    size = np.column_stack([(divisions == g) @ weight for g in range(3)])
    count = divisions.max(axis=1) + 1
    for options, price, allowed in [
        (dict(k=3, simplicity=0), 0.0, count == 3),
        (dict(k=3), 0.4, count == 3),
        (dict(k=3, simplicity=0, compactness=1.5), 0.0, count == 3),
        (dict(k=(2, 3), compactness=0.7), 0.4, count >= 2),
        (dict(k=(2, 3), simplicity=2, seams=seam(side.to_numpy(), 3)), 2 * (1 - 3 * on), count >= 2),
        (
            dict(k=2, seams=seam(side.to_numpy(), never_cross=True)),
            0.4,
            (count == 2) & ~(divisions[:, pairs[on, 0]] == divisions[:, pairs[on, 1]]).any(1),
        ),
        (
            dict(k=3, weight=weight, min_size=weight.sum() / 5, max_size=weight.sum() / 2),
            0.4,
            (count == 3) & (size >= weight.sum() / 5).all(1) & (size <= weight.sum() / 2).all(1),
        ),
    ]:
        cost = costs(divisions, x, pairs, np.broadcast_to(100 * np.asarray(price) / len(pairs), len(pairs)))
        cost += options.get("compactness", 0) * inside(divisions, at - at.mean(0))
        good = whole & allowed
        if not good.any():
            with pytest.raises(geoseam.NoDivision):
                quick(data, ["a", "b"], **options)
            continue
        if way == "geoseam":
            got = numbers(quick(data, ["a", "b"], effort=0.2, **options))
        else:
            got = geoseam.regions(x, pairs, effort=0.2, seed=seed, xy=at, **options)
        found = np.flatnonzero((divisions == got).all(axis=1))
        assert len(found) == 1 and good[found[0]]
        assert cost[found[0]] == pytest.approx(cost[good].min(), abs=1e-9)


@pytest.mark.parametrize("k", [1, 7, (3, 9), 100])
def test_answers_are_connected_have_k_regions_and_report_their_real_score(k):
    data = irregular()
    pairs = sharing(data)
    fit = quick(data, ["income", "rent"], k, simplicity=0.3)
    got = numbers(fit)
    assert np.min(k) <= len(np.unique(got)) == got.max() + 1 <= np.max(k)
    assert connected(got, pairs)
    left = left_inside(data[["income", "rent"]].to_numpy(), got)
    cut = 100 * np.mean(got[pairs[:, 0]] != got[pairs[:, 1]])
    summary = fit.summary.iloc[0]
    assert summary["variance_explained"] == pytest.approx(100 - left)
    assert summary["border_complexity"] == pytest.approx(cut)
    assert fit._answer.cost == pytest.approx(left + 0.3 * cut)


def test_clear_regions_are_recovered():
    data = squares(20, 20)
    truth = (data["row"] > 10) * 2 + (data["col"] > 10)
    x = np.eye(4)[truth] * 5 + np.random.default_rng(1).normal(size=(400, 4)) * 0.3
    got = geoseam.regions(x, sharing(data), 4, effort=0.1, seed=1)
    assert len(set(zip(truth, got, strict=True))) == 4


def test_limits_hold_in_places_and_in_the_units_of_weight():
    data = irregular()
    size = numbers(quick(data, "income", 6, min_size=12, max_size=22))
    assert np.bincount(size).min() >= 12 and np.bincount(size).max() <= 22
    fit = quick(data, "income", (4, 8), weight="people", min_size=30_000)
    people = data["people"].groupby(fit.labels, observed=True).sum()
    assert people.min() >= 30_000
    assert fit.regions["size"].to_list() == people.to_list()
    with pytest.raises(geoseam.NoDivision, match="lower limit"):
        quick(data, "income", 3, min_size=50)
    with pytest.raises(geoseam.NoDivision, match="upper limit"):
        quick(data, "income", 3, max_size=0)


def test_the_same_seed_gives_the_same_regions_also_on_a_busy_machine_and_side_by_side():
    data = irregular()
    go = lambda _=0: numbers(quick(data, ["income", "rent"], 6, effort=0.1)).tolist()
    want = go()
    assert all(go() == want for _ in range(9))
    with ThreadPoolExecutor(2) as pool:
        assert all(got == want for got in pool.map(go, range(4)))
    with ThreadPoolExecutor(8) as pool:
        assert all(got == want for got in pool.map(go, range(16)))


def test_the_number_of_cores_changes_nothing_but_the_time():
    data = irregular()
    pairs = sharing(data)
    want = numbers(quick(data, ["income", "rent"], 6, cores=1)).tolist()
    x = data[["income", "rent"]].to_numpy()
    alone = geoseam.regions(x, pairs, 6, effort=0.1, seed=1, cores=1).tolist()
    for cores in (2, 3, np.int64(4), 7):
        assert numbers(quick(data, ["income", "rent"], 6, cores=cores)).tolist() == want
        assert geoseam.regions(x, pairs, 6, effort=0.1, seed=1, cores=cores).tolist() == alone
    for bad in (0, 1.5, None, "2", True):
        with pytest.raises(geoseam.GeoseamError, match="cores"):
            quick(data, "income", 6, cores=bad)


def test_the_seed_used_can_be_given_again():
    data = irregular()
    first, other = (quick(data, "income", 6, seed=None) for _ in range(2))
    assert first.seed != other.seed
    assert f"seed {first.seed}" in repr(first)
    assert quick(data, "income", 6, seed=first.seed).labels.equals(first.labels)
    one, two = (np.random.default_rng(5) for _ in range(2))
    assert [quick(data, "income", 6, seed=one).seed for _ in range(2)] == [
        quick(data, "income", 6, seed=two).seed for _ in range(2)
    ]


def test_numpys_global_seed_is_neither_used_nor_changed():
    data = squares(3, 3)
    np.random.seed(4)  # noqa: NPY002
    before = np.random.get_state()[1].copy()  # noqa: NPY002
    first = quick(data, "a", 2, seed=None).seed
    assert (np.random.get_state()[1] == before).all()  # noqa: NPY002
    np.random.seed(4)  # noqa: NPY002
    assert quick(data, "a", 2, seed=None).seed != first


def test_seconds_stop_the_search_on_time():
    start = time.perf_counter()
    fit = geoseam.geoseam(squares(10, 10), ["a", "b"], 5, seconds=0.5)
    assert 0.4 < time.perf_counter() - start < 2
    assert "0.5 seconds" in repr(fit)


@pytest.fixture
def python_handles_interrupts():
    """A shell starts background jobs with interrupts switched off, and Python then leaves them off."""
    old = signal.signal(signal.SIGINT, signal.default_int_handler)
    yield
    signal.signal(signal.SIGINT, old)


def test_an_interrupt_stops_the_search_within_a_second(python_handles_interrupts):
    data = squares(20, 20)
    sent = []
    timer = threading.Timer(0.5, lambda: (sent.append(time.perf_counter()), _thread.interrupt_main()))
    timer.start()
    with pytest.raises(KeyboardInterrupt):
        geoseam.geoseam(data, "a", 5, effort=100)
    assert time.perf_counter() - sent[0] < 1
    assert len(quick(data, "a", 5).regions) == 5  # Python and the package go on as before


@pytest.mark.skipif(sys.platform == "win32", reason="Windows cannot send Ctrl-C to one process; the test above covers it")
def test_ctrl_c_from_outside_stops_the_search_within_a_second():
    code = """
        import signal, sys, time
        sys.path[:0] = {path}
        from maps import quick, squares
        signal.signal(signal.SIGINT, signal.default_int_handler)
        data = squares(20, 20)
        print("ready", flush=True)
        try:
            quick(data, "a", 5, effort=100)
        except KeyboardInterrupt:
            print("stopped", len(quick(data, "a", 5).regions), flush=True)
    """
    child = subprocess.Popen(
        [sys.executable, "-c", textwrap.dedent(code).format(path=sys.path)], stdout=subprocess.PIPE, text=True
    )
    assert child.stdout.readline() == "ready\n"
    time.sleep(0.7)
    sent = time.perf_counter()
    child.send_signal(signal.SIGINT)
    assert child.stdout.readline() == "stopped 5\n"
    assert time.perf_counter() - sent < 1
    assert child.wait(5) == 0


def test_other_threads_go_on_during_a_search():
    steps, done = 0, threading.Event()

    def count():
        nonlocal steps
        while not done.wait(0.01):
            steps += 1

    other = threading.Thread(target=count)
    other.start()
    geoseam.geoseam(squares(10, 10), "a", 5, seconds=0.5)
    done.set()
    other.join()
    assert steps > 3  # 1 if the search held the lock; about 40 here, 8 on a slow Windows machine


def test_constant_and_extreme_values_do_no_harm():
    data = squares(4, 5).assign(same=0.1)
    data["huge"], data["tiny"] = data["a"] * 1e160, data["a"] * 1e-170
    want = numbers(quick(data, "a", 3)).tolist()
    for columns in (["a", "same"], "huge", "tiny"):
        assert numbers(quick(data, columns, 3)).tolist() == want
    flat = quick(data, "same", 3)
    assert flat.summary["variance_explained"].isna().all() and flat.regions["variation"].isna().all()
    assert "not defined" in repr(flat)
    x = np.repeat([-1e160, 1e160], 5)
    path = np.column_stack([np.arange(9), np.arange(1, 10)])
    for scale in (1, 1e-320):
        got = geoseam.regions(x * scale, path, 2, effort=0.05, seed=1, standardize=False)
        assert got.tolist() == [0] * 5 + [1] * 5
        assert geoseam.variance_explained(x * scale, got) == pytest.approx(100, abs=1e-9)
