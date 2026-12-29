"""Fit.stability(): the shares are those of redraws made by hand, and it says how long it takes."""

import io
import sys
import time
import warnings

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import shapely
from maps import irregular, lists, numbers, quick, sharing, squares

import geoseam
from geoseam import GeoseamError, GeoseamWarning, NoDivision, _core, _stability


def settled(fit, noise=0.25, times=3, **options):
    return fit.stability(noise, times, **({"seed": 1, "progress": False} | options))


@pytest.fixture
def fit():
    return quick(squares(6, 6), ["a", "b"], 4, min_size=3)


def test_noise_of_the_core_is_normal_and_the_same_for_a_seed():
    v = _core.noise(20001, 7)
    assert abs(v.mean()) < 0.03 and abs(v.std() - 1) < 0.03
    assert np.array_equal(_core.noise(4, 7), v[:4]) and _core.noise(0, 7).shape == (0,)


def test_without_noise_clear_regions_stay():
    data = squares(6, 6)
    data["z"] = np.repeat([[0, 0, 10, 10, 20, 20]], 6, axis=0).ravel()
    s = settled(quick(data, "z", 3), noise=0)
    assert s.summary.iloc[0].to_list() == [3, 100, 0, 100]
    assert s.places["runner_up"].isna().all() and (s.places["runner_up_share"] == 0).all()
    assert s.borders["drawn"].all() and (s.borders["redraws"] == 100).all()


def test_shares_are_those_of_redraws_by_hand(fit):
    data = squares(6, 6)
    s = settled(fit, 0.5, 5)
    x = data[["a", "b"]].to_numpy()
    again = []
    for i in range(5):
        noisy = x + 0.5 * x.std(axis=0) * _core.noise(72, 2 + i).reshape(36, 2)
        frame = gpd.GeoDataFrame(noisy, columns=["a", "b"], geometry=data.geometry)
        again.append(numbers(quick(frame, ["a", "b"], 4, min_size=3, seed=2 + i)))
    here, edges, places = numbers(fit), s.borders, s.places
    split = sum(r[edges["from"]] != r[edges["to"]] for r in again)
    assert np.allclose(edges["redraws"], 20 * split)
    assert np.array_equal(edges["drawn"], here[edges["from"]] != here[edges["to"]])
    stays = sum(_stability.match_regions(here, r)[r] == here for r in again)
    assert np.allclose(places["stays"], 20 * stays)
    assert (places["stays"] + places["runner_up_share"] <= 100 + 1e-9).all()
    assert not (places["runner_up"].astype(object) == places["region"].astype(object)).any()
    row = s.summary.iloc[0]
    assert row["stays"] == pytest.approx(places["stays"].mean()) and row["under_half"] == (places["stays"] < 50).sum()
    assert row["borders_return"] == pytest.approx(edges.loc[edges["drawn"], "redraws"].mean())


def test_a_seed_decides_everything(fit):
    one = settled(fit)
    assert settled(fit, cores=3).places.equals(one.places)
    drawn = fit.stability(times=2, progress=False)
    assert fit.stability(times=2, progress=False, seed=drawn.seed).places.equals(drawn.places)
    a, b = (fit.stability(times=1, progress=False, seed=np.random.default_rng(4)).seed for _ in range(2))
    assert a == b


def test_tables_follow_the_index_and_the_places_left_out():
    data = squares(6, 6).set_index(pd.Index([f"p{i}" for i in range(36)]))
    data.loc["p7", "a"] = np.nan
    fit = quick(data, ["a", "b"], 4, na="omit", min_size=3)
    s = settled(fit)
    assert s.places.index.equals(data.index) and s.places["region"].equals(fit.labels)
    assert s.places.index[s.places["stays"].isna()].to_list() == ["p7"]
    assert isinstance(data.join(s.places), gpd.GeoDataFrame)
    edges = s.borders
    assert isinstance(edges, gpd.GeoDataFrame) and np.allclose(edges.length, 1)
    assert "p7" not in {*edges["from"], *edges["to"]} and set(edges["from"]) <= set(data.index)
    bare = squares(6, 6)
    s = settled(quick(pd.DataFrame(bare[["a", "b"]]), ["a", "b"], 4, nb=lists(sharing(bare), 36)))
    assert type(s.borders) is pd.DataFrame
    with pytest.raises(GeoseamError, match="nothing to draw"):
        s.plot()


def test_outlines_that_overlap_or_leave_a_gap_still_have_a_line():
    def two(start):
        return np.array([shapely.box(0, 0, 10, 10), shapely.box(start, 1, 20, 9)])

    pair = np.array([[0, 1]])
    assert _stability._shared_lines(pair, two(10), False)[0].length == 8
    assert _stability._shared_lines(pair, two(9.9), False)[0].length == pytest.approx(8, rel=0.05)
    assert _stability._shared_lines(pair, two(10.1), True)[0].length == pytest.approx(8, rel=0.05)
    assert _stability._shared_lines(pair, two(12), True)[0].is_empty
    corner = squares(6, 6).geometry.to_numpy()
    assert _stability._shared_lines(np.array([[0, 7]]), np.array(corner, dtype=object), False)[0].is_empty


def test_noise_as_standard_errors(fit):
    x = squares(6, 6)[["a", "b"]]
    error = pd.DataFrame({"b": 0.5 * x["b"].std(ddof=0), "a": 0.5 * x["a"].std(ddof=0), "other": "x"}, index=x.index)
    same = settled(fit, 0.5).places
    assert settled(fit, error).places.equals(same)
    assert settled(fit, error.iloc[::-1]).places.equals(same)  # matched by its index
    assert settled(fit, error[["a", "b"]].to_numpy()).places.equals(same)
    for wrong, said in [
        (error[["a"]], "no column for b"),
        (error.iloc[:5], "without a value"),
        (np.ones((3, 2)), "3 by 2"),
        (error.assign(a=-1.0), "0 or more"),
        (error.assign(a="x"), "numeric"),
        (-1, "noise"),
        ("much", "noise"),
    ]:
        with pytest.raises(GeoseamError, match=said):
            settled(fit, wrong)


def test_it_says_beforehand_how_long_it_takes(fit):
    for times, took, said in [(50, 3.6, "3 minutes"), (50, 1, "50 seconds"), (100, 100, "2.8 hours")]:
        with pytest.warns(GeoseamWarning, match=f"{times} times takes about {said}"):
            _stability._tell_length(times, took)
    fit._took = 3
    with pytest.warns(GeoseamWarning, match="takes about") as caught:
        settled(fit, times=11)
    assert caught[0].filename == __file__
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        settled(fit, times=11, effort=0.005)  # a tenth of the effort of the fit
        fit._took = 0.5
        settled(fit, times=3)


class Screen(io.StringIO):
    def isatty(self):
        return True


@pytest.mark.parametrize("stream", [Screen, io.StringIO])
def test_progress_is_shown_after_two_seconds_on_the_error_stream(monkeypatch, capsys, stream):
    out, clock = stream(), [0.0]
    monkeypatch.setattr(sys, "stderr", out)
    monkeypatch.setattr(time, "monotonic", lambda: clock[0])
    for _ in _stability._with_progress(40, True):
        clock[0] += 0.5
    said = out.getvalue()
    assert "4 of 40 done, about 20 seconds left" in said and " 3 of 40" not in said and "40 of 40" not in said
    if stream is Screen:
        assert said.count("\n") == 0 and said.endswith(" \r")  # wiped at the end
    else:
        assert "\r" not in said and said.count("\n") == 9
    for _ in _stability._with_progress(40, False):
        clock[0] += 0.5
    assert out.getvalue() == said and capsys.readouterr().out == ""


def test_redraws_without_a_division_are_left_out(fit, monkeypatch):
    made, calls = _stability.solve, []

    def some(p, quiet):
        calls.append(p)
        if len(calls) == 2:
            raise NoDivision("none")
        return made(p, quiet=quiet)

    monkeypatch.setattr(_stability, "solve", some)
    with pytest.warns(GeoseamWarning, match="1 of the 3 redraws"):
        assert settled(fit).times == 2

    def none(p, quiet):
        raise NoDivision("none")

    monkeypatch.setattr(_stability, "solve", none)
    with pytest.raises(NoDivision, match="any of the redraws"):
        settled(fit)


def test_wrong_arguments_are_named(fit):
    for options, said in [
        ({"times": 0}, "times"),
        ({"times": 2.5}, "times"),
        ({"effort": 0}, "effort"),
        ({"progress": 1}, "progress"),
    ]:
        with pytest.raises(GeoseamError, match=said):
            settled(fit, **options)
    with pytest.raises(GeoseamError, match="kind"):
        settled(fit).plot("roads")


def test_it_prints_and_draws():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("agg")
    data = irregular(60)
    data.loc[3, "income"] = np.nan
    s = settled(geoseam.geoseam(data, ["income", "rent"], 5, na="omit", islands="link", min_size=3, effort=0.05, seed=1))
    assert repr(s).splitlines()[0] == "<geoseam stability> 5 regions drawn again 3 times"
    assert repr(s).splitlines()[-1] == "Seed: 1"
    ax = s.plot()
    assert ax.get_legend().get_texts()[0].get_text() == "under 50%"
    assert s.plot("borders", ax=ax) is ax
    matplotlib.pyplot.close("all")
