"""What geoseam() takes and gives back, as design/python-design.md promises."""

import doctest
import warnings

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import shapely
from maps import connected, irregular, left_inside, lists, numbers, quick, sharing, squares

import geoseam
from geoseam import GeoseamError, GeoseamWarning, NoDivision, seam


def indexed(data, kind):
    n = len(data)
    index = {
        "range": pd.RangeIndex(n),
        "text": pd.Index([f"p{i}" for i in range(n)], name="tract"),
        "shuffled": pd.Index(np.random.default_rng(1).permutation(n)),
        "repeated": pd.Index(np.arange(n) // 2),
        "two levels": pd.MultiIndex.from_arrays([np.arange(n) // 5, np.arange(n) % 5], names=["state", "tract"]),
    }[kind]
    return data.set_index(index)


@pytest.mark.parametrize("crs", [None, 32618, 4326])
@pytest.mark.parametrize("kind", ["range", "text", "shuffled", "repeated", "two levels"])
def test_labels_regions_and_data_for_every_index_and_crs(kind, crs):
    data = irregular(40, crs or 32618)
    if crs is None:
        data = data.set_crs(None, allow_override=True)
    want = numbers(quick(data, ["income", "rent"], 4))
    data = indexed(data, kind).rename_geometry("shape")
    before = data.copy()
    fit = quick(data, ["income", "rent"], 4, weight="people", seams=seam("county"))
    pd.testing.assert_frame_equal(data, before)
    assert numbers(quick(data, ["income", "rent"], 4)).tolist() == want.tolist()

    labels = fit.labels
    assert isinstance(labels, pd.Series) and labels.name == "region"
    assert labels.index.equals(data.index) and labels.index.names == data.index.names
    assert isinstance(labels.dtype, pd.CategoricalDtype) and labels.cat.categories.to_list() == [1, 2, 3, 4]
    assert labels.unique().tolist() == [1, 2, 3, 4]  # in order of first appearance

    regions = fit.regions
    assert isinstance(regions, gpd.GeoDataFrame) and regions.index.name == "region"
    assert regions.columns.to_list() == ["places", "size", "variation", "income", "rent", "shape"]
    assert regions.active_geometry_name == "shape" and regions.crs == data.crs
    assert regions["places"].to_list() == np.bincount(numbers(fit)).tolist()
    assert regions["size"].to_list() == data["people"].groupby(numbers(fit)).sum().to_list()
    assert regions["variation"].sum() == pytest.approx(100 - fit.summary["variance_explained"][0])
    assert np.allclose(regions["income"], data["income"].groupby(numbers(fit)).mean())
    assert shapely.area(regions["shape"].to_numpy()).sum() == pytest.approx(shapely.area(data["shape"].to_numpy()).sum())

    data["region"] = labels  # goes back by the index, or by position where that has repeats
    assert data["region"].cat.codes.to_list() == numbers(fit).tolist()


def test_tables_are_copies_and_later_changes_to_the_data_do_not_reach_the_fit():
    data = squares(4, 5)
    fit = quick(data, "a", 3)
    data["a"] = 0.0
    data.loc[0, "geometry"] = shapely.box(0, 0, 50, 50)
    data.index = data.index + 100
    data.index.name = "other"
    regions = fit.regions
    assert regions.area.sum() == 20 and regions["a"].abs().sum() > 0
    regions["places"] = 0
    assert fit.regions["places"].sum() == 20
    assert fit.labels.index.to_list() == list(range(20)) and fit.labels.index.name is None


def test_labels_go_on_through_pandas_and_files(tmp_path):
    data = irregular(40)
    fit = data.pipe(quick, "income", 4)
    data["region"] = fit.labels
    people = data.dissolve("region", aggfunc={"people": "sum"})
    joined = people.join(fit.regions[["places", "size"]])
    assert joined["places"].to_list() == data.groupby("region", observed=True).size().to_list()
    merged = data.merge(fit.regions["size"], left_on="region", right_index=True, how="left")
    assert merged["size"].to_list() == [fit.regions["size"][r] for r in fit.labels]
    data.to_file(tmp_path / "map.gpkg")
    assert gpd.read_file(tmp_path / "map.gpkg")["region"].to_list() == fit.labels.to_list()


def test_a_plain_table_with_neighbours_gives_a_plain_table_of_regions():
    data = squares(4, 5)
    plain = pd.DataFrame(data.drop(columns="geometry"))
    fit = quick(plain, "a", 3, nb=sharing(data))
    assert fit.labels.equals(quick(data, "a", 3).labels)
    assert type(fit.regions) is pd.DataFrame and fit.regions.columns.to_list() == ["places", "size", "variation", "a"]
    with pytest.raises(GeoseamError, match="no geometry"):
        fit.plot()
    for frame in (plain, gpd.GeoDataFrame(plain)):  # the second has no geometry column yet
        with pytest.raises(GeoseamError, match="Without geometry, nb"):
            quick(frame, "a", 3)


def test_columns_are_chosen_by_name():
    data = irregular(30)
    want = quick(data, ["income", "rent"], 3).labels
    chosen = data[["income", "rent", "geometry"]]
    for columns in (("income", "rent"), pd.Index(["income", "rent"]), np.array(["income", "rent"]), chosen.columns):
        assert quick(data, columns, 3).labels.equals(want)
    assert quick(data, "income", 3).regions.columns.to_list()[3:] == ["income", "geometry"]
    data["centre"] = data.centroid
    assert quick(data, ["income", "rent", "centre"], 3).labels.equals(want)
    data[7] = data["income"]
    assert quick(data, 7, 3).labels.equals(quick(data, "income", 3).labels)
    two = data.rename(columns={"rent": "income"})
    for frame, columns, match in [
        (data, "nothing", "no column 'nothing'"),
        (data, ["income", "gone", "lost"], "'gone', 'lost'"),
        (data, ["income", "income"], "called 'income'"),
        (two, ["income"], "called 'income'"),
        (data, ["income", "county"], "'county' is not"),
        (data, "geometry", "numeric column"),
        (data, [], "numeric column"),
        (data, None, "columns must be"),
        (data, {"income"}, "columns must be"),
    ]:
        with pytest.raises(GeoseamError, match=match):
            quick(frame, columns, 3)


@pytest.mark.parametrize(
    "income, people",
    [
        ("Float64", "Int64"),
        ("float32", "UInt32"),
        ("float64[pyarrow]", "int64[pyarrow]"),
        (pd.SparseDtype(float), "int8"),
    ],
)
def test_nullable_arrow_and_other_number_types_work(income, people):
    if "pyarrow" in people:
        pytest.importorskip("pyarrow")
    data = irregular(30)
    data["income"], data["people"] = data["income"].round(1), data["people"] % 100
    want = quick(data, ["income", "people"], 3).labels
    other = data.astype({"income": income, "people": people})
    if income != "float32":  # which rounds
        assert quick(other, ["income", "people"], 3, weight="people").labels.equals(want)
    if other["people"].isna().dtype and people != "int8":
        other.loc[3, "people"] = pd.NA
        with pytest.raises(GeoseamError, match="missing in people, for 1 place. Look at place 3"):
            quick(other, ["income", "people"], 3)


def test_true_and_false_count_as_numbers():
    data = irregular(30)
    for kind in (bool, "boolean"):
        yes = (data["income"] > 0.8).astype(kind)
        assert quick(data.assign(yes=yes), "yes", 3).regions["yes"].between(0, 1).all()


def test_a_variable_named_like_a_column_of_the_regions_is_refused():
    data = irregular(30)
    for name in ("size", "places", "variation", "region"):
        with pytest.raises(GeoseamError, match=f"called '{name}'. Rename"):
            quick(data.rename(columns={"income": name}), name, 3)


def test_weight_is_a_column_an_array_or_a_series_matched_by_its_index():
    data = indexed(irregular(40), "text")

    def go(weight, data=data):
        return numbers(quick(data, "income", 4, weight=weight, min_size=15_000)).tolist()

    want = go("people")
    people = data["people"]
    more = pd.concat([people, pd.Series({"more": 1})])
    for weight in (people, people.sample(frac=1, random_state=1), more, people.to_numpy(), people.to_list()):
        assert go(weight) == want
    repeated = indexed(data, "repeated")
    assert go(repeated["people"], repeated) == want
    for weight, match in [
        (people.reset_index(drop=True), "without a value for places p0, p1, .* and 34 more"),
        (people[:39], "place p39"),
        (people.to_numpy()[:39], "each of the 40 places, and it has 39"),
        (np.ones((40, 2)), "40 by 2"),
        ("nobody", "no column 'nobody'"),
        (3, "no column 3"),
        ("county", "numeric"),
        (-people, "negative or infinite. Look at places p0, p1"),
        (people.where(people != people["p5"]), "missing in weight, for 1 place. Look at place p5"),
    ]:
        with pytest.raises(GeoseamError, match=match):
            go(weight)
    with pytest.raises(GeoseamError, match="repeats"):
        go(repeated["people"][::-1], repeated)


def test_missing_values_are_an_error_that_names_them_or_left_out():
    data = indexed(irregular(60), "text")
    data["people"] = data["people"].astype(float)
    data.loc[["p3", "p40"], "income"] = np.nan
    data.loc["p7", "people"] = np.nan
    data.loc["p9", "county"] = None
    options = dict(weight="people", seams=seam("county"))
    with pytest.raises(GeoseamError, match="missing in income, people, county, for 4 places. Look at places p3, p7, p9, p40"):
        quick(data, "income", 4, **options)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", GeoseamWarning)  # whether anything is cut off depends on the map
        fit = quick(data, "income", 4, na="omit", islands="link", **options)
    assert fit.labels.index[fit.labels.isna()].to_list() == ["p3", "p7", "p9", "p40"]
    assert fit.regions["places"].sum() == 56
    assert "Left out for missing values: 4 places" in repr(fit)
    data.loc["p1", "rent"] = np.inf
    with pytest.raises(GeoseamError, match="infinite values in rent"):
        quick(data, "rent", 4, na="omit")
    with pytest.raises(GeoseamError, match="Every place"):
        quick(data.assign(income=np.nan), "income", 4, na="omit")


def test_arguments_that_make_no_sense_are_refused():
    data = squares(3, 3)
    for k in (0, 10, 2.5, "3", None, True, (4, 2), (1, 2, 3), np.nan):
        with pytest.raises(GeoseamError, match="^k "):
            quick(data, "a", k)
    assert quick(data, "a", np.int64(2)).labels.nunique() == 2
    for name, bad in {
        "min_size": [-1, "a", np.nan, True],
        "simplicity": [-0.1, None, np.inf],
        "compactness": [-0.1, None, np.inf],
        "effort": [0, None],
        "seconds": [0, "1"],
        "seed": [-1, 1.5, "a", 2**60, True, np.random.RandomState(1)],
        "standardize": [1, None],
        "border": ["lengths", None],
        "islands": ["join"],
        "na": ["drop", None],
    }.items():
        for value in bad:
            with pytest.raises(GeoseamError, match=f"^{name} must be"):
                quick(data, "a", 2, **{name: value})
    with pytest.raises(GeoseamError, match=r"min_size \(5\) is above max_size \(2\)"):
        quick(data, "a", 2, min_size=5, max_size=2)
    with pytest.raises(GeoseamError, match="no rows"):
        quick(data[:0], "a", 2)
    with pytest.raises(GeoseamError, match="not GeoSeries"):
        quick(data.geometry, "a", 2)
    with pytest.raises(TypeError):
        geoseam.geoseam(data, "a", 2, 5)
    assert issubclass(NoDivision, GeoseamError) and issubclass(GeoseamError, ValueError)


def test_summary_stacks_and_seams_count_pairs():
    data = squares(4, 6)
    seams = [seam((data["col"] > 3).rename("side"), 2), seam(data["row"].to_numpy() > 2)]
    fit = quick(data, ["a", "b"], (2, 4), simplicity=0.5, seams=seams)
    one = fit.summary
    assert one.columns.to_list() == ["k", "variance_explained", "border_complexity", "sprawl", "along_seams"] and len(one) == 1
    stacked = pd.concat({"with": one, "without": quick(data, "a", 3).summary})
    assert stacked["k"].to_list() == [one["k"][0], 3] and np.isnan(stacked["along_seams"].iloc[1])
    a, b = sharing(data).T
    differ = lambda v: np.asarray(v)[a] != np.asarray(v)[b]
    cut, side, north = differ(numbers(fit)), differ(data["col"] > 3), differ(data["row"] > 2)
    assert fit.seams.to_dict("list") == {
        "seam": ["side", "values 1"],
        "pairs": [side.sum(), north.sum()],
        "used": [(side & cut).sum(), (north & cut).sum()],
    }
    assert one["along_seams"][0] == pytest.approx(100 * ((side | north) & cut).sum() / cut.sum())
    assert quick(data, "a", 3).seams.empty


def test_printing_says_what_the_r_package_says():
    data = squares(4, 5)
    fit = quick(data, ["a", "b"], 3, simplicity=0.2, seams=seam((data["row"] > 2).rename("north"), 2), min_size=2)
    places, s = fit.regions["places"], fit.summary.iloc[0]
    assert repr(fit).splitlines() == [
        "<geoseam> 3 regions from 20 places",
        "Variables: a, b",
        f"Variance explained: {s['variance_explained']:.1f}%",
        f"Border complexity: {s['border_complexity']:.1f}%, with {s['along_seams']:.1f}% of the borders along seams",
        f"Sprawl: {s['sprawl']:.1f}% of the whole map's",
        f"Seam north: strength 2, between 5 of 31 pairs of neighbours, {100 * fit.seams['used'][0] / 5:.1f}% of them separated",
        f"Region sizes: {places.min()} to {places.max()} places",
        "Search: effort 0.05, seed 1",
    ]


def test_compare_options_leaves_out_each_option_in_turn():
    data = squares(5, 6)
    seams = [seam((data["col"] > 3).rename("side")), seam((data["row"] > 3).rename("north"), never_cross=True)]
    options = dict(simplicity=0.5, min_size=4, max_size=12, seams=seams)
    fit = quick(data, ["a", "b"], 4, **options)
    out = fit.compare_options()
    assert out.columns.to_list() == ["without", "k", "variance_explained", "gain", "border_complexity", "sprawl", "moved"]
    assert out["without"].to_list() == ["nothing", "simplicity", "seam side", "seam north", "min_size", "max_size"]
    assert out["variance_explained"][0] == fit.summary["variance_explained"][0]
    assert out["gain"][0] == out["moved"][0] == 0 and out["moved"].between(0, 100).all()
    same = quick(data, ["a", "b"], 4, **(options | {"max_size": None}))
    assert out["variance_explained"][5] == same.summary["variance_explained"][0]
    assert quick(data, "a", 3).compare_options()["without"].to_list() == ["nothing", "simplicity"]
    assert len(quick(data, "a", 3, simplicity=0).compare_options()) == 1


def test_moved_places_are_counted_after_matching_regions():
    from geoseam._fit import moved

    assert moved(np.array([0, 0, 1, 1]), np.array([1, 1, 0, 0])) == 0
    assert moved(np.array([0, 0, 0, 1]), np.array([0, 0, 1, 1])) == 25


def test_plot_draws_every_place():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("agg")
    data = squares(4, 5)
    data.loc[3, "a"] = np.nan
    fit = quick(data, "a", 3, na="omit")
    ax = fit.plot(legend=True)
    assert sum(len(c.get_paths()) for c in ax.collections) == 20
    assert [t.get_text() for t in ax.get_legend().get_texts()][:3] == ["1", "2", "3"]
    assert fit.plot(ax=ax, cmap="Set3", edgecolor="black") is ax
    data["region"] = fit.labels
    legend = data.plot(column="region", legend=True).get_legend()  # categorical, so names and no colour bar
    assert [t.get_text() for t in legend.get_texts()] == ["1", "2", "3"]
    matplotlib.pyplot.close("all")


def test_all_borders_together_count_40_points_by_default():
    data = irregular()
    for border in ("count", "length"):
        fit = quick(data, ["income", "rent"], 6, border=border)
        assert fit.labels.equals(quick(data, ["income", "rent"], 6, border=border, simplicity=0.4).labels)
        assert fit._problem.prices().sum() == pytest.approx(40)
        free = quick(data, ["income", "rent"], 6, border=border, simplicity=0)
        assert fit.summary["border_complexity"][0] < free.summary["border_complexity"][0]


def test_regions_within_groups_by_the_recipe_in_the_readme():
    tracts = indexed(irregular(80), "text")
    fits = {
        county: geoseam.geoseam(part, ["income", "rent"], k=3, effort=0.05, seed=1) for county, part in tracts.groupby("county")
    }
    tracts["region"] = pd.concat([county + " " + fit.labels.astype(str) for county, fit in fits.items()])
    regions = pd.concat({county: fit.regions for county, fit in fits.items()}, names=["county"])
    assert tracts["region"].notna().all() and tracts["region"].nunique() == 6
    assert (tracts["region"].str.split().str[0] == tracts["county"]).all()
    assert regions.index.names == ["county", "region"] and len(regions) == 6 and regions.crs == tracts.crs
    assert regions["places"].sum() == 80


def test_regions_on_arrays_gives_the_same_as_geoseam():
    data = irregular(60)
    pairs, x = sharing(data), data[["income", "rent"]].to_numpy(copy=True)
    west = (data["county"] == "west").to_numpy()
    for options in (
        {},
        dict(simplicity=0),
        dict(weight=data["people"].to_numpy(), min_size=20_000),
        dict(seams=seam(west, 2)),
    ):
        got = geoseam.regions(x, pairs, 5, effort=0.05, seed=1, **options)
        assert isinstance(got, np.ndarray) and got.dtype.kind == "i" and got[0] == 0
        assert got.tolist() == numbers(quick(data, ["income", "rent"], 5, **options)).tolist()
    x[4, 0] = np.nan
    with pytest.raises(GeoseamError, match="missing in column 0, for 1 place. Look at place 4"):
        geoseam.regions(x, pairs, 5)
    got = geoseam.regions(x, pairs, 5, effort=0.05, na="omit")
    assert np.flatnonzero(got == -1).tolist() == [4] and connected(got, pairs)
    for bad, match in [
        (dict(seams=seam("county")), "no columns here"),
        (dict(seams=seam(data)), "no geometry"),
        (dict(X=np.ma.masked_invalid(x)), "masked"),
        (dict(X=[["a"], ["b"]]), "numbers"),
        (dict(X=np.empty((0, 2))), "one row per place"),
        (dict(nb=None), "nb must say"),
    ]:
        with pytest.raises(GeoseamError, match=match):
            geoseam.regions(**(dict(X=np.nan_to_num(x), nb=pairs, k=3) | bad))


def test_compactness_draws_regions_together_and_sprawl_is_what_the_documentation_says():
    data = irregular(80, crs=32618)
    at = shapely.get_coordinates(data.centroid)
    fits = [quick(data, ["income", "rent"], 5, compactness=c, effort=0.2) for c in (0, 2, 50)]
    for fit in fits:
        sprawl = fit.summary["sprawl"][0]
        assert sprawl == pytest.approx(left_inside(at, numbers(fit), standardize=False))
    sprawls = [fit.summary["sprawl"][0] for fit in fits]
    assert sprawls[0] > sprawls[1] > sprawls[2]
    assert fits[0].summary["variance_explained"][0] > fits[2].summary["variance_explained"][0]
    assert quick(data, "income", 1).summary["sprawl"][0] == pytest.approx(100)
    # units do not matter, and a map in degrees gives nearly the same as one that keeps distances
    moved = data.set_geometry(data.scale(8, 8, origin=(0, 0)))
    assert quick(moved, ["income", "rent"], 5, compactness=2, effort=0.2).labels.equals(fits[1].labels)
    degrees = quick(data.to_crs(4326), ["income", "rent"], 5, compactness=2, effort=0.2)
    flat = quick(
        data.to_crs("+proj=laea +lat_0=40 +lon_0=-74.8 +ellps=WGS84"), ["income", "rent"], 5, compactness=2, effort=0.2
    )
    assert degrees.summary["sprawl"][0] == pytest.approx(flat.summary["sprawl"][0], rel=0.02)
    # variables that do not vary leave only the shape to go by
    data["same"] = 1.0
    alone = quick(data, "same", 5, compactness=1, simplicity=0, effort=0.2)
    assert np.isnan(alone.summary["variance_explained"][0]) and alone.summary["sprawl"][0] <= sprawls[2] + 1e-9
    assert quick(data, "income", 3, compactness=1).compare_options()["without"].to_list() == [
        "nothing",
        "simplicity",
        "compactness",
    ]


def test_compactness_needs_to_know_where_places_are():
    data = squares(3, 3)
    ring = np.array([(i, (i + 1) % 9) for i in range(9)])
    plain = pd.DataFrame(data.drop(columns="geometry"))
    assert np.isnan(quick(plain, "a", 2, nb=ring).summary["sprawl"][0])
    with pytest.raises(GeoseamError, match="where the places are: give their geometry"):
        quick(plain, "a", 2, nb=ring, compactness=1)
    with pytest.raises(GeoseamError, match="xy must have two columns"):
        geoseam.regions(np.arange(9), ring, 2, compactness=1, xy=np.ones((8, 2)))
    data.loc[4, "geometry"] = shapely.Polygon()
    with pytest.raises(GeoseamError, match="an empty geometry"):
        quick(data, "a", 2, nb=ring, compactness=1)


def test_variance_explained_and_check():
    x, path = np.array([0.0, 0, 1, 1]), [[1], [0, 2], [1, 3], [2]]
    assert geoseam.variance_explained(x, [0, 0, 1, 1]) == 100
    assert geoseam.variance_explained(x, ["a", "a", "a", "a"]) == pytest.approx(0)
    assert np.isnan(geoseam.variance_explained(np.ones(4), [0, 0, 1, 1]))
    assert geoseam.check(path, [0, 0, 1, 1], 2) == []
    assert geoseam.check(path, [0, 1, 0, 1], 2) == ["a region is in more than one piece"]
    two = ["2 regions where 3 were asked for", "a region is under min_size: 1 against 2"]
    assert geoseam.check(path, [0, 0, 0, 1], 3, min_size=2) == two
    heavy = ["a region is over max_size: 15 against 14"]
    assert geoseam.check(path, [0, 0, 0, 1], (1, 2), weight=[5, 5, 5, 1], max_size=14) == heavy
    for go in (
        lambda: geoseam.variance_explained(x, [0, 1]),
        lambda: geoseam.variance_explained([0, np.nan], [0, 1]),
        lambda: geoseam.check(path, [0, 0, None, 1]),
    ):
        with pytest.raises(GeoseamError):
            go()


def test_warnings_point_at_the_line_that_called():
    data = squares(3, 6)
    with pytest.warns(GeoseamWarning, match="Joined") as caught:
        geoseam.geoseam(data[data["col"] != 4], "a", 1, islands="link")
    assert caught[0].filename == __file__


def test_examples_in_the_documentation_run():
    for module in (geoseam._fit, geoseam._seams):
        result = doctest.testmod(module)
        assert result.attempted and not result.failed


def test_neighbours_worked_out_are_those_that_touch():
    data = irregular(50)
    assert lists(quick(data, "income", 3)._problem.pairs, 50) == lists(sharing(data), 50)


def one_odd():
    data = squares(4, 5)
    data["a"] = [100.0] + [0.0] * 19
    return data


def test_very_small_regions_are_named_unless_min_size_was_given():
    data = one_odd()
    options = {"k": 2, "effort": 0.1, "seed": 1}
    with pytest.warns(
        GeoseamWarning, match=r"1 of the 2 regions is very small, against an average of 10: 1 \(1 place\)\..*min_size=3 "
    ):
        fit = geoseam.geoseam(data, "a", **options)
    assert sorted(fit.labels.value_counts()) == [1, 19]
    with warnings.catch_warnings():
        warnings.simplefilter("error", GeoseamWarning)
        fit.compare_options()
        geoseam.geoseam(data, "a", min_size=0, **options)
        geoseam.geoseam(data, "a", min_size=3, **options)
        geoseam.geoseam(squares(1, 6), "a", k=3, effort=0.1, seed=1)  # the average is 2
        geoseam.geoseam(data, "a", weight=[500] + [100] * 19, **options)  # one place can be plenty in the units of weight
    with pytest.warns(GeoseamWarning, match=r"average of 952: 1 \(5 in weight\)"):
        geoseam.geoseam(data, "a", weight=[5] + [100] * 19, **options)
    line = [(i, i + 1) for i in range(19)]
    with pytest.warns(GeoseamWarning, match=r": 0 \(1 place\)"):  # arrays have regions from 0
        assert geoseam.regions(data["a"], line, **options)[0] == 0


def test_a_place_that_never_cross_cuts_off_is_not_called_small():
    data = one_odd()
    data["own"] = ["x"] + ["y"] * 19
    with pytest.warns(GeoseamWarning) as caught:
        geoseam.geoseam(data, "a", k=2, seams=geoseam.seam("own", never_cross=True), effort=0.1, seed=1)
    assert not any("very small" in str(w.message) for w in caught)


def test_a_search_that_finds_nothing_says_what_to_loosen():
    # one place in the middle and four around it: two regions of two or more are impossible, which only the search can tell
    middle = [(0, 1), (0, 2), (0, 3), (0, 4)]
    with pytest.raises(geoseam.NoDivision) as error:
        geoseam.regions(np.arange(5.0), np.array(middle), 2, min_size=2, effort=0.05, seed=1)
    assert str(error.value) == (
        "No division into 2 regions was found. The search met none that keeps to the limits on size, and there may be none. "
        "Raise effort, or loosen min_size."
    )
