"""Neighbours in every form, islands and shared borders."""

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import shapely
from maps import connected, irregular, lists, numbers, quick, sharing, squares

from geoseam import GeoseamError, GeoseamWarning, regions, seam
from geoseam._neighbours import pairs_from_nb


def in_text(n):
    return pd.Index([f"p{i}" for i in range(n)])


def test_every_form_by_position_gives_the_same_pairs():
    sparse = pytest.importorskip("scipy.sparse")
    data = irregular(30)
    pairs, n = sharing(data), 30
    square = np.zeros((n, n))
    square[pairs[:, 0], pairs[:, 1]] = 2.5
    near = lists(pairs, n)
    zeros = sparse.coo_array((np.r_[np.ones(len(pairs)), 0.0], (np.r_[pairs[:, 0], 0], np.r_[pairs[:, 1], 29])), shape=(n, n))
    assert [0, 29] not in pairs.tolist()
    forms = {
        "pairs": pairs,
        "pairs, turned round and twice": np.vstack([pairs[::-1, ::-1], pairs]),
        "pairs in a list": [tuple(p) for p in pairs.tolist()],
        "one way": square,
        "both ways": square + square.T,
        "booleans": square > 0,
        "nested lists": square.tolist(),
        "infinite weights": np.where(square > 0, np.inf, 0),
        "sparse with a stored zero": zeros,
        "sparse, by columns": sparse.csc_matrix(square),
        "lists": near,
        "arrays": [np.array(v, dtype=int) for v in near],
        "lists with the place itself": [[i, *v] for i, v in enumerate(near)],
        "dict": dict(enumerate(near)),
        "dict in another order": {i: near[i] for i in reversed(range(n))},
    }
    want = quick(data, "income", 4).labels
    for name, nb in forms.items():
        # an index of text, so that numbers can only be positions
        assert pairs_from_nb(nb, in_text(n)).tolist() == pairs.tolist(), name
        assert quick(data, "income", 4, nb=nb).labels.equals(want), name


@pytest.mark.filterwarnings("ignore::FutureWarning", "ignore:The weights matrix")
def test_graph_and_w_are_matched_by_name_in_any_order():
    graph = pytest.importorskip("libpysal.graph")
    weights = pytest.importorskip("libpysal.weights")
    data = irregular(30).set_axis(in_text(30))
    pairs = sharing(data)
    mixed = data.sample(frac=1, random_state=2)
    for given in (data, mixed):
        g = graph.Graph.build_contiguity(given, rook=False)
        w = weights.Queen.from_dataframe(given, use_index=True)
        named = {k: list(v) for k, v in w.neighbors.items()}
        for nb in (g, g.transform("r"), g.to_W(), w, named):
            assert pairs_from_nb(nb, data.index).tolist() == pairs.tolist()
    by_position = weights.Queen.from_dataframe(data, use_index=False)
    assert pairs_from_nb(by_position, data.index).tolist() == pairs.tolist()
    repeated = pd.Index(np.arange(30) // 2)
    assert pairs_from_nb(by_position, repeated).tolist() == pairs.tolist()
    with pytest.raises(GeoseamError, match="repeats"):
        pairs_from_nb(graph.Graph.build_contiguity(data, rook=False), repeated)
    # a place on its own: a link to itself of weight zero in a Graph, and an empty entry in a W
    alone = pd.concat(
        [data, gpd.GeoDataFrame({"income": [0.0]}, geometry=[shapely.box(0, 0, 1, 1)], index=["far"], crs=data.crs)]
    )
    for nb in (
        graph.Graph.build_contiguity(alone, rook=False),
        weights.Queen.from_dataframe(alone, use_index=True, silence_warnings=True),
    ):
        assert pairs_from_nb(nb, alone.index).tolist() == pairs.tolist()
        with pytest.raises(GeoseamError, match="2 separate pieces.*place far"):
            quick(alone, "income", 3, nb=nb)
    knn = graph.Graph.build_knn(data.set_geometry(data.centroid), k=4)
    points = data.set_geometry(data.centroid)
    assert quick(points, "income", 3, nb=knn, islands="link").labels.notna().all()


def test_the_index_wins_over_positions():
    index = pd.Index([2, 0, 1])
    assert pairs_from_nb({2: [0], 0: [2], 1: []}, index).tolist() == [[0, 1]]
    assert pairs_from_nb({2: [0], 0: [2], 1: []}, pd.Index([5, 6, 7])).tolist() == [[0, 2]]
    two = pd.MultiIndex.from_tuples([("a", 1), ("a", 2), ("b", 1)])
    assert pairs_from_nb({("b", 1): [("a", 1)], ("a", 1): [], ("a", 2): []}, two).tolist() == [[0, 2]]


def test_names_that_do_not_match_are_shown():
    index = pd.Index(["a", "b", "c"])
    for nb, match in [
        ({"a": ["b"], "b": [], "x": []}, "not in data: x; not in nb: c"),
        ({"a": ["b", "c", "d"], "b": [], "c": []}, "not in data: d"),
        ({"a": ["b"], "b": []}, "not in nb: c.*empty entry"),
        ({1: [2], 2: [3], 3: []}, "not in data: 1, 2, 3"),
    ]:
        with pytest.raises(GeoseamError, match=match):
            pairs_from_nb(nb, index)


def test_neighbours_that_cannot_be_right_are_refused():
    three = pd.RangeIndex(3)
    for nb, match in [
        (np.array([[0, 3]]), "from 0 to 2, not 3"),
        (np.array([[-1, 2]]), "not -1"),
        (np.array([[0.0, 1.0]]), "whole numbers"),
        (np.ones((2, 3)), "2 by 3"),
        (np.array([[0, np.nan, 0], [0, 0, 1], [0, 1, 0]]), "missing weights"),
        (np.ma.masked_equal(np.eye(3), 1), "masked"),
        ([[1], [0]], "for 2 places, and there are 3"),
        ([[1], [0], [5]], "not 5"),
        ([[1], [0], ["a"]], "whole numbers"),
        ([[1], [0], 2], "list with the neighbours"),
        (["ab", "bc", "ca"], "list with the neighbours"),
        ([[0, 1], [1, 2], [2, 0]], "can be 3 pairs"),
        ({0: 1, 1: 0, 2: 0}, "must be a list"),
        (pd.DataFrame(np.eye(3)), "to_numpy"),
        (pd.Series([[1], [0], [1]]), "to_dict"),
        ("queen", "nb is a str"),
        (3, "nb is a int"),
    ]:
        with pytest.raises(GeoseamError, match=match):
            pairs_from_nb(nb, three)


def test_two_places():
    for nb in (np.array([[0, 1], [1, 0]]), [[1], [0]], [[0, 1]], {0: [1], 1: [0]}):
        assert regions([1, 2], nb, 1, effort=0.01).tolist() == [0, 0]
    with pytest.raises(GeoseamError, match="2 separate pieces"):
        regions([1, 2], np.zeros((2, 2)), 1)


def test_points_need_neighbours_and_a_multipoint_or_line_too():
    data = squares(3, 3)
    points = data.set_geometry(data.centroid)
    with pytest.raises(GeoseamError, match="only be worked out from polygons"):
        quick(points, "a", 2)
    nb = sharing(data)
    assert quick(points, "a", 2, nb=nb).labels.equals(quick(data, "a", 2).labels)
    with pytest.raises(GeoseamError, match="needs polygons"):
        quick(points, "a", 2, nb=nb, border="length")


def test_islands_are_an_error_that_names_them_or_linked():
    data = squares(3, 6)
    data = data[data["col"] != 4].set_index(in_text(18)[(squares(3, 6)["col"] != 4).to_numpy()])
    with pytest.raises(GeoseamError, match="2 separate pieces.*places p4, p5, p10, p11, p16, p17. Use islands='link'"):
        quick(data, "a", 3)
    with pytest.warns(GeoseamWarning, match=r"Joined separate pieces of the map to the nearest place: p\d+ to p\d+\.$"):
        fit = quick(data, "a", 1, islands="link")
    col = data["col"].to_numpy()[fit._problem.pairs]
    assert col[(col[:, 0] <= 3) != (col[:, 1] <= 3)].tolist() in ([[3, 5]], [[5, 3]])
    with pytest.raises(GeoseamError, match="needs the geometry"):
        quick(pd.DataFrame(data.drop(columns="geometry")), "a", 3, nb=lists(sharing(data), 15), islands="link")


@pytest.mark.filterwarnings("ignore::geoseam.GeoseamWarning")
def test_many_pieces_and_empty_shapes():
    data = squares(3, 9)
    data = data[data["col"] % 2 == 1].reset_index(drop=True)
    assert quick(data, "a", 2, islands="link").labels.nunique() == 2
    for nothing in (shapely.Polygon(), None):
        data.loc[3, "geometry"] = nothing
        with pytest.raises(GeoseamError, match="place 3 is empty"):
            quick(data, "a", 2, islands="link")
        with pytest.raises(GeoseamError, match="Apart from the largest piece"):
            quick(data, "a", 2)


def test_links_go_to_the_nearest_place_also_in_degrees():
    # 1.5 degrees of longitude at 60 north are shorter than one of latitude
    boxes = [
        shapely.box(0, 59, 1, 60),
        shapely.box(1, 59, 2, 60),
        shapely.box(3.5, 60.9, 4, 61.1),
        shapely.box(2, 58, 3.4, 59),
    ]
    boxes += [shapely.box(3.4, 62.2, 4.1, 63), shapely.box(2, 61, 3, 62)]
    data = gpd.GeoDataFrame({"a": range(6)}, geometry=boxes, crs=4326)
    with pytest.warns(GeoseamWarning, match="Joined") as caught:
        fit = quick(data, "a", 2, islands="link")
    x, y = (data.to_crs(3035).distance(data.to_crs(3035).geometry[i]) for i in (2, 4))
    links = {frozenset(p) for p in fit._problem.pairs.tolist()}
    assert frozenset((2, x.drop(2).idxmin())) in links and frozenset((4, y.drop(4).idxmin())) in links
    assert len(caught) == 1 and connected(numbers(fit), fit._problem.pairs)


def test_places_that_touch_at_a_corner_are_neighbours_only_if_asked():
    data = squares(3, 3)
    assert len(quick(data, "a", 2)._problem.pairs) == 12
    assert len(quick(data, "a", 2, corners=True)._problem.pairs) == 20
    over = data.copy()
    over.geometry = over.buffer(0.01)  # overlapping, as in careless data: every pair that touched now shares an area
    assert len(quick(over, "a", 2)._problem.pairs) == 20
    apart = data.iloc[[0, 4]]
    with pytest.raises(GeoseamError, match="2 separate pieces.*touch at a corner; corners=True"):
        quick(apart, "a", 1)
    assert quick(apart, "a", 1, corners=True).summary["k"][0] == 1
    with pytest.raises(GeoseamError) as told:
        quick(data.iloc[[0, 2]], "a", 1)
    assert "corners" not in str(told.value)
    with pytest.raises(GeoseamError, match="nb already gives them"):
        quick(data, "a", 2, nb=sharing(data), corners=True)


def test_a_piece_that_touches_several_places_is_linked_to_the_first():
    data = squares(3, 3).iloc[[0, 4, 2, 6, 8]]  # a square in the middle, and one at each of its corners
    with pytest.warns(GeoseamWarning):
        pairs = quick(data, "a", 2, islands="link")._problem.pairs
    assert pairs.tolist() == [[0, 1], [1, 2], [1, 3], [1, 4]]


def test_shared_borders_are_measured():
    data = squares(2, 2)
    data.geometry = [shapely.box(0, 0, 1.5, 1), shapely.box(1.5, 0, 2, 1), *data.geometry[2:]]
    p = quick(data, "a", 2, border="length")._problem
    assert p.pairs.tolist() == [[0, 1], [0, 2], [0, 3], [1, 3], [2, 3]]
    assert p.border.tolist() == [1, 1, 0.5, 0.5, 1]
    degrees = irregular(60, crs=4326)
    metres = quick(degrees, "income", 2, border="length")._problem.border
    flat = quick(degrees.to_crs("+proj=laea +lat_0=40 +lon_0=-74.5 +ellps=WGS84"), "income", 2, border="length")._problem.border
    assert metres.sum() == pytest.approx(flat.sum(), rel=1e-3)
    corners = squares(2, 2).iloc[[0, 3]]
    with pytest.raises(GeoseamError, match="found no shared borders"):
        quick(corners, "a", 1, border="length", corners=True)


def test_heights_in_the_coordinates_do_not_matter():
    data = irregular(30)
    high = data.set_geometry(gpd.GeoSeries(shapely.force_3d(data.geometry.to_numpy(), 7.0), index=data.index, crs=data.crs))
    layer = gpd.GeoSeries([data.union_all().centroid.buffer(50_000)], crs=data.crs)
    options = dict(border="length", seams=seam(layer, kind="barrier"))
    assert quick(high, "income", 4, **options).labels.equals(quick(data, "income", 4, **options).labels)
    assert quick(high, "income", 4).regions.has_z.all()
