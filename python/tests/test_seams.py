"""Which pairs a seam marks, what that changes, and seams that are never crossed. The maps are unit squares, with inner
points at .5, so which pairs a line marks is known."""

from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import shapely
from maps import connected, line, numbers, quick, sharing, squares

from geoseam import GeoseamError, GeoseamWarning, NoDivision, seam

quiet = pytest.mark.filterwarnings("ignore::geoseam.GeoseamWarning")


def marked(data, x, **options):
    p = quick(data, ["a", "b"], 4, seams=seam(x, **options))._problem
    return p.pairs, p.marks[:, 0]


def between(got, data, west):
    """The pairs on the seam are those that join column `west` to the one east of it."""
    pairs, on = got
    col = data["col"].to_numpy()[pairs]
    return (on == ((col.min(1) <= west) & (col.max(1) > west))).all()


def undivided(fit, side):
    return (pd.Series(np.asarray(side)).groupby(numbers(fit)).nunique() == 1).all()


@pytest.mark.parametrize("x, west", [(2.6, 3), (2.9, 3), (3, 3), (3.1, 3), (3.4, 3), (3.45, 3), (3.5, 3), (3.55, 4)])
def test_a_line_separates_the_inner_points_on_its_two_sides(x, west):
    data = squares(4, 6)
    assert between(marked(data, line((x, -1), (x, 5))), data, west)


def test_a_line_exactly_through_the_inner_points_of_a_row():
    data = squares(4, 6)
    pairs, on = marked(data, line((-1, 2.5), (9, 2.5)))
    row = data["row"].to_numpy()[pairs]
    assert on.sum() == 6 and (on == ((row.min(1) <= 2) & (row.max(1) > 2))).all()


def test_a_double_line_counts_once_not_as_crossed_and_crossed_back():
    data = squares(4, 6)
    road = pd.concat([line((2.95, -1), (2.95, 5)), line((3.05, -1), (3.05, 5))])
    assert between(marked(data, road), data, 3)
    assert between(marked(data, gpd.GeoSeries([road.union_all()])), data, 3)


def test_a_dead_end_marks_only_the_pairs_it_passes_between():
    data = squares(4, 6)
    pairs, on = marked(data, line((3, 0), (3, 1.9)))  # past rows 1 and 2
    col, row = (data[c].to_numpy()[pairs] for c in ("col", "row"))
    assert (on == ((row.sum(1) <= 4) & (col.min(1) == 3) & (col.max(1) == 4))).all()


def test_a_layer_in_another_crs_is_moved_to_that_of_the_data():
    data = squares(4, 6)
    data = data.set_geometry(data.scale(1000, 1000, origin=(0, 0)).translate(500_000, 4e6).set_crs(32617))
    road = line((503_000, 3_999_000), (503_000, 4_005_000), crs=32617).to_crs(4326)
    assert between(marked(data, road), data, 3)
    assert between(marked(data, gpd.GeoDataFrame({"name": ["road"]}, geometry=road)), data, 3)
    areas = gpd.GeoSeries(shapely.box([500_000, 503_000], 4e6, [503_000, 506_000], 4.004e6), crs=32617).to_crs(4326)
    assert between(marked(data, areas), data, 3)
    with pytest.raises(GeoseamError, match="both have a CRS, or neither"):
        marked(squares(4, 6), road)
    # what lies too far away to have coordinates in that CRS is left out, and said so
    world = pd.concat([road, line((0, 90), (105, 0), (195, 0), crs=4326)])
    with pytest.warns(GeoseamWarning, match="1 shape could not be moved"):
        assert between(marked(data, world), data, 3)
    with pytest.raises(GeoseamError, match="too far away"), pytest.warns(GeoseamWarning):
        marked(data, world[1:])


@quiet
def test_a_wide_river_is_an_area_or_a_barrier_if_asked():
    data = squares(4, 6)
    river = gpd.GeoSeries([shapely.box(2.7, -1, 3.3, 5)])
    assert between(marked(data, river, kind="barrier"), data, 3)
    pairs, on = marked(data, river)  # columns 3 and 4 lie in it, the others outside
    wet = data["col"].isin([3, 4]).to_numpy()[pairs]
    assert (on == (wet[:, 0] != wet[:, 1])).all()
    # every place it touches lies mostly outside it, which counties never do
    with pytest.warns(GeoseamWarning, match="8 of the 8 places given to its polygons lie mostly outside.*kind='barrier'"):
        marked(data, river)
    pond = gpd.GeoSeries([shapely.Polygon([(3, 0.5), (3.2, 1), (2.8, 1)])])  # its tip touches the way from column 3 to 4
    pairs, on = marked(data, pond, kind="barrier")
    assert on[(pairs == [2, 3]).all(1)].all()


def test_places_go_to_the_polygon_that_covers_most_of_them():
    data = squares(4, 6)
    areas = gpd.GeoSeries(shapely.box([0, 3.2], 0, [3.2, 6.4], 4))
    with pytest.warns(GeoseamWarning, match="4 of 24 places have more than a tenth"):
        assert between(marked(data, areas), data, 3)
    with pytest.warns(GeoseamWarning) as caught:
        assert between(marked(data, areas[:1]), data, 4)  # it reaches into column 4, which no other polygon covers
    assert any("8 places lie in none of its polygons" in str(w.message) for w in caught)
    halves = gpd.GeoSeries(shapely.box([0, 2.5], 0, [2.5, 6], 4))  # exactly half of column 3: the first polygon
    with pytest.warns(GeoseamWarning, match="more than a tenth"):
        assert between(marked(data, halves), data, 3)
    points = data.set_geometry(data.centroid)
    p = quick(points, "a", 3, nb=sharing(data), seams=seam(areas))._problem
    assert between((p.pairs, p.marks[:, 0]), data, 3)


def test_a_seam_is_a_column_or_values():
    data = squares(4, 6).set_axis([f"p{i}" for i in range(24)])
    data["side"] = np.where(data["col"] > 3, "east", "west")
    side = data["side"]
    for x in (
        "side",
        side,
        side.sample(frac=1, random_state=1),
        side.to_numpy(),
        side.to_list(),
        side.astype("category"),
        data["col"] > 3,
    ):
        assert between(marked(data, x), data, 3)
    assert quick(data, "a", 3, seams=seam(side)).seams["seam"].to_list() == ["side"]
    plain = pd.DataFrame(data.drop(columns="geometry"))
    assert quick(plain, "a", 3, nb=sharing(data), seams=seam("side")).seams["pairs"].to_list() == [4]


def test_seams_have_names_that_differ():
    data = squares(4, 6)
    data["north"] = data["row"] > 2
    road = line((3, -1), (3, 5))
    seams = [
        seam("north"),
        seam(road),
        seam("north", 2),
        seam(road.rename("road")),
        seam(gpd.GeoDataFrame(geometry=road)),
        seam(road, name="A1"),
    ]
    want = ["north", "layer 1", "north 1", "road", "layer 2", "A1"]
    assert quick(data, "a", 3, seams=seams).seams["seam"].to_list() == want
    assert quick(data, "a", 3, seams=[seam(data.boundary.geometry[:1], name="x")] * 2).seams["seam"].to_list() == [
        "x",
        "x 1",
    ]


def test_strength_draws_borders_to_the_seam_and_passes_1():
    data = squares(4, 6)
    side = (data["col"] > 3).to_numpy()
    along = [quick(data, ["a", "b"], 5, simplicity=0.8, seams=seam(side, s)).summary["along_seams"][0] for s in (0, 3)]
    assert along[1] > along[0]
    assert undivided(quick(data, ["a", "b"], 4, simplicity=3, seams=seam(side, 4)), side)


def test_what_a_border_on_a_seam_counts_is_what_the_documentation_says():
    data = squares(4, 6)
    col, row = data["col"].to_numpy(), data["row"].to_numpy()
    seams = [seam(col > 3, 0.5), seam(row > 2, 3), seam(col > 1, never_cross=True)]
    fit = quick(data, "a", 3, simplicity=0.5, seams=seams)
    p = fit._problem
    strength = np.maximum(0.5 * p.marks[:, 0], 3 * p.marks[:, 1])
    assert np.allclose(p.prices(), 50 / len(p.pairs) * (1 - strength)) and p.prices().min() < 0
    assert fit.seams["pairs"].to_list() == [4, 6, 4]


def test_seams_with_simplicity_0_are_an_error_unless_never_crossed():
    data = squares(4, 6)
    north = (data["row"] > 2).to_numpy()
    with pytest.raises(GeoseamError, match=r"simplicity=0.*default of 0\.4"):
        quick(data, "a", 3, simplicity=0, seams=seam(north))
    assert undivided(quick(data, "a", 3, simplicity=0, seams=seam(north, never_cross=True)), north)


@pytest.mark.parametrize("k", [2, 5, (1, 6)])
def test_never_cross_holds_for_columns_lines_and_polygons(k):
    data = squares(4, 6)
    road = line((3.1, -1), (3.1, 5))
    for s in (
        seam((data["col"] > 3).to_numpy(), never_cross=True),
        seam(road, never_cross=True),
        seam(road.buffer(0.1), never_cross=True, kind="barrier"),
    ):
        fit = quick(data, ["a", "b"], k, seams=s)
        assert undivided(fit, data["col"] > 3) and connected(numbers(fit), sharing(data))


def test_never_cross_that_leaves_too_many_areas_says_so():
    data = squares(4, 6)
    with pytest.raises(NoDivision, match="4 separate areas, more than the 3 regions.*raise k to 4"):
        quick(data, "a", 3, seams=seam("row", never_cross=True))
    corner = seam(line((1, -1), (1, 1), (-1, 1)), never_cross=True)
    with pytest.raises(NoDivision, match="place 0, cut off"):
        quick(data, "a", 1, seams=corner)
    with pytest.warns(GeoseamWarning, match="cuts place 0 off"):
        fit = quick(data, "a", 3, seams=corner)
    assert (numbers(fit) == 0).sum() == 1
    with pytest.raises(NoDivision, match=r"below the min_size of 2. Too small: place 0 \(1 place\)"):
        quick(data, "a", 3, min_size=2, seams=corner)


def test_links_do_not_lead_across_a_seam_that_is_never_crossed():
    data = squares(4, 6)
    data = data[data["col"] != 3]
    road = seam(line((2.5, -1), (2.5, 5)), never_cross=True)
    with pytest.raises(NoDivision), pytest.warns(GeoseamWarning):
        quick(data, "a", 1, islands="link", seams=road)
    with pytest.warns(GeoseamWarning, match="Not joined, .* places 0, 1, 6, 7, 12, 13 and 2 more"):
        fit = quick(data, ["a", "b"], 4, islands="link", seams=road)
    assert undivided(fit, data["col"] > 3)


def test_a_piece_cut_off_inside_its_own_area_is_linked_within_it():
    data = squares(6, 6)
    data["county"] = np.where(data["col"] <= 3, "west", "east")
    data.loc[(data["row"] == 3) & (data["col"] <= 3), "a"] = np.nan  # places 12 to 14: the west falls into two pieces
    county = seam("county", never_cross=True)
    with pytest.warns(GeoseamWarning, match="same side.*: [678] to (18|19|20)"):
        fit = quick(data, "a", 2, min_size=9, na="omit", islands="link", seams=county)
    assert fit.regions["places"].to_list() == [15, 18]
    assert undivided(fit, data["county"])
    with pytest.raises(
        NoDivision, match=r"places 0, 1, 2, 6, 7, 8 \(6 places\).*min_size to 6.*islands='link'.*3 places with missing"
    ):
        quick(data, "a", 4, min_size=9, na="omit", seams=county)
    data.loc[[0, 1], "county"] = "corner"  # nothing else on its side: it stays apart, and the error says what to do
    with pytest.raises(NoDivision, match=r"places 0, 1 \(2,000 in weight\)"), pytest.warns(GeoseamWarning):
        quick(data, "a", 4, weight=data["row"] * 1000, min_size=9000, na="omit", islands="link", seams=county)


def test_a_piece_is_linked_past_the_end_of_a_barrier_not_across_it():
    data = squares(5, 5)
    data = data[~((data["row"] == 2) | ((data["row"] == 1) & (data["col"] == 5)))].reset_index(drop=True)
    # row 1, columns 1 to 4, is apart
    with pytest.warns(GeoseamWarning, match=r": 3 to 7\.$"):
        fit = quick(data, "a", 1, islands="link", seams=seam(line((-1, 1.5), (3.2, 1.5)), never_cross=True))
    assert fit.labels.nunique() == 1
    with pytest.warns(GeoseamWarning, match="Not joined.*places 0, 1, 2, 3"):
        fit = quick(data, "a", 2, islands="link", seams=seam(line((-1, 1.5), (9, 1.5)), never_cross=True))
    assert fit.regions["places"].to_list() == [4, 15]
    # both at once: the nearest place in the area is behind the wall
    half = seam((data["col"] <= 3).to_numpy(), never_cross=True)
    wall = seam(line((-1, 1.5), (2.2, 1.5)), never_cross=True)
    with pytest.warns(GeoseamWarning, match=r": 2 to 6, 3 to 7\.$"):
        fit = quick(data, "a", 2, islands="link", seams=[half, wall])
    assert undivided(fit, data["col"] <= 3)


def test_two_sides_are_not_joined_round_the_outside_of_the_map():
    bay = squares(4, 5)
    bay = bay[(bay["col"] < 3) | (bay["row"] != 2)].reset_index(drop=True)  # columns 3 to 5 of row 2 are water
    bay.loc[2, "a"] = np.nan  # row 1, column 3; columns 4 and 5 are cut off from their side
    shore = seam(line((-1, 1), (2, 1)), never_cross=True)
    with pytest.warns(GeoseamWarning, match=r": 1 to 3\.$"):
        fit = quick(bay, "a", 2, na="omit", islands="link", seams=shore)
    assert np.flatnonzero(numbers(fit) == 0).tolist() == [0, 1, 3, 4]


def test_a_layer_that_marks_nothing_or_nearly_everything_gives_a_warning():
    data = squares(4, 6)
    with pytest.warns(GeoseamWarning, match="separates no neighbouring places"):
        marked(data, line((50, 0), (50, 9)))
    streets = pd.concat([*(line((x, 0), (x, 4)) for x in range(1, 6)), *(line((0, y), (6, y)) for y in range(1, 4))])
    with pytest.warns(GeoseamWarning, match="nearly everywhere"):
        marked(data, streets)


def test_seams_that_make_no_sense_are_refused():
    data = squares(4, 6)
    road = line((3, 0), (3, 4))
    lake = road.buffer(0.1)
    both = pd.concat([road, lake])
    point = gpd.GeoSeries([shapely.Point(1, 1)])
    for x, options, match in [
        (point, {}, "points"),
        (point, dict(kind="barrier"), "points"),
        (both, {}, "mixes lines and polygons"),
        (road, dict(kind="areas"), "only polygons are areas"),
        (road[:0], {}, "empty layer"),
        ("col", dict(kind="barrier"), "not a layer"),
        ("river", {}, "no column 'river'"),
        ([1, 2, 3], {}, "each of the 24 places"),
        ([[1]] * 24, {}, "one (plain )?value"),
        (road[0], {}, "GeoSeries"),
        ([road[0]] * 24, {}, "GeoSeries"),
        (gpd.GeoDataFrame({"a": [1]}), {}, "without a geometry"),
    ]:
        with pytest.raises(GeoseamError, match=match):
            marked(data, x, **options)
    assert between(marked(data, both, kind="barrier"), data, 3)
    for bad in ("col", 3, ["col"], [seam("col"), None]):
        with pytest.raises(GeoseamError, match="must be a seam"):
            quick(data, "a", 3, seams=bad)
    for options in (dict(strength=-1), dict(strength="2"), dict(never_cross=1), dict(kind="area"), dict(name=3)):
        with pytest.raises(GeoseamError):
            seam("col", **options)
    with pytest.raises(GeoseamError):
        seam(None)
    with pytest.raises(GeoseamError, match="no geometry"):
        quick(pd.DataFrame(data.drop(columns="geometry")), "a", 3, nb=sharing(data), seams=seam(road))


def test_an_empty_list_of_seams_is_none():
    data = squares(3, 3)
    assert quick(data, "a", 2, seams=[]).labels.equals(quick(data, "a", 2).labels)


def test_seams_print_what_they_hold():
    assert repr(seam("county", strength=2)) == "<geoseam seam> county, strength 2"
    assert repr(seam(line((0, 0), (1, 1)), never_cross=True, name="river")) == "<geoseam seam> river, never crossed"


def test_the_message_for_a_seam_in_the_wrong_form_says_how_to_put_it_right():
    data = squares(4, 6).set_crs(32617)
    road = line((3, 0), (3, 4))
    for x, match in [
        ("roads.gpkg", "read_file"),
        (Path("maps/roads.shp"), "read_file"),
        (pd.DataFrame({"a": [1]}), "A layer is a GeoDataFrame"),
        (road.__geo_interface__, "A layer is a GeoDataFrame"),
        (road[0], r"GeoSeries\(\.\.\., crs"),
        (road, r"The seam has none.*set_crs"),
    ]:
        with pytest.raises(GeoseamError, match=match):
            marked(data, x)
    with pytest.raises(GeoseamError, match="The data has none"):
        marked(squares(4, 6), road.set_crs(32617))


def test_a_column_with_a_value_of_its_own_for_each_place_gives_a_warning():
    data = squares(4, 6)
    data["id"] = [f"place {i}" for i in range(24)]
    with pytest.warns(GeoseamWarning, match="different value for every place"):
        marked(data, "id")
    marked(data, "col")  # a GeoseamWarning is an error here
