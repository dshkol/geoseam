"""A 30 x 30 map of places with two gradually changing values, divided into 12 regions."""

import geopandas as gpd
import numpy as np
import shapely

import geoseam
from geoseam import seam

r = np.random.default_rng(1)
row, col = (v.ravel() for v in np.indices((30, 30)))
income, rent = np.sin(row / 5), np.cos(col / 6)
places = gpd.GeoDataFrame(
    {
        "income": income + r.normal(size=900) * 0.3,
        "rent": rent + r.normal(size=900) * 0.3,
        "county": np.where(col < 14, "west", "east"),
    },
    geometry=shapely.box(col, row, col + 1, row + 1),
)
river = gpd.GeoSeries([shapely.LineString([(0, 12), (12, 16), (30, 18)])])

fit = geoseam.geoseam(places, ["income", "rent"], k=12, seams=[seam("county"), seam(river, name="river")], seed=1)
print(fit)
print()
print(fit.regions.drop(columns="geometry").round(2))

# The same places, measured a second time.
again = np.column_stack([income, rent]) + r.normal(size=(900, 2)) * 0.3
print(
    f"\nVariation left inside regions: {100 - fit.summary['variance_explained'][0]:.1f}% on the data used, "
    f"{geoseam.cost(again, fit.labels):.1f}% on a second measurement"
)
