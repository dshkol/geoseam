"""geoSEAM: divide a map into connected regions of similar places.

import geoseam
from geoseam import seam

fit = geoseam.geoseam(tracts, ["income", "rent"], k=8, seams=seam("county", strength=2))
tracts["region"] = fit.labels
"""

from ._arrays import check, variance_explained
from ._checks import GeoseamError, GeoseamWarning, NoDivision
from ._fit import Fit, geoseam, regions
from ._seams import Seam, seam
from ._stability import Stability
from ._version import __version__

__all__ = [
    "Fit",
    "GeoseamError",
    "GeoseamWarning",
    "NoDivision",
    "Seam",
    "Stability",
    "__version__",
    "check",
    "geoseam",
    "regions",
    "seam",
    "variance_explained",
]
