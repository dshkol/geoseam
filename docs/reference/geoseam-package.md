# geoseam: Spatially Constrained Clustering with Flexible Control over Region Size, Shape and Boundaries

Implements geoSEAM, a regionalization algorithm that partitions
geographic units into spatially contiguous regions while minimizing
within-region variation across selected attributes. Supports a fixed or
variable number of regions, constraints on region size and population,
and configurable preferences for compactness, boundary simplicity and
alignment with existing geographic boundaries. Provides tools for
assessing the stability of regions and their boundaries under
perturbations of the input data. Designed for native integration with
'sf' and 'tidyverse' workflows. The algorithm uses simulated annealing
with exchange, split and merge operations, drawing on the recombination
approach of DeFord, Duchin and Solomon (2021)
[doi:10.1162/99608f92.eb30390f](https://doi.org/10.1162/99608f92.eb30390f)
, and combines solutions from multiple searches.

## See also

Useful links:

- <https://dshkol.github.io/geoseam/>

- <https://github.com/dshkol/geoseam>

- Report bugs at <https://github.com/dshkol/geoseam/issues>

## Author

**Maintainer**: Dmitry Shkolnik <shkolnikd@gmail.com> \[copyright
holder\]
