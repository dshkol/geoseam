# geoseam: Divide a Map into Connected Regions of Similar Places

Groups the places on a map, such as counties or census tracts, into
connected regions that are as alike inside as possible. The number of
regions can be fixed or a range, regions can be held to limits on size
or population, borders can carry a price that makes regions compact, and
borders can be drawn towards existing lines such as county borders.
Shows how settled each border is when the data change a little. Works on
'sf' objects and data frames, in base R, 'tidyverse' pipelines and
'data.table'. The search is simulated annealing that exchanges places
and merges and splits regions, after the "ReCom" method of DeFord,
Duchin and Solomon (2021)
[doi:10.1162/99608f92.eb30390f](https://doi.org/10.1162/99608f92.eb30390f)
, with good answers combined.

## See also

Useful links:

- <https://dshkol.github.io/geoseam/>

- <https://github.com/dshkol/geoseam>

- Report bugs at <https://github.com/dshkol/geoseam/issues>

## Author

**Maintainer**: Dmitry Shkolnik <shkolnikd@gmail.com> \[copyright
holder\]
