# The Schuylkill River

The Schuylkill as the Census Bureau maps it, where it runs through the
counties of
[philadelphia](https://dshkol.github.io/geoseam/reference/philadelphia.md).
It is a polygon, as wide rivers often are, so give it to
[`seam()`](https://dshkol.github.io/geoseam/reference/seam.md) with
`as = "barrier"`.

## Usage

``` r
schuylkill
```

## Format

An sf object with one row and the columns `name` and `geometry`, in UTM
zone 18N (EPSG:26918).

## Source

U.S. Census Bureau, TIGER/Line 2019, area water.

## Examples

``` r
library(sf)
plot(st_geometry(philadelphia), border = "grey80")
plot(st_geometry(schuylkill), col = "steelblue", border = NA, add = TRUE)
```
