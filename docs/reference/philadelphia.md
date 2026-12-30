# Census tracts around Philadelphia

The 998 census tracts of Philadelphia and the four Pennsylvania counties
around it, with estimates of the American Community Survey for 2015 to
2019. Values the Census Bureau does not publish are `NA`: ten tracts
have no residents, and others too few households for a median.

## Usage

``` r
philadelphia
```

## Format

An sf object with 998 rows and 13 columns, in UTM zone 18N (EPSG:26918):

- geoid:

  Census identifier of the tract.

- county:

  Bucks, Chester, Delaware, Montgomery or Philadelphia.

- population:

  Residents.

- income, income_moe:

  Median household income in dollars of 2019, and its margin of error.

- rent, rent_moe:

  Median gross rent per month in dollars, and its margin of error.

- home_value, home_value_moe:

  Median value of owner-occupied homes in dollars, and its margin of
  error.

- age:

  Median age in years.

- degree:

  Percent of residents aged 25 or over with a bachelor's degree or more.

- renters:

  Percent of occupied homes that are rented.

- geometry:

  Outline of the tract.

Margins of error are for 90 percent confidence, as published. Divide by
1.645 for the standard error.

## Source

U.S. Census Bureau: 2015-2019 American Community Survey 5-year
estimates, tables B01002, B01003, B15003, B19013, B25003, B25064 and
B25077, and the 2019 cartographic boundary file of census tracts. This
product uses Census Bureau data but is not endorsed or certified by the
Census Bureau.

## Details

Outlines are generalized and meant for maps of the whole area.
Neighbouring tracts still share their edges.

## See also

[schuylkill](https://dshkol.github.io/geoseam/reference/schuylkill.md),
the river that runs through the area.

## Examples

``` r
library(sf)
plot(philadelphia["income"], border = NA)
```
