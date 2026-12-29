# The 18 maps

The map data is not in this repository. `bash study/maps/make.sh` downloads the sources, about 400 MB, and builds each map as two measurements of the same places in `study/maps/built`. Phoenix and Philadelphia need a free Census key in `CENSUS_API_KEY`. The rules for shares, missing values and separate pieces are at the top of [build.py](build.py).

| Map | Places | Values | The two measurements | Source |
|---|--:|---|---|---|
| us-climate | 3,104 | Monthly temperature and rain | Odd, even years 1991 to 2020 | NOAA nClimDiv |
| sea-temperature | 10,849 | Monthly sea-surface temperature | Odd, even years 1991 to 2020 | NOAA ERSST v5 |
| global-rain | 10,368 | Monthly rainfall | Odd, even years 1991 to 2020 | NOAA PSL, GPCP |
| mg-crops, pr-crops | 814, 376 | Crop yields, Minas Gerais and Paraná | Odd, even years 2005 to 2024 | IBGE table 1612 |
| ba-economy, sp-economy | 417, 644 | GDP by sector, Bahia and São Paulo state | 2010 to 2012, 2019 to 2021 | IBGE table 5938 |
| eu-deaths | 685 | Seasonal pattern of deaths | Odd, even years 2010 to 2019 | Eurostat |
| chi-crime, chi-311 | 273, 271 | Crimes, and service requests, by type | Odd, even weeks 2023 | City of Chicago |
| nyc-311 | 160 | Service requests by agency | Odd, even weeks 2023 | City of New York |
| us-election | 3,105 | Presidential vote and turnout | 2012, 2016 | GeoDa |
| us-homicide | 3,085 | Homicide rates and social conditions | 1980, 1990 | GeoDa |
| oaxaca-poverty | 570 | Poverty and services | 2010, 2020 | GeoDa |
| cook-jobs, atlanta-jobs | 1,200, 923 | Jobs by industry | 2018, 2019 | Census LODES |
| phoenix-census, philadelphia-census | 873, 933 | Income, age, education, housing | 2010 to 2014, 2015 to 2019 | Census ACS |

Sources change. NOAA puts a date in the names of its nClimDiv files, so the two links in [files.txt](files.txt) will need updating, and revised data will give slightly different maps. Each source has its own terms. No terms were found on the GeoDa pages, and the City of Chicago asks for its disclaimer to go with anything derived from its data.
