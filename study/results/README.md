# Results of v0.1.0

All of this was measured on the frozen tag `v0.1.0`; the released version is in [0.2.0/](0.2.0/README.md). Only similarity counted, which is `simplicity = 0` in the packages today; their default is 0.4.

Cost is the variation left inside regions, as a percentage of all the variation in the map. A lead is a difference in that percentage. Each map counts once: the mean over 8 regions, 20 regions and one region per 50 places, and over both ways round. Brackets are 95% intervals from resampling maps.

Files: [real-maps.csv](real-maps.csv) has every run of the main test, and [minimum-population.csv](minimum-population.csv) every run with a minimum population. `made_from` says which measurement the regions were made from.

## Main test

The pass mark, set before any run: a lead over the strongest established variant with an interval clear of zero, and ahead on at least 12 of 18 maps.

| geoSEAM against | Maps answered | Lead, data used | Lead, second measurement | Maps ahead |
|---|--:|---|---|--:|
| AZP annealing from REDCAP | 18 | 3.9 [2.7, 5.2] | 3.2 [2.0, 4.5] | 17 |
| The same, slow cooling | 18 | 5.1 [3.7, 6.6] | 4.2 [2.8, 5.6] | 17 |
| Ward (scikit-learn) | 18 | 5.5 [4.1, 6.9] | 4.5 [3.2, 5.9] | 17 |
| REDCAP, Ward linkage | 18 | 5.5 [4.1, 7.0] | 4.6 [3.2, 6.0] | 17 |
| REDCAP, average linkage | 18 | 6.5 [4.9, 8.2] | 5.4 [3.8, 6.9] | 17 |
| SKATER | 18 | 10.3 [7.5, 13.1] | 8.8 [6.3, 11.4] | 17 |
| AZP greedy | 15 | 6.0 [4.4, 7.6] | 4.9 [3.5, 6.3] | 15 |
| AZP tabu | 13 | 7.4 [5.4, 9.3] | 6.3 [4.6, 8.0] | 13 |
| AZP annealing | 7 | 4.0 [1.7, 6.6] | 3.4 [1.6, 5.6] | 7 |

The last three could not answer every map in the time given, and their averages use only the maps they did answer. SKATER, REDCAP and AZP are from rgeoda 0.1.1.

## Added after the main test

| Test | Lead, second measurement | Maps ahead |
|---|---|--:|
| Four more runs of the main comparison | 3.2 to 3.3 | the same 17 of 18 each time |
| AZP annealing from REDCAP, ten times the time | 2.7 [1.6, 3.8] | 15 of 16 |
| ARiSeL, ten times the time | 4.6 [3.1, 6.5] | 16 of 16 |
| Kong 2022, ten times the time | 7.8 [5.5, 10.1] | 14 of 14 |
| Minimum population, against AZP annealing from REDCAP | 6.1 [1.7, 12.5] | 4 of 4 |

Kong's code was converted from Python 2 to Python 3 and run on PyPy. It is not included here.

## Where the lead comes from

Versions of the solver with the number of regions held fixed throughout, on 16 maps, against AZP annealing from REDCAP:

| Version | Lead, second measurement | Maps ahead |
|---|---|--:|
| geoSEAM | 3.2 [1.9, 4.5] | 15 of 16 |
| Splits and merges, no combining | 3.1 [2.0, 4.4] | 15 of 16 |
| Combining, no splits or merges | 2.6 [1.5, 3.7] | 15 of 16 |
| Neither | 1.2 [-0.8, 2.7] | 13 of 16 |

## Limits

- The maps were chosen for variety by a written rule, not drawn at random. Fifteen of the 18 are in the Americas.
- Nine maps compare two periods, so real change is mixed with noise.
- Only variation inside regions is scored. Compactness and other aims are not.
- On six maps AZP annealing never improved on its REDCAP start in the time given. The ten-times run above shows how much of the lead is speed.
