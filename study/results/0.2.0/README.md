# How version 0.2.0 was tested

**The question.** Given the same map, the same variables and the same number of regions, which method puts places together that are most alike?

**The maps.** 18 real ones, of 160 to 10,849 places: crime, city service requests, jobs, crops, climate, elections, deaths, poverty and census figures. [study/maps/](../../maps/README.md) lists them. Each has two sets of measurements of the same places.

**The score.** Variance explained: how much of the variation between places lies between regions and not inside them, from 0 to 100. Regions were made from one set of measurements and scored on the other, then the other way round. Each map counts once, as an average over 8 regions, 20 regions and one region for every 50 places.

| Method | Average score |
|---|--:|
| geoSEAM, similarity only | 56.7 |
| geoSEAM, default options | 54.5 |
| AZP | 54.5 |
| Ward's method | 52.6 |
| SKATER | 48.8 |

AZP is the version with simulated annealing, started from the regions of REDCAP. That was the strongest of the established methods in the [first test](../README.md), which tried nine. AZP and SKATER are from rgeoda 0.1.1, the R package of GeoDa, and Ward's method is from scikit-learn. The averages use the 96 of 104 cases that every method finished; AZP did not finish the other 8.

**What this does not show**

- How geoSEAM does on maps it has never met. It was developed further after its first test on these same maps. The first test is the evidence for new maps: an early version, fixed before it saw any of them, led AZP by 3.2 points, Ward's method by 4.5 and SKATER by 8.8, scored on similarity only.
- That the regions exist in the world. A high score only says that places in a region are alike.
- That the same holds everywhere. The maps were chosen for variety, not at random, and most are in the Americas.

The rest of this page is the full record: the conditions, written down before the run, and what came out. It gives the results as variation *left inside* regions, which is 100 less the score, so lower is better there. "A price on borders", and `compactness` there, is the option that is called `simplicity` since the release. The `compactness` of the release came later and was not part of this test.

## The conditions, written before the run

The version was called 0.5.0 when this was run, a number used only during development. The search has not changed since.

The main test of `v0.1.0`, run again with the solver that is released. Written before the run, 30 December 2026.

- **The maps are not new.** They are the same 18, and the solver was developed further after they had been looked at. This run can show that the released version has not slipped, not that it would do as well on maps nobody has seen. That evidence remains the first run of `v0.1.0`.
- **Conditions** as before: 8 regions, 20 regions and one region per 50 places, made from one measurement and scored on the other, both ways round, 5 seconds plus 5 per 1,000 places, one core for every method, no price on borders. The rivals run again beside it: AZP annealing from REDCAP, Ward and SKATER.
- **The mark** is the one of the first test, on the second measurement: a lead over AZP annealing from REDCAP with a 95% interval clear of zero, and ahead on at least 12 of 18 maps.
- **Against `v0.1.0`,** run for run: it has slipped if the 95% interval of the difference lies wholly on the worse side of zero.
- **With default options,** `compactness = 0.4` and `effort = 1`, is reported beside it and has no mark: it pays for simpler shapes, and stops by effort.

## What came out

Everything above was written before the run; this was written after it. [real-maps.csv](real-maps.csv) has every run, and `summarise.py` makes the figures.

**The mark is met.** Variation left inside regions, in points of all the variation, on the second measurement:

| geoSEAM 0.2.0 against | Lead, similarity only | Maps ahead | Lead, default options | Maps ahead |
|---|--:|--:|--:|--:|
| AZP annealing from REDCAP | 2.2 [1.4, 3.1] | 17 of 18 | 0.0 [-0.5, 0.5] | 8 of 18 |
| Ward | 4.6 [3.3, 5.9] | 17 of 18 | 2.4 [1.5, 3.3] | 17 of 18 |
| SKATER | 8.9 [6.4, 11.4] | 17 of 18 | 6.7 [4.4, 9.1] | 18 of 18 |

Each lead here is over the cases that both methods finished. The averages at the top of the page are over the 96 cases that all of them finished, so differences between those are not the same: 5.7 points over SKATER there, and 6.7 here.

**It has not slipped.** Against `v0.1.0`, run for run, 0.2.0 leaves 0.06 points less on the second measurement [-0.03, 0.15], and 0.11 less on the data used [0.06, 0.17]. The one loss on similarity only is again deaths in European districts.

**AZP came closer than in the first test,** where the lead was 3.2 points. Here it was not held to its time: rgeoda cannot be stopped inside a run, and the script waits for at least one to end. On the five largest maps it ran past its time, on the US election map for up to 637 seconds with 20.5 allowed and on sea temperature for up to 852 with 59. That makes AZP look better than equal time would, and is not the whole difference: on Philadelphia and Phoenix it did 1.8 and 1.1 points better mostly within its time. Eight of its 104 runs, on the three largest of these maps, ended without an answer after ten minutes or more and are left out.

**The default options trade similarity for simpler shapes.** With `simplicity = 0.4` geoSEAM is level with AZP on similarity. On the eight maps of up to 700 places, with 8 and 20 regions, it separates far fewer neighbours to get there. This was looked at afterwards, and had no mark:

| | Neighbouring pairs separated | Variation left, data used |
|---|--:|--:|
| geoSEAM, similarity only | 36% | 43.5% |
| geoSEAM, default | 21% | 46.8% |
| AZP annealing from REDCAP | 33% | 45.9% |
| Ward | 26% | 49.0% |
| SKATER | 19% | 52.6% |

On very smooth maps the default of `simplicity` weighs more: on sea temperature it leaves 2.9% where 1.9% is possible. A lower `simplicity` suits such maps.
