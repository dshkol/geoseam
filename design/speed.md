# Making the core faster

Done on 28 and 29 December 2026, in two stages, judged separately. Baseline: `origin/main` at ea473f1, Apple M4 Pro, `-O2`.

## Where the time goes

Shares of the work counted at `effort = 1` on real maps of 158, 1,189 and 2,130 places, 8 and 24 regions, simplicity 0.4:

| | Share |
|---|--:|
| Trial splits: a random spanning tree of a region, then the sums below each edge (`growTree`, `split`) | 24 to 41% |
| Set-up, recounts, merges, overlays (`scanned`) | 14 to 24% |
| Exchanges made | 14 to 21% |
| Exchanges scored between two regions | 7 to 17% |
| Exchanges proposed | 5 to 9% |
| Checking that a region stays connected | 3 to 16% |

`-O3 -mcpu=native` gains nothing. In `growTree` the squared distance between two neighbours is worked out anew each time though it never changes, and the binary heap of pairs takes much of the time.

## Stage 1: the same answers, sooner

- `python3 tools/same.py` must say that all 72 answers are the same, bit for bit: labels, cost, variation left, work counted and moves. So the order of random numbers, the order of every floating-point sum that reaches an answer, and what is added to `Work` stay as they are. The weights in `meter.h` stay too.
- What the check can see: a start temperature higher by a millionth changes 5 of 72 answers already at a tenth of the work. Adding up a dot product in reverse order changes none: a difference in the last digit almost never flips a decision. Such a change can pass; it is still to be avoided, and said if made.
- Speed is its last line: times as fast, geometric mean. Goal 1.5 or more; no group of cases slower than before by over 3%.
- C++14, no compiler flags beyond `-O2` (R sets its own), no intrinsics, no `-ffast-math`, no dependence on the machine. GCC, Clang and Visual Studio.
- Memory at most 1.5 times what it was.
- As short and readable as now where possible. A trick that gains under 2% is left out.

Done on 28 December 2026 (54a7e82): 72 of 72 the same, 1.51 times as fast.

## Stage 2: several cores

Written on 29 December 2026, before any change to the solver. Baseline: `origin/main` at 54a7e82.

**What the user sees.** One new option, `cores`. It changes how long a search by `effort` takes and never what it finds: the same seed gives the same regions at 1, 2 or 14 cores. So the plan of the search may not depend on `cores`; pieces of work are handed out by number, each with random numbers and an amount of work of its own, and gathered in the order of their numbers. This does change the answers of today's version once, for everyone. A search by `seconds` does more work in the same time with more cores, and its answers vary, as they do now.

**The rule.** `tools/cores.py`, on generated maps not used while the change was made, drawn by a reviewer after the code was final:

1. The same answer at 1, 2, 3, 4 and 7 cores, bit for bit.
2. At equal total work the cost is no worse than today's: the upper end of the 95% interval of the mean difference is below 0.05 points, and no kind of map is worse by more than 0.1 on average. For scale: two seeds of today's version differ by 0.044 on average, and geoSEAM's lead over the next best method on real maps was 0.8 to 3.6.
3. As many valid answers as today, and where as many regions as possible are asked for, no fewer in total than today less 0.5%.
4. At least 1.7 times as fast at 2 cores and 3 times at 4, geometric mean over the maps of `--part speed`; at one core no more than 5% slower than today.
5. Rules 2 and 3 also at a quarter of the effort, with twice the margins.

If 2 or 3 fails, today's search stays the default whatever the speed.

**Threads.**

- The function `interrupted` is called only from the thread that called `solve`: R allows nothing else. It is asked as often as now, and all threads stop within 0.2 s of a yes.
- No thread outlives `solve`, also when it is interrupted or memory runs out. An exception in a thread reaches the caller as it does today.
- `cores = 1` starts no thread. If the system refuses a thread, the search goes on with those it has.
- C++14 and `std::thread` only: no OpenMP, which Apple's compiler lacks. No warnings. Clean under ThreadSanitizer.
- Memory: the map is shared; each core may add what one search needs today.
- As short and readable as now where possible.

**What was measured while it was made** (29 December 2026, draws 1 to 5; the judgement was made on other maps, by a reviewer). The design is in [algorithm.md](algorithm.md), "Several cores".

Extra cost against 54a7e82 at equal work, in points, with 95% intervals:

| Maps | Effort 1 | Effort 1/4 |
|---|--:|--:|
| `tools/cores.py`, draws 1 to 3, without the 10,500 places | +0.001 (-0.004 to 0.006), 189 maps | -0.003 (-0.008 to 0.002), 189 maps |
| The 10,500 places alone, at a tenth of that work, draws 1 to 5 | -0.12 (-0.28 to 0.05), 15 maps | -0.21 (-0.84 to 0.41), 15 maps |
| `core/tests/effort.py`, 300, 900 and 2,500 places, fresh numbers | -0.006 (-0.041 to 0.030), 144 maps | +0.042 (0.006 to 0.077), 144 maps |
| The same, today's version against itself with other seeds | +0.018 (-0.016 to 0.053) | +0.012 (-0.019 to 0.043) |

Times as fast as 54a7e82 in `--part speed`, by draw:

| Draw | 1 core | 2 | 4 | 8 |
|--:|--:|--:|--:|--:|
| 1 | 0.97 | 1.80 | 3.27 | 3.99 |
| 3 | 0.99 | 1.82 | 3.37 | 3.99 |
| 4 | 1.00 | 1.82 | 3.30 | 4.44 |
| 5 | 0.98 | 1.81 | 3.26 | 4.27 |

- **Where cores do not help enough.** Where time is short for the size of the regions, the population is three long runs, which take most of the time: 1.5 times as fast at 2 cores, 2.6 at 4, and nothing more beyond. This is so at 10,500 places here, and at `effort = 1` for large maps in few regions. Above 4 cores the population of four also leaves cores idle.
- **80 variables at 1 core:** 11% slower than before at the same counted work. There a child takes 0.86 s for each second counted and a run 0.57 s, so a larger share of children shows on the clock. That is the likely cause; it was not followed up.
- **Tried and dropped:** four runs instead of three where time is short (worse by 0.9 points at 10,500 places and a quarter of the effort); 3, 4 or 16 children under way instead of 8 (no difference in cost that could be told from chance; 16 was no faster at 8 cores); restarts with runs of full length as before (a lone run at the end while the other cores wait: 1.66 times at 2 cores, 3.06 at 4).
- **As many regions as possible.** The maps called "most regions" in `core/tests/same.cpp` allow a range of numbers but do not set `most_regions`, so `tools/cores.py` does not test it. With a copy that sets it, and `k_max` at the number of places: 5,155 regions against 5,077 at a quarter of the effort (90 searches each) and 2,085 against 2,056 at effort 1 (36 each).
- **By the clock,** 20 maps, a tenth of the usual time: 0.38 points better at 2 cores than today's version, 0.48 at 4, 0.47 at 10, most of it on the largest maps. All within 1% of the time.
- **Stopping:** at up to 160,000 places, 40 variables and 10 cores, all threads were gone 0.04 s after a yes at most, and the question came at most 0.073 s apart.

**The judgement** (29 December 2026, 7466107 against 54a7e82). All rules hold.

| | Effort 1 | Effort 1/4 |
|---|--:|--:|
| Other maps, not shown to the author: extra cost, 70 maps | -0.036 (-0.072 to -0.004) | +0.018 (-0.024 to 0.063) |
| Allowed: upper end of the interval | 0.05 | 0.10 |
| Valid answers, new and old | 124 and 124 | 124 and 124 |

`tools/cores.py`, draw 6, not used before: -0.002 (-0.013 to 0.008) on 43 maps; the same answers at 1, 2, 3, 4 and 7 cores in 24 of 24 searches; 0.98 times as fast at 1 core, 1.80 at 2, 3.27 at 4, 4.25 at 8.

Seconds for a whole search at `effort = 1`, irregular maps, 6 variables, 10 regions, a price of 0.4, one map each:

| Places | 1 core | 2 | 4 |
|--:|--:|--:|--:|
| 100 | 1.1 | 0.6 | 0.3 |
| 500 | 4.8 | 2.5 | 1.4 |
| 1,000 | 5.9 | 3.1 | 1.7 |
| 3,000 | 12.2 | 6.4 | 3.5 |

## The R code around the core

Measured on 1 January 2027 with 0.2.0, Apple M4 Pro, sf 1.0, 2 cores.

- **Everything but the search** takes 0.5 s for the 3,106 US counties with 24 variables, where the search takes about 7, and 0.8 s for 11,875 hexagons. Over half of it is one call of GEOS that finds the neighbours. Left as it is.
- **`tidy()` of a `stability()` result,** which `plot()` also calls, worked out the line of each pair of neighbours in calls of its own. Now most pairs go through GEOS together, as in Python. `bench::mark()`, at least 10 runs, median:

| Map | Borders | Before | After |
|---|--:|--:|--:|
| US counties | 2,930 | 1.52 s | 0.67 s |
| Philadelphia, tracts | 1,031 | 0.53 s | 0.15 s |
| Vancouver, tracts, neighbours given | 151 | 0.08 s | 0.05 s |

The results are identical to those of 0.2.0 on six maps: these three, North Carolina in longitude and latitude with and without corners, and points. What is left is nearly all GEOS.
