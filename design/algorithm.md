# How geoSEAM works

This describes the search in enough detail to rebuild it without reading the code. The search is told how long to go on in one of two ways: seconds, in which case the same seed can give slightly different boundaries, or an amount of work, in which case it gives the same answer every time on the same build. Everything below that speaks of time or seconds means that measure. Work is counted as it is done (exchanges proposed, scored and made, places visited for connectivity, places in split regions, places passed over in set-up) and turned into seconds of one reference machine with fixed weights, which are in `src/meter.h`. `effort = 1` is `5 min(1, n / 500) + 5n / 1000` such seconds: small maps need less, and from 500 places on it is the same as the usual time limit, `5 + 5n / 1000` seconds.

The search can use several cores. How it is cut into jobs, and what may depend on the number of cores, is told at the end, under "Several cores".

## Problem and preprocessing

Partition an undirected graph of *n* places into connected regions. If the graph is in several separate pieces, each piece needs at least one region: the fewest and most regions the weight limits allow are then added up over the pieces, and growth places its first seeds one in each piece. The number of regions must lie in the requested inclusive range `[kmin, kmax]` (fixed when equal, `[1, n]` if omitted). Each place carries attribute values and a non-negative weight (default 1); each region's total weight must lie within any requested `[lower, upper]` limits. Weights constrain totals only and do not weight observations.

**Objective.** Minimize within-region sum of squared distances from region means, expressed as a percentage of total squared distance for one region. Python and R first zero exact constant columns (`min == max`), center each remaining column using max-abs prescaling (avoiding overflow/underflow), and by default divide each by its population standard deviation (`ddof = 0`). The C++ solver centers columns again with max-abs prescaling and multiplies all coordinates by `sqrt(100 / T)` where `T` is total squared norm (0 if constant), so total squared length `base` is 100 (or 0). For region coordinate sums *s* and place counts *m*, dissimilarity is `base - sum(|s|^2 / m)`. Each pair of neighbours may carry a price, in the same points, paid when a border runs between them. A price may be negative, which rewards a border there. The command line's `lambda > 0` with positive edge weights gives a pair the price `100 * lambda * weight / total weight`. For the lab's `"parts"` objective (maximize region count, then minimize cost), spend the first half of the budget on rounds of 4 runs, run `i = 0..3` at the count `k + floor((kmax - k) * i / 4)`, with `k = floor(0.7 * kmax)` (at least `kmin`) at first. So the runs are spread over what is left, and when little is left several are at the same count. Each run gets 2% of the budget, or a quarter of what is left of the half if that is less. After a round, `k` becomes the highest count reached plus 1; if the round reached none, `k` falls to `min(k - 1, floor(0.9 * k))` as long as there is no answer at all, and otherwise stays while the runs become 1.5 times as long. Stop above `kmax`. Then run `evolve` at the highest count reached for the second half.

**Compactness, in the packages.** The solver has no term for it. With `compactness = c > 0` the packages give it further columns with the location of each place: the centroid in map units, or for longitude and latitude the point on a unit sphere, rounded to `2^-33`. These are centred, not standardized, and multiplied by one factor so that their total squared length is `c` times that of the variables (1 times `c` if no variable varies). The solver then minimizes, in percent of `1 + c` times the variation of the variables, exactly variation left inside + `c` * sprawl, so prices are divided by `1 + c` (by `c` if no variable varies). Variance explained and sprawl are worked out afterwards from the labels.

**Bound tightening and ordering.** Reject tasks where `lower > upper * (1 + 1e-9)`, `upper == 0` with positive total weight `Wt`, or `lower > 0` with `Wt == 0`. Relax active bounds outward to `lo = lower * (1 - 5e-10)` and `hi = upper * (1 + 5e-10)`. Drop `lo` if `lower <= min(w)` and drop `hi` if `hi >= Wt`. Tighten `kmax = min(kmax, floor(Wt / lo + 1e-9))` when `lo > 0` and `kmin = max(kmin, ceil(Wt / hi - 1e-9))` when `hi` is active; reject immediately if `kmax < kmin`. Define starting count `kStart = floor((kmin + hi') / 2)` where `hi' = kmax` except when `kmax >= n`, in which case `hi' = max(kmin, min(n, max(2, floor(n / 50))))`.

Renumber vertices by breadth-first search from the last vertex reached by a BFS from vertex 0 (so neighbours lie close in memory), piece by piece; map labels back to `0..k-1` in order of first appearance. When only one answer exists (one region per piece, or one per place), return it without searching.

## Starting map and one run

**Growth.** Pick `kStart` distinct uniform random seeds and keep a min-heap of regions keyed by total weight. Repeatedly pop the lightest region and scan neighbours of its oldest queue vertex using a per-vertex edge cursor (input adjacency order) until claiming one unassigned neighbour, adding `w + 1e-9` to its heap key and pushing it back; retire exhausted regions.

**One run.** Record the grown map if feasible. Anneal for 98% of the time left after growth, then restore the best feasible map found and spend the remaining 2% polishing with single-place moves. Discard a run that finds no feasible map.

## Annealing

Temperature falls geometrically in wall-clock time from `T0 = 100 / N` (`N` = original place count) to `T1 = 0.03 * T0`. Accept any move with penalized cost change `d <= 0`, and any `d > 0` with probability `exp(-d / T)` (treated as 0 in exchanges when `d / T > 30`). Region count stays within `[max(1, kmin - 1), min(n, kmax + 1)]`.

- **Exchange:** Pick 8 consecutive places cyclically from each uniform random start, and a uniform neighbour of each place (internal pairs do nothing but still count as proposals). Propose moving the place to the neighbour's region. If it is the last place in its region, the region disappears; otherwise check that its remaining same-region neighbours stay connected without it: for degree ≤ 64 first run bitmask reachability over precomputed triangle adjacencies (skipping scans of hubs with degree > 64); if inconclusive, run simultaneous multi-source BFS (one queue per same-region neighbour, advancing one pop per queue per round and uniting on contact), refusing when there are ≥ 256 same-region neighbours, after 40 pops, or when a component runs dry.
- **Merge:** Try up to 50 independent `(uniform place, uniform neighbour)` pairs until finding two different regions, and propose joining them.
- **Split:** Pick the region of a uniform random place (skipping singletons). Grow a Prim spanning tree from a uniform member with edge keys `(squared distance between vertex means + 1e-9) * U[0, 1)`. Accumulate subtree sums bottom-up, score cutting every tree edge including weight prices, and propose the first strict minimum cut.

Exchanges run in batches of `BL = 500`. After each batch add `500 / kEvery` to a credit starting at 0, where `kEvery = 8 * max(5, n / kStart)`. Spend each whole credit immediately on a fair coin toss between merge and split (a forbidden choice wastes the credit). Check the clock and update temperature every 8 batches (every batch, and before compound moves, when `n >= 10,000`).

A sweep ends once `since >= vertex count` (i.e., `ceil(n / 500) * 500` proposals). At each sweep end and on exit, if the state is feasible (`k in [kmin, kmax]` and every region weight in `[lo, hi]`) and beats the best unpenalized cost by `> 1e-10`, recount all region sums from labels and re-verify feasibility and improvement before saving. Also recount every 2,000 sweeps.

## Prices and polish

Reset all prices at the start of each annealing; update after each sweep.

- **Region count:** Separate prices `gLo` (for `k < kmin`) and `gHi` (for `k > kmax`), both starting at 0 and allowed to go negative. Add `0.85 * eta` when on that side and subtract `0.15 * eta` otherwise, where `eta = max(0.05 * T, 0.002 * gain) + 1e-12`. `gain` starts at 0 and moves 5% toward `|best split change before count price|` on every scored split.
- **Weight limits:** Sum `(lo - W) / lo` for regions under `lo` plus `(W - hi) / hi` for regions over `hi`, multiplied by `beta` starting at `2 * T_start`. Multiply `beta` by `1.02` when violation `> 1e-10` and divide by `1.02` otherwise; clamp to `[0.01 * T, 1e6]`.

**Polish (`quench`).** From the best feasible state, run exchanges at `T = 0` with `beta = gLo = gHi = 1e9`, accepting only `d <= -1e-11`, stopping after 30 consecutive blocks of `n` proposals without improvement or at time (checking the clock every 512 proposals). Recount and verify feasibility before saving.

## Population and recombination

The command line reserves `max(0.12, 0.01 * deadline) + n * 1e-6` seconds for output.

1. **Pilot:** Spend 3% of available time on one run outside the population to get an initial answer and estimate `rate = proposals / seconds`, growth included (fallback `2e7`). Set target run length `L = 10,000 * n * max(1, n / (100 * k_ref)) / rate` (`k_ref` = pilot region count, or `kStart` if pilot failed).
2. **Population:** From remaining time `R`, allocate `0.4 * R` to `np = 4 * floor(min(24, 0.4 * R / L) / 4)` runs, at least 4. If `0.4 * R / np < 0.3 * L`, use `np = 3` and `0.85 * R` instead: where time is this short, a few longer runs are better than more. Cap each run at `2 * L`. Retry failed runs while more than `0.2 * tRun` remains.
3. **Children:** Each child gets `step = min(0.1 * tRun, 0.02 * R)` (clipped to remaining time); stop when no more than `0.5 * step` remains. Eight children are under way at a time: the parents of child `i` are chosen from the population as it is once child `i - 8` has been dealt with, and those of the first eight from the population as filled. Select two parents by 2-tournament (redrawing the second uniformly if identical to the first).
   - **Overlay search (first half of child time):** Contract connected components of places that share a region in both parents into *m* pieces, summing counts, weights, coordinates, and parallel edge costs. Starting from the better parent (recording it as an answer), anneal on pieces from `0.5 * T0 * (n / m)` to `0.03 * T0 * (n / m)` (last 5% polish), using `m` for sweeps and connectivity while keeping `kEvery` from places. Expand to places if improved by `> 1.1e-9`.
   - **Refinement (second half of child time):** Anneal on places from `0.2 * T0` to `0.03 * T0` (last 5% polish) without pre-recording the start, and keep the result if it improves.
4. **Replacement and restart:** Distance between two maps is the count of edges cut in one map but not the other. Drop a child at distance 0 from any member; otherwise replace the closest member no better than the child. After `3 * np` consecutive rejections give out no more children and deal with those under way (one that gets in resumes the giving out). Then, with time `t` left, keep only the global best and add `np` fresh runs of `min(tRun, 0.4 * t / np)` each, retried like the first ones; if that length is not above `0.2 * tRun`, keep the old members instead. Go on with children, and so on until the time is spent. If fewer than 2 members exist, spend the remaining time on one final run and offer its answer.

## Several cores

A **job** is one run or one child. It has its own random numbers, seeded with the next number of the search's generator when it is given out, its own length, and its own count of work, from 0. It reads the map and copies of its parents, and nothing else that can change.

**By work, the number of cores must not matter.** Jobs are given out in a fixed order, and their results are dealt with in that same order: added to the work done, offered as the best answer, placed in the population. A result that is ready too soon waits for those before it. At most `ahead` jobs are given out and not dealt with: the whole population when filling it, 8 children, 4 runs of a round. The next one is given out right after a result is dealt with and never at another moment, so the choice of parents, the time left and the random numbers are the same with any number of threads. The time left is the budget less the work of the jobs dealt with, less the full lengths of those given out. Threads take the waiting jobs in order. More threads than `ahead` have nothing to do.

There is no waiting for a round of children to end: a thread that is done takes the next child as long as the slowest is fewer than 8 behind.

**By the clock, all cores are to be busy.** There are as many jobs as threads, and a result is dealt with as soon as it is there. With `c` cores:

- `c` pilots side by side; `rate` is that of one core.
- The population's share is `0.4 * R * c` of core time. `np = c * floor(min(24, share / L) / c)`, at least 4 rounded up to a multiple of `c`; where time is short, 3 rounded up to a multiple of `c`, with `0.85 * R * c`. A run lasts `share / np`, at most `2 * L`, so the population takes the same part of the time as on one core.
- Fresh runs after a restart last at most `0.4 * t * c / np`.
- Rounds of `c` runs instead of 4 when looking for the most regions.
- No job goes on after the end of the search.

**Threads.** `cores - 1` threads are started for each phase and end with it; the thread that called works too. If the system gives fewer, the search goes on with those. Only the calling thread asks whether to stop, about every 0.05 s, also while it waits for the others. A yes, or an exception in any thread, sets a flag that every job looks at each time it looks at its own time; the first exception is passed on to the caller once all threads have ended.
