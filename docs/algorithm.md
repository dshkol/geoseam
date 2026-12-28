# How geoSEAM searches

This describes the v2 search used by Python and R (command-line method `evolve`). The original [results](../results/README.md) belong to v0.1.0. A clock controls the search, so even the same seed can give different boundaries.

## What counts as a solution

Split a connected undirected graph of *n* places into connected regions. The number of regions must be in the requested inclusive range, which may be a single number. Each region's total weight must meet its limits. Weights default to one and do not weight the observations.

Minimize the sum of squared distances from places to their region means, as a percentage of that sum for one region. The interfaces center columns and by default divide each nonconstant column by its population standard deviation. Constant columns contribute zero. The solver centers again and rescales all coordinates together so total squared length is 100 (zero if constant). For region sums *s* and sizes *m*, cost is that total minus the sum of *s·s/m*. Update just the affected sums when moving places. The lab can also add 100 times lambda times the fraction of edge weight cut. Include that change in every score.

Relax each weight limit outward by five parts in ten billion for rounding. Drop a floor at or below the lightest place and a ceiling at or above the total. Tighten the count range by dividing total weight by the remaining ceiling (round up) and floor (round down). Reject an empty range. Call its integer midpoint rounded down *k*, replacing an upper endpoint of *n* before averaging by max(lower endpoint, min(*n*, max(2, floor(*n*/50)))).

## One run

Number places in breadth-first order starting from the last place reached by a breadth-first search from place zero. Choose *k* distinct uniform seeds. Keep a minimum heap of regions by weight. The lightest grows by taking the first free neighbour of its oldest place that still has one, in input order. Advance a cursor past examined neighbours. Add the new weight plus 1e−9 to the heap key. Retire exhausted regions.

Record the start if feasible. Anneal for 98% of the time left after growing. Return to the best feasible map and spend the remainder trying improving exchanges. Discard a run without a feasible map.

## Annealing

Start at temperature *U* = 100/*n*, falling geometrically in elapsed time to 0.03*U*. Accept any nonpositive change in cost including prices. Accept an increase *d* with probability exp(−*d*/temperature), rounded to zero for exchanges above 30 temperatures. Keep the region count within one of the allowed range and between one and the number of available places.

* **Exchange** a place into a uniform neighbour's region. Try eight consecutive places cyclically from each uniform random start. Internal draws count too. An emptied region disappears. Otherwise its remaining neighbours of the moved place must still connect inside the region without it. For degree up to 64 first try to prove this using just links among neighbours (skip scans from hubs above degree 64). Failing that, start a queue per same-region neighbour and expand one vertex per queue per round, uniting searches on contact. Accept connectivity only when all meet. Refuse above 256 starts, after 40 pops, or when a separate group runs dry.
* **Merge** the regions of a uniform place and a uniform neighbour. Try up to 50 independent pairs to find a boundary.
* **Split** the region containing a uniform place. Skip singletons. Grow a Prim tree from a uniform member. Key each edge by squared distance between endpoints plus 1e−9, multiplied by an independent uniform draw in [0,1). Accumulate subtree sums in reverse insertion order. Score cutting each parent edge including weight prices, keeping the first strict minimum. Propose that cut. Both sides stay connected.

After each batch of 500 exchanges add 500/max(40,8*n*/*k*) to a credit starting at zero. Spend every whole credit immediately on a fair coin toss between merge and split. A forbidden choice wastes the credit. Update time and temperature every eight batches, every batch on graphs of at least 10,000 vertices, where the clock is also checked before compound moves.

A sweep lasts ceil(vertex count/500) batches. At each sweep end and on exit compare feasible answers by cost without prices, requiring improvement over 1e−10 points. Recheck region sums for weight feasibility. Recount totals every 2,000 sweeps and on exit.

## Prices

Reset for each annealing. Update after each sweep.

* One region too few or too many incurs a separate price on each side. Both start at zero and can go negative. Add 0.85 of a step to the price for a side currently occupied and subtract 0.15 otherwise. The step is max(0.05 times temperature, 0.002 times recent split magnitude) plus 1e−12. Start magnitude at zero and move 5% toward the absolute best cut change before count prices on every scored split, accepted or refused.
* Sum the distance outside the weight limits for each region divided by the midpoint of the active limits or the sole limit. Multiply by a price starting at twice the starting temperature. Multiply by 1.02 when the sum exceeds 1e−10 and divide by 1.02 otherwise. Clamp between 1% of current temperature and a million.

For final exchanges use zero temperature and prices of a billion. Require a decrease of at least 1e−11, then check feasibility before saving. Stop after 30 consecutive blocks of one proposal per vertex on average without improvement, or at time.

## Sharing time

Reserve the greater of 0.12 seconds and 1% of the budget plus one microsecond per place for output. Reading, growth and individual moves can still overrun. Keep the best feasible answer globally.

1. Use 3% of available time for a pilot run outside the population. Estimate exchanges per second including polish but excluding growth (fallback 20 million). Target a duration *L* for 10,000*n* × max(1,*n*/(100 times pilot region count)) exchanges, using *k* if the pilot failed.
2. Of remaining time *R*, allocate 40% to as many runs of length *L* as fit, rounded down and clamped to 5–24. If each would get under 0.3*L*, use three runs and 85% instead. Divide evenly and cap run time at 2*L*. Retry failures while at least a fifth of a run remains. Duplicate starts may survive.
3. Each child gets the smaller of a tenth of a run and 2% of *R*, shortened to remaining time. Stop below half a child. For each parent take the better of two uniform members drawn with replacement. If the same member wins twice, redraw the second uniformly until different.

## A child

1. **Combine whole regions.** Join overlapping regions of opposite parents into components. Each component covers the same places whichever parent's regions are used. For each successive component retain the cheapest cumulative choice at each attainable count, then backtrack from the cheapest allowed total. The cost contributed by a region is minus its squared sum divided by its size plus half any incident cut cost. Skip for a single component or if component count times the width of possible total counts exceeds 50 million. Keep the better parent unless improved by more than about 1e−9 points.
2. **Search on pieces.** Contract each connected component of places together in both parents. Sum weights, counts, coordinates and parallel edge costs. Use original counts for means and scores, piece means for tree distances. Anneal from step 1 for half the child time, counting the start. For *m* pieces use 0.5*U* × *n/m* down to 0.03*U* × *n/m*. Sweeps and connectivity count pieces, compound spacing stays unchanged. Expand if improved.
3. **Refine on places.** Anneal from that answer for the other half, from 0.2*U* to 0.03*U*, without recording the start. Each child annealing reserves its last 5% for final exchanges. Apply step 1 to the pre-refinement and refined maps and retain the best.

Measure difference by the number of edges cut in only one map. Reject duplicates. Replace the closest member no better than the child if any. After three consecutive rejections per target population member, keep the global best and refill with fresh runs. If fewer than two members remain after refill, try one last run.
