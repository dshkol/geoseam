# How geoSEAM works

Written so that someone could rebuild it without reading the code. The settings are collected at the end.

## The problem

There are *n* places on a map, some of them neighbours, each with a list of values. Divide them into *k* regions so that every region is in one piece and places in the same region are as alike as possible.

"Alike" is measured by the **cost**: for every place, the squared distance between its values and the average values of its region, added up and given as a percentage of the same sum with the whole map as one region. A cost of 0 means all places in a region are identical; 100 means the regions explain nothing.

Places can also carry a weight, such as population, with a lower and an upper limit on the total weight of a region.

## The idea

Start with a rough map, change it a little at a time, and keep the changes that help. Two things make this work better than it sounds.

First, a change that makes the map worse is sometimes kept too. Early on this is common, later it is rare. This is **simulated annealing**, and it is how the search gets out of maps that no single small change can improve.

Second, the changes are not all small. Moving one place at a time can shift a border, but it cannot take a region from one corner of the map and put it in another. Joining two regions, and cutting another in two, can.

## The three changes

**Exchange.** Take a place and one of its neighbours at random. If they are in different regions, propose moving the place into its neighbour's region. If they are in the same region nothing happens, but the draw still counts as a proposal wherever this text counts proposals. The move is refused if it would leave the old region in more than one piece. To check that, search outward from the place's neighbours in the old region until the searches meet. If they have not met after looking at 40 places, refuse the move: a rare good move is lost, and a lot of time is saved. If the place was the only one in its region, the region disappears and the count falls by one.

**Merge.** Take a random place and a random neighbour, again until they are in different regions. Propose joining those two regions.

**Split.** Take the region of a random place, so large regions are chosen more often. Draw a random tree that connects all its places: grow it from a random place, always adding the cheapest link to a place not yet reached, where a link costs the squared distance between the two places' values times a fresh random number between 0 and 1. Links between similar places tend to be used, but the tree is different every time. Cutting any one link of a tree leaves two connected halves. Score all of these cuts, with the price for broken weight limits included, and propose the best one.

Nearly all proposals are exchanges. After every 8 × (n / k) of them, and at least 40, one merge or one split is proposed, on the toss of a coin. If the count of regions does not allow the one that comes up, nothing happens. A split takes time in proportion to the size of a region, so this keeps the two kinds of work in balance.

## Which changes are kept

A change that lowers the cost is kept. A change that raises it by *d* is kept with probability exp(−*d* / *T*), where *T* is the **temperature**. It starts at 100 / *n*, the average cost of one place when the whole map is one region, and falls by a constant factor per second to 3% of that.

Two prices are added to the cost while searching. The answer itself never pays them.

**The number of regions** may be one too low or one too high, never more. Merges and splits therefore do not have to come in pairs. Being one too low has a price and so has being one too high. Both start at zero in every annealing. After every *n* proposals, a price goes up by 0.85 of a step if the search is on that side at that moment, and down by 0.15 of a step if it is not. That balances when the search spends 15% of its time on each side. The step is the larger of 5% of the current temperature and 0.2% of the usual size of the cost change from a split, which is a running average over every split tried, each new one counting for 5%. A price may go below zero.

**Weight limits** may be broken during the search. A region outside its limits is charged for the distance outside, as a share of the middle of the two limits (or of the one limit, if there is only one). The price starts at twice the starting temperature of the annealing in hand. After every *n* proposals it is raised by 2% if any limit is broken, and lowered by 2% if none is. It is never let below 1% of the current temperature or above one million. The ceiling matters: without it the price can grow without end when the limits cannot be met.

After every *n* proposals the map is compared with the best one so far. Only maps with the right number of regions and every limit met count.

## One run

1. Choose *k* random places as seeds. Let the regions grow side by side, one place at a time, the lightest region first, until the map is full. A region takes the free neighbours of its oldest places first.
2. Anneal for 98% of the run's time.
3. Go back to the best map found, and make exchanges that lower the cost until none is left. These may not break a limit or change the number of regions.

A run that never meets the limits is thrown away.

## Combining runs

Different runs get different parts of the map right. Most of the time goes to a few runs, and the rest to combining their answers.

**The group.** One short run, 3% of the time, gives a first answer and shows how fast the computer is. It does not join the group. Call what is left of the time *R*.

- A run should last long enough for 10,000 × *n* × *s* proposals, where *s* is the average region size divided by 100, but never less than 1. Call that the wanted length.
- Give 40% of *R* to the group. It has as many runs as fit at the wanted length, but at least 5 and at most 24, all equally long. No run is longer than twice the wanted length; time left over goes to the children.
- If 5 runs would each get under 30% of the wanted length, make 3 runs instead and give them 85% of *R*.

**A child** is made from two different members of the group. Each is the better of two drawn at random; if both draws give the same member, the second is drawn again. The child gets a tenth of the time of a run, or 2% of *R* if that is less.

1. *Take the better half of each.* Where a set of regions in one parent covers exactly the same places as a set in the other, the two sets can be swapped freely. Find all such sets and take the best choice for each that gives the right number of regions in total. If the result is no better than the better parent, go on with the better parent. When the parents differ a lot there is often only one such set, the whole map, and this step does nothing.
2. *Search where the parents disagree.* Connected places that are together in both parents are glued into one piece. Anneal on the pieces, as if each were a place, for half of the child's time, starting from the map of step 1, which itself counts as an answer. The temperature runs from 50% to 3% of the usual starting temperature, times the number of places over the number of pieces.
   - "After every *n* proposals" and the 40 places of the connection check now count pieces. The spacing of merges and splits stays as it was on places.
   - Averages and costs still count places. The length of a link in a split's tree is measured between the averages of two pieces.
3. *Search everywhere, gently.* Anneal on the places for the other half, from 20% to 3% of the usual starting temperature. The best map this annealing finds may be worse than the one it started from. Apply step 1 to those two, so that each local change is kept only if it helped, and go on with the better.

Both annealings spend their last 5% on exchanges that lower the cost, as in a run.

The child replaces the member most like it among those that are no better than it. How unlike two maps are is the number of neighbouring pairs of places that are together in one and apart in the other. A child identical to a member, or worse than all of them, is dropped.

**The best of all regions seen.** Every region of the final map of every run and child is stored once, except those of the first short run. When there are more than 3,000, the quarter seen only in the most costly maps is dropped. After the first runs, and after every 20 children, look for the set of stored regions that covers each place exactly once, has the right number of regions, and costs less than the best answer so far. This is a set partitioning problem. Any exact method will do, stopped after one second. A better map found this way joins the group as a child would.

**Starting over.** When 3 children per member of the group have come in a row without one getting in, keep the best answer, replace the rest with new runs, and go on. At the end of the time, return the best answer seen.

## What matters and what does not

We switched parts off, one or two at a time, on 16 real maps.

- Splits and merges, or combining: **either one** gives nearly all of the lead over established methods. Without both, most of it is gone.
- Letting the number of regions stray by one gives nothing by itself. It is a simple way to have splits and merges.
- With splits and merges in place, combining lowers the cost by a further 0.2 to 0.3 points.

## Settings

| Setting | Value |
|---|--:|
| Temperature, start and end | 100 / *n*, 3 / *n* |
| Exchanges per merge or split | 8 × *n* / *k*, at least 40 |
| Places searched before an exchange is refused | 40 |
| Share of time wanted at one region too few, and at one too many | 15% each |
| Price of a broken weight limit | from 2 × the starting temperature, ± 2%, kept between 1% of the temperature and 1,000,000 |
| First short run | 3% of the time |
| Share of the rest for the first group | 40% |
| Runs in the group | 5 to 24 |
| Time for a child | 10% of a run, at most 2% of the whole |
| Stored regions | 3,000 |
| Children between searches of the stored regions | 20 |
| Children without success before starting over | 3 per member |

One thing that affects speed and not the method: places are numbered so that neighbours have nearby numbers, and exchanges are tried on eight places in a row before jumping to another part of the map. Computers read nearby memory much faster.
