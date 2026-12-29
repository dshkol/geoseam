# Making the core faster

Asked for by Dmitry on 28 December 2026. Two stages, judged separately. Baseline: `origin/main` at ea473f1, Apple M4 Pro, `-O2`.

## Where the time goes

Shares of the work counted at `effort = 1` on real maps of 158, 1,189 and 2,130 places, 8 and 24 regions, compactness 0.4:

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

**The rule.** `tools/cores.py`, on generated maps not used while the change was made, drawn by C0 after the code is final:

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
