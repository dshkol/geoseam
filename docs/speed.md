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

## Stage 2: several cores (not started)

40% of the work is a population of independent runs, one after another today. Running them side by side changes the answers, so it is judged on quality at equal waiting time, by a rule to be written before it is tried. R allows two cores on CRAN by default.
