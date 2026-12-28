// How long a search has been going: by the clock, or by counting work, which is the same on every run.
#pragma once
#include <chrono>
#include <cstdint>
#include <functional>

namespace geoseam {
namespace detail {

struct Interrupted {};   // thrown by Meter, caught in solve()

// Work done so far. The hot loops add to these; Meter turns them into seconds of the reference machine.
struct Work {
  uint64_t proposals = 0;      // exchanges proposed
  uint64_t scored = 0;         // ... between two regions, so the cost change was worked out
  uint64_t scoredValues = 0;   // ... times the number of variables
  uint64_t visited = 0;        // places visited to see whether a region stays connected
  uint64_t kept = 0;           // exchanges made
  uint64_t tree = 0;           // places in the regions a split was tried on
  uint64_t treeValues = 0;     // ... times the number of variables
  uint64_t scanned = 0;        // places passed over in set-up, merges, recounts and overlays

  // Nanoseconds each takes, fitted on generated maps by tests/calibrate.py (Apple M4 Pro, clang -O2),
  // within a quarter of the clock on maps of 180 to 9,900 places and 2 to 80 variables. Changing a
  // weight changes every answer found by effort.
  double seconds() const {
    return 1e-9 * (1.5 * proposals + 9.0 * scored + 0.2 * scoredValues + 32.0 * visited + 90.0 * kept +
                   125.0 * tree + 3.2 * treeValues + 60.0 * scanned);
  }
};

class Meter {
  using Clock = std::chrono::steady_clock;
  Clock::time_point start_ = Clock::now(), asked_ = start_;
  bool byClock_;
  std::function<bool()> interrupted_;

 public:
  Work work;
  Meter(bool byClock, std::function<bool()> interrupted) : byClock_(byClock), interrupted_(std::move(interrupted)) {}

  // Lets the caller stop the search. Cheap enough for every few thousand steps of a long loop.
  void poll() {
    if (!interrupted_) return;
    Clock::time_point t = Clock::now();
    if (std::chrono::duration<double>(t - asked_).count() < 0.05) return;
    asked_ = t;
    if (interrupted_()) throw Interrupted();
  }
  double elapsed() const { return std::chrono::duration<double>(Clock::now() - start_).count(); }
  double now() {
    poll();
    return byClock_ ? elapsed() : work.seconds();
  }
};

}  // namespace detail
}  // namespace geoseam
