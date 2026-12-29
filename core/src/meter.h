// How long a search has been going: by the clock, or by counting work, which is the same on every run.
#pragma once
#include <atomic>
#include <chrono>
#include <cstdint>
#include <functional>
#include <memory>
#include <thread>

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
  void add(const Work& o) {
    proposals += o.proposals; scored += o.scored; scoredValues += o.scoredValues; visited += o.visited;
    kept += o.kept; tree += o.tree; treeValues += o.treeValues; scanned += o.scanned;
  }
};

// Every job has a meter of its own, which counts the work of that job alone. The clock, and the word to stop,
// are the same for all meters of a search.
class Meter {
  using Clock = std::chrono::steady_clock;
  struct Common {
    Clock::time_point start = Clock::now(), asked = start;
    std::thread::id caller = std::this_thread::get_id();
    std::function<bool()> interrupted;
    std::atomic<bool> stop{false};
  };
  std::shared_ptr<Common> common_;

 public:
  const bool byClock;
  Work work;
  Meter(bool clock, std::function<bool()> interrupted) : common_(std::make_shared<Common>()), byClock(clock) { common_->interrupted = std::move(interrupted); }
  Meter fresh() const { return Meter(common_, byClock); }   // for one job

  // Lets the caller stop the search. Cheap enough for every few thousand steps of a long loop. The caller's
  // function is only ever called from the caller's thread; the others learn of it through stopAll.
  void poll() {
    Common& c = *common_;
    if (c.stop.load(std::memory_order_relaxed)) throw Interrupted();
    if (!c.interrupted || std::this_thread::get_id() != c.caller) return;
    Clock::time_point t = Clock::now();
    if (std::chrono::duration<double>(t - c.asked).count() < 0.05) return;
    c.asked = t;
    if (c.interrupted()) throw Interrupted();
  }
  void stopAll() { common_->stop = true; }
  double elapsed() const { return std::chrono::duration<double>(Clock::now() - common_->start).count(); }
  double now() {
    poll();
    return byClock ? elapsed() : work.seconds();
  }

 private:
  Meter(std::shared_ptr<Common> common, bool clock) : common_(std::move(common)), byClock(clock) {}
};

}  // namespace detail
}  // namespace geoseam
