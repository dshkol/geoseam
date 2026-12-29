// geoSEAM: divide places into connected regions that are as alike inside as possible.
// This is the whole public interface. Numbers in, numbers out: the core reads and writes no files,
// prints nothing, and keeps no state between calls, so calls may run side by side.
#pragma once
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace geoseam {

struct Problem {
  int n = 0;                        // places, numbered 0..n-1
  int p = 0;                        // variables
  std::vector<double> x;            // n * p values, all of place 0 first
  std::vector<int> from, to;        // pairs of neighbours, each pair once, in either order
  std::vector<double> price;        // cost of a border on each pair, in points (percent of all variation);
                                    // may be negative, which rewards a border there; empty: all free
  std::vector<double> weight;       // one per place, not negative; empty: 1 each
  double lower = -std::numeric_limits<double>::infinity();   // limits on the total weight of a region
  double upper = std::numeric_limits<double>::infinity();
  int k_min = 1, k_max = 1;         // regions allowed
  bool most_regions = false;        // as many regions as possible first, then the lowest cost
};

struct Options {
  uint64_t seed = 1;
  double effort = 1;                // work to do; 1 is what 5 min(1, n / 500) + 5 n / 1000 seconds give on the reference machine
  double seconds = 0;               // above 0: stop by the clock instead, and answers can vary from run to run
  int cores = 1;                    // threads to use. By effort the answer is the same with any number, only sooner
  std::function<bool()> interrupted;   // asked about every 0.05 s, in the thread that called solve; true stops the search
};

enum class Status { ok, bad_input, impossible, not_found, interrupted };

struct Answer {
  Status status = Status::not_found;
  std::string reason;               // why there is no answer
  std::vector<int> labels;          // region of each place, numbered 0.. in order of first appearance
  int k = 0;
  double cost = 0;                  // variation + the price of all borders
  double variation = 0;             // left inside regions, percent of all variation
  uint64_t moves = 0;               // moves tried
  double spent = 0;                 // work done, or seconds, in the unit of the search length asked for
};

// Without links between them, places fall into separate pieces; every piece gets at least one region.
Answer solve(const Problem& problem, const Options& options);

// `count` numbers from the normal distribution with mean 0 and spread 1, always the same for a seed. Not used by the
// search: the packages add them to the data to see which borders stay. Here, so that both add the same.
std::vector<double> noise(std::size_t count, uint64_t seed);

}  // namespace geoseam
