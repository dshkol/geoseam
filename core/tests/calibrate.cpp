// What a unit of work costs on this machine: searches generated maps by the clock and prints the work
// counted next to the seconds it took. core/tests/calibrate.py fits the weights in core/src/meter.h to these.
//   calibrate ROWS COLS VARIABLES K PRICE LIMITS SECONDS SEED
#include <cstdio>
#include <cstdlib>
#include "../src/recombine.h"
using namespace geoseam;
using namespace geoseam::detail;

int main(int argc, char** argv) {
  if (argc < 9) return 2;
  int rows = atoi(argv[1]), cols = atoi(argv[2]), n = rows * cols;
  Problem q;
  Rng r(strtoull(argv[8], nullptr, 10));
  q.n = n; q.p = atoi(argv[3]); q.k_min = q.k_max = atoi(argv[4]);
  for (int v = 0; v < n; v++) for (int c = 0; c < q.p; c++) q.x.push_back(std::sin(0.1 * (v / cols) * (c + 1)) + std::cos(0.13 * (v % cols) + c) + r.u() + r.u());
  for (int v = 0; v < n; v++) {
    if (v % cols + 1 < cols) { q.from.push_back(v); q.to.push_back(v + 1); }
    if (v + cols < n) { q.from.push_back(v); q.to.push_back(v + cols); }
    if (v % cols + 1 < cols && v + cols < n && r.u() < 0.8) {   // most squares get a diagonal: about 5.6 neighbours each
      bool down = r.u() < 0.5;
      q.from.push_back(down ? v : v + 1); q.to.push_back(down ? v + cols + 1 : v + cols);
    }
  }
  if (atof(argv[5]) > 0) q.price.assign(q.from.size(), 100 * atof(argv[5]) / q.from.size());
  if (atoi(argv[6])) { q.lower = 0.6 * n / q.k_min; q.upper = 1.6 * n / q.k_min; }
  Meter meter(true, nullptr);
  Graph P;
  if (build(q, P, meter).status != Status::ok) return 3;
  Solver s(P, meter, 1);
  s.solve(atof(argv[7]));
  const Work& w = meter.work;
  printf("%.6f %d %d", meter.now(), n, q.p);
  for (uint64_t c : {w.proposals, w.scored, w.scoredValues, w.visited, w.kept, w.tree, w.treeValues, w.scanned}) printf(" %llu", static_cast<unsigned long long>(c));
  printf("\n");
}
