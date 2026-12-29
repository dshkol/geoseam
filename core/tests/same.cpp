// One line per case: what the solver answered, bit for bit, and how long it took. tools/same.py builds this
// against two versions of core/src and compares them.
//   same FIRST STEP SCALE [DRAW SEED CORES]     cases FIRST, FIRST + STEP, ...; effort is multiplied by SCALE, or is -SCALE
//   for all if SCALE is below 0 (a tenth of that from 10,000 places on). Another DRAW gives other maps, another SEED other
//   searches on the same maps. tools/cores.py uses these.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include "geoseam.h"

struct R { uint64_t s; double u() { s += 0x9E3779B97F4A7C15ull; uint64_t z = s; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return ((z ^ (z >> 31)) >> 11) / 9007199254740992.0; } };

struct Case { int rows, cols, p, k, k2; double price, effort; int kind; };   // kind: 0 plain, 1 limits, 2 most regions, 3 a map in two pieces, 4 uneven prices, some below zero, 5 a star with a hub of 300, 6 weights and no limits
static const Case cases[] = {
  {4, 5, 2, 3, 3, 0, 1, 0}, {8, 8, 1, 4, 4, .4, 1, 0}, {10, 16, 6, 8, 8, .4, 1, 0}, {10, 16, 6, 20, 20, 0, 1, 0}, {15, 20, 11, 8, 8, .4, .6, 0}, {15, 20, 3, 6, 12, .1, .5, 0},
  {20, 25, 80, 10, 10, .4, .3, 0}, {30, 33, 4, 8, 8, .4, .4, 0}, {30, 33, 5, 50, 50, 0, .4, 0}, {40, 50, 7, 8, 8, .4, .3, 0}, {40, 50, 2, 40, 40, .4, .3, 0}, {100, 105, 3, 20, 20, .4, .06, 0},
  {10, 20, 4, 8, 8, .4, 1, 1}, {25, 40, 3, 20, 20, 0, .4, 1}, {40, 50, 16, 12, 12, .4, .2, 1}, {10, 20, 3, 1, 30, .1, 1, 2}, {25, 40, 6, 1, 60, 0, .4, 2}, {20, 25, 4, 9, 9, .4, .5, 3},
  {20, 25, 5, 8, 8, .4, .5, 4}, {30, 33, 2, 15, 15, .8, .4, 4}, {1, 301, 3, 5, 5, .4, .5, 5}, {20, 25, 9, 12, 12, .2, .5, 6}, {12, 12, 13, 144, 144, .4, 1, 0}, {12, 12, 24, 1, 1, .4, 1, 0}};

// A version of the core from before there was a choice of cores has no such option.
template <class O> auto setCores(O& o, int c, int) -> decltype(o.cores = c, void()) { o.cores = c; }
template <class O> void setCores(O&, int, long) {}

int main(int argc, char** argv) {
  int first = atoi(argv[1]), step = atoi(argv[2]), N = 3 * sizeof(cases) / sizeof(cases[0]); double scale = atof(argv[3]);
  int draw = argc > 4 ? atoi(argv[4]) : 0, seed = argc > 5 ? atoi(argv[5]) : 0, cores = argc > 6 ? atoi(argv[6]) : 1;
  for (int c = first; c < N; c += step) {
    const Case& q = cases[c / 3];
    R r{static_cast<uint64_t>(1000 + c + 1000 * draw)};
    geoseam::Problem P;
    int n = P.n = q.rows * q.cols; P.p = q.p; P.k_min = q.k; P.k_max = q.k2;
    for (int v = 0; v < n; v++) for (int j = 0; j < q.p; j++) P.x.push_back(std::floor(1024 * (std::sin(.1 * (v / q.cols) * (j + 1)) + std::cos(.13 * (v % q.cols) + j) + r.u() + r.u())) / 1024);
    auto link = [&](int a, int b) {
      if (q.kind == 3 && (a % q.cols < q.cols / 2) != (b % q.cols < q.cols / 2)) return;
      P.from.push_back(a); P.to.push_back(b);
    };
    if (q.kind == 5) for (int v = 1; v < n; v++) { link(0, v); if (v + 1 < n && r.u() < .7) link(v, v + 1); }
    else for (int v = 0; v < n; v++) {
      bool right = v % q.cols + 1 < q.cols, down = v + q.cols < n;
      if (right) link(v, v + 1);
      if (down) link(v, v + q.cols);
      if (right && down && r.u() < .8) { if (r.u() < .5) link(v, v + q.cols + 1); else link(v + 1, v + q.cols); }
    }
    size_t m = P.from.size();
    if (q.price > 0) for (size_t e = 0; e < m; e++) P.price.push_back(100 * q.price / m * (q.kind == 4 ? 3 * r.u() - 1 : 1));
    if (q.kind == 1 || q.kind == 2 || q.kind == 6) for (int v = 0; v < n; v++) P.weight.push_back(1 + std::floor(9 * r.u()));
    if (q.kind == 1) { P.lower = 3. * n / q.k; P.upper = 8. * n / q.k; }
    if (q.kind == 2) P.lower = 5. * n / q.k2 * .8;
    geoseam::Options o; o.seed = 7 + c + 1000 * seed; o.effort = scale > 0 ? q.effort * scale : -scale * (n >= 10000 ? .1 : 1); setCores(o, cores, 0);
    auto t = std::chrono::steady_clock::now();
    geoseam::Answer a = geoseam::solve(P, o);
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
    uint64_t h = 1469598103934665603ull, bits[3];
    for (int l : a.labels) h = (h ^ static_cast<uint64_t>(l)) * 1099511628211ull;
    double v[3] = {a.cost, a.variation, a.spent}; memcpy(bits, v, sizeof v);
    printf("%d %d %016llx %016llx %016llx %016llx %llu %d %d %d %g %d %.6f\n", c, static_cast<int>(a.status), (unsigned long long)h, (unsigned long long)bits[0], (unsigned long long)bits[1], (unsigned long long)bits[2], (unsigned long long)a.moves, a.k, n, q.p, q.price, q.kind, s);
    fflush(stdout);
  }
}
