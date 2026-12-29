// The map inside the solver, the random numbers, and turning a Problem into a Graph.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>
#include <vector>
#include "geoseam.h"
#include "meter.h"

namespace geoseam {
namespace detail {
using std::vector;

struct Rng {   // xorshift128+
  uint64_t a, b;
  explicit Rng(uint64_t seed) {
    a = seed * 0x9E3779B97F4A7C15ull + 1;
    b = seed ^ 0xD1B54A32D192ED03ull;
    for (int i = 0; i < 8; i++) next();
  }
  uint64_t next() {
    uint64_t s1 = a, s0 = b, r = s0 + s1;
    a = s0;
    s1 ^= s1 << 23;
    b = s1 ^ s0 ^ (s1 >> 18) ^ (s0 >> 5);
    return r;
  }
  double u() { return static_cast<double>(next() >> 11) / 9007199254740992.0; }   // [0, 1)
  int below(int n) { return static_cast<int>(((next() >> 32) * static_cast<uint64_t>(n)) >> 32); }
};

// A vertex may stand for a group of places (`cnt` of them): then x is their sum, so the same search
// runs on contracted maps. Values are scaled so that squared distances are points, and `price` is in
// points too: cost = base - sum over regions of |sum x|^2 / count + price of every border.
struct Graph {
  int n = 0, p = 0;
  vector<int> off, nbr;         // neighbours of v: nbr[off[v]] .. nbr[off[v + 1] - 1]
  vector<double> price;         // of a border on each entry of nbr; any sign
  vector<double> x, xx, w, cnt;
  double base = 0;
  double lo = 0, hi = 1e300, loScale = 1, hiScale = 1;
  int kmin = 1, kmax = 1;
  bool mostRegions = false, hasPrice = false, hasLimits = false;
  double places = 0;            // places of the problem in all
  vector<int> orig;             // the problem's number for each vertex
  vector<int> piece;            // first vertex of each separate piece of the map, then n
  vector<double> apart;         // on each entry of nbr: squared distance between the means of the two places, + 1e-9
  vector<uint64_t> nadj;        // for degree <= 64: which neighbours of v are joined to its i-th neighbour

  int pieces() const { return static_cast<int>(piece.size()) - 1; }
  const double* row(int v) const { return &x[static_cast<size_t>(v) * p]; }

  void prepare(Meter& meter) {
    xx.assign(n, 0);
    for (int v = 0; v < n; v++) for (int c = 0; c < p; c++) xx[v] += row(v)[c] * row(v)[c];
    apart.assign(nbr.size(), 1e-9);
    for (int v = 0; v < n; v++) {
      if ((v & 4095) == 0) meter.poll();
      for (int e = off[v]; e < off[v + 1]; e++) {
        const double *xv = row(v), *xu = row(nbr[e]);
        double d = 1e-9;
        for (int c = 0; c < p; c++) { double t = xv[c] / cnt[v] - xu[c] / cnt[nbr[e]]; d += t * t; }
        apart[e] = d;
      }
    }
    nadj.assign(nbr.size(), 0);
    vector<int> at(n, -1);
    for (int v = 0; v < n; v++) {
      if ((v & 4095) == 0) meter.poll();
      int dv = off[v + 1] - off[v];
      if (dv <= 1 || dv > 64) continue;
      for (int e = off[v]; e < off[v + 1]; e++) at[nbr[e]] = e - off[v];
      for (int e = off[v]; e < off[v + 1]; e++) {
        int u = nbr[e], i = e - off[v];
        if (off[u + 1] - off[u] > 64) continue;   // hubs would make this quadratic
        uint64_t m = 0;
        for (int g = off[u]; g < off[u + 1]; g++) {
          int j = at[nbr[g]];
          if (j >= 0) { m |= 1ull << j; nadj[off[v] + j] |= 1ull << i; }
        }
        nadj[e] |= m;
      }
      for (int e = off[v]; e < off[v + 1]; e++) at[nbr[e]] = -1;
    }
    meter.work.scanned += 4 * static_cast<uint64_t>(n);
  }
};

struct Verdict { Status status = Status::ok; std::string reason; };

inline std::string num(double v) {   // short, and the same everywhere
  std::string s = std::to_string(v);
  while (!s.empty() && s.back() == '0') s.pop_back();
  if (!s.empty() && s.back() == '.') s.pop_back();
  return s;
}

inline Verdict checkInput(const Problem& Q) {
  auto bad = [](const char* why) { return Verdict{Status::bad_input, why}; };
  size_t n = static_cast<size_t>(Q.n), m = Q.from.size();
  if (Q.n < 1) return bad("there are no places");
  if (Q.p < 0 || Q.x.size() != n * static_cast<size_t>(Q.p)) return bad("x must hold n * p values");
  if (Q.to.size() != m || m > static_cast<size_t>(std::numeric_limits<int>::max() / 2)) return bad("from and to must have one entry per pair");
  if (!Q.price.empty() && Q.price.size() != m) return bad("price must have one entry per pair");
  if (!Q.weight.empty() && Q.weight.size() != n) return bad("weight must have one entry per place");
  if (Q.k_min < 1 || Q.k_max < Q.k_min) return bad("k must satisfy 1 <= k_min <= k_max");
  if (std::isnan(Q.lower) || std::isnan(Q.upper)) return bad("a limit is not a number");
  for (double v : Q.x) if (!std::isfinite(v)) return bad("x has a value that is missing or infinite");
  for (double v : Q.price) if (!std::isfinite(v)) return bad("price has a value that is missing or infinite");
  double total = 0;
  for (double v : Q.weight) { if (!std::isfinite(v) || v < 0) return bad("weight has a value that is negative, missing or infinite"); total += v; }
  if (!std::isfinite(total)) return bad("the weights are too large to add up");
  for (size_t e = 0; e < m; e++) {
    if (Q.from[e] < 0 || Q.from[e] >= Q.n || Q.to[e] < 0 || Q.to[e] >= Q.n) return bad("a pair names a place that does not exist");
    if (Q.from[e] == Q.to[e]) return bad("a pair joins a place to itself");
  }
  return {};
}

// Values centred and scaled so that all variation together is 100. Scaling by the largest value first
// keeps squares from overflowing or vanishing.
inline void scaleValues(Graph& P) {
  size_t n = P.n, p = P.p;
  double largest = 0, total = 0;
  for (size_t c = 0; c < p; c++) {
    double mx = 0, s = 0;
    for (size_t v = 0; v < n; v++) mx = std::max(mx, std::fabs(P.x[v * p + c]));
    if (mx == 0) continue;
    for (size_t v = 0; v < n; v++) s += P.x[v * p + c] / mx;
    double mean = s / static_cast<double>(n) * mx;
    bool same = true;
    for (size_t v = 1; v < n && same; v++) same = P.x[v * p + c] == P.x[c];
    if (same) mean = P.x[c];   // rounding must not turn a constant into variation
    for (size_t v = 0; v < n; v++) { double& y = P.x[v * p + c]; y -= mean; largest = std::max(largest, std::fabs(y)); }
  }
  if (largest > 0) for (double& y : P.x) { y /= largest; total += y * y; }
  double a = total > 0 ? std::sqrt(100.0 / total) : 0.0;
  P.base = 0;
  for (double& y : P.x) { y *= a; P.base += y * y; }
}

// Vertices are renumbered breadth first, piece by piece, so that neighbours lie close in memory.
inline void renumber(Graph& P, vector<int>& from, vector<int>& to) {
  int n = P.n, p = P.p;
  vector<vector<int>> ad(n);
  for (size_t e = 0; e < from.size(); e++) { ad[from[e]].push_back(to[e]); ad[to[e]].push_back(from[e]); }
  vector<char> seen(n, 0), placed(n, 0);
  auto breadthFirst = [&](int s, vector<char>& in, vector<int>& o) {
    size_t h = o.size();
    o.push_back(s); in[s] = 1;
    for (; h < o.size(); h++) for (int u : ad[o[h]]) if (!in[u]) { in[u] = 1; o.push_back(u); }
  };
  P.orig.clear(); P.piece.clear();
  vector<int> first;
  for (int s = 0; s < n; s++) if (!seen[s]) {
    breadthFirst(s, seen, first);
    P.piece.push_back(static_cast<int>(P.orig.size()));
    breadthFirst(first.back(), placed, P.orig);
  }
  P.piece.push_back(n);
  vector<int> now(n);
  for (int i = 0; i < n; i++) now[P.orig[i]] = i;
  for (int& v : from) v = now[v];
  for (int& v : to) v = now[v];
  vector<double> x(P.x.size()), w(n);
  for (int i = 0; i < n; i++) {
    w[i] = P.w[P.orig[i]];
    std::copy_n(&P.x[static_cast<size_t>(P.orig[i]) * p], p, &x[static_cast<size_t>(i) * p]);
  }
  P.x.swap(x); P.w.swap(w);
}

// Limits on weight and what they, and the separate pieces, say about the number of regions.
inline Verdict setLimits(const Problem& Q, Graph& P) {
  auto no = [](std::string why) { return Verdict{Status::impossible, std::move(why)}; };
  double lo = Q.lower, hi = Q.upper;
  bool hasLo = lo > 0 && std::isfinite(lo), hasHi = std::isfinite(hi);
  if (Q.k_min > Q.n) return no(num(Q.k_min) + " regions cannot be made from " + num(Q.n) + " places");
  if (lo > hi * (1 + 1e-9) || hi < 0 || lo == std::numeric_limits<double>::infinity()) return no("the lower limit is above the upper limit");
  double total = 0, lightest = 1e300, heaviest = 0;
  for (double w : P.w) { total += w; lightest = std::min(lightest, w); heaviest = std::max(heaviest, w); }
  P.lo = hasLo && lo > lightest ? lo * (1 - 5e-10) : -1e300;
  P.hi = hasHi ? hi * (1 + 5e-10) : 1e300;
  if (heaviest > P.hi) return no("one place weighs " + num(heaviest) + ", above the upper limit of " + num(hi));
  if (P.hi >= total) P.hi = 1e300;
  P.hasLimits = P.lo > 0 || P.hi < 1e299;
  P.loScale = P.lo > 0 ? P.lo : 1.0;
  P.hiScale = P.hi < 1e299 ? P.hi : 1.0;
  double fewest = 0, most = 0;   // over the pieces, each of which needs regions of its own
  for (int g = 0; g < P.pieces(); g++) {
    double w = 0;
    for (int v = P.piece[g]; v < P.piece[g + 1]; v++) w += P.w[v];
    double room = P.piece[g + 1] - P.piece[g];
    if (P.lo > 0) room = std::min(room, std::floor(w / P.lo + 1e-9));
    double need = P.hi < 1e299 ? std::max(1.0, std::ceil(w / P.hi - 1e-9)) : 1.0;
    if (room < 1) return no(P.pieces() == 1 ? "all places together weigh " + num(w) + ", below the lower limit of " + num(lo)
                                            : "a separate piece of the map weighs " + num(w) + ", below the lower limit of " + num(lo));
    if (need > room) return no("no number of regions meets both weight limits");
    fewest += need; most += room;
  }
  if (P.pieces() > Q.k_max) return no("the map is in " + num(P.pieces()) + " separate pieces, more than the " + num(Q.k_max) + " regions allowed");
  if (fewest > Q.k_max) return no("the upper limit on weight needs at least " + num(fewest) + " regions, more than the " + num(Q.k_max) + " allowed");
  if (most < Q.k_min) return no("the lower limit on weight leaves room for at most " + num(most) + " regions, fewer than the " + num(Q.k_min) + " asked for");
  P.kmin = std::max(Q.k_min, static_cast<int>(fewest));
  P.kmax = std::min(std::min(Q.k_max, P.n), static_cast<int>(most));
  return {};
}

inline Verdict build(const Problem& Q, Graph& P, Meter& meter) {
  Verdict v = checkInput(Q);
  if (v.status != Status::ok) return v;
  int n = P.n = Q.n;
  size_t m = Q.from.size();
  P.p = std::max(1, Q.p); P.places = n; P.mostRegions = Q.most_regions;
  P.x = Q.p ? Q.x : vector<double>(n, 0.0);
  P.w = Q.weight.empty() ? vector<double>(n, 1.0) : Q.weight;
  P.cnt.assign(n, 1);
  scaleValues(P);
  meter.poll();
  vector<int> from = Q.from, to = Q.to;
  renumber(P, from, to);
  meter.poll();
  v = setLimits(Q, P);
  if (v.status != Status::ok) return v;
  P.hasPrice = std::any_of(Q.price.begin(), Q.price.end(), [](double c) { return c != 0; });
  P.off.assign(n + 1, 0);
  for (size_t e = 0; e < m; e++) { P.off[from[e] + 1]++; P.off[to[e] + 1]++; }
  for (int i = 0; i < n; i++) P.off[i + 1] += P.off[i];
  P.nbr.assign(2 * m, 0); P.price.assign(2 * m, 0);
  vector<int> at(P.off.begin(), P.off.end() - 1);
  for (size_t e = 0; e < m; e++) {
    int i = from[e], j = to[e];
    double c = Q.price.empty() ? 0.0 : Q.price[e];
    P.nbr[at[i]] = j; P.price[at[i]++] = c;
    P.nbr[at[j]] = i; P.price[at[j]++] = c;
  }
  vector<int> last(n, -1);
  for (int i = 0; i < n; i++) for (int e = P.off[i]; e < P.off[i + 1]; e++) {
    if (last[P.nbr[e]] == i) return {Status::bad_input, "a pair of neighbours is listed twice"};
    last[P.nbr[e]] = i;
  }
  P.prepare(meter);
  return {};
}

}  // namespace detail
}  // namespace geoseam
