// Annealing with three kinds of change: exchange, merge and split. See design/algorithm.md.
#pragma once
#include "state.h"

namespace geoseam {
namespace detail {

struct Search {
  static constexpr double kStart = 1.0, kEnd = 0.03;   // temperatures, in the variation one place carries at the start
  static constexpr double kStray = 0.15;   // share of sweeps wanted on each side of the allowed numbers of regions
  static constexpr double kPull = 0.002;   // step of the prices on the number of regions, in what a split is worth

  const Graph& P;
  Meter& meter;
  Rng rng;
  State S;
  double every;   // exchanges between attempts to change the number of regions

  Search(const Graph& graph, Meter& m, uint64_t seed, double every_) : P(graph), meter(m), rng(seed), every(every_) {}
  void begin(const vector<int>& labels) { S.init(P, meter, labels); }

  void consider(Best& B) {
    if (!S.feasible() || !better(P, S.k, S.cost(), B)) return;
    S.recount();
    if (S.feasible() && better(P, S.k, S.cost(), B)) { B.lab = S.lab; B.cost = S.cost(); B.k = S.k; B.ok = true; }
  }

  // Anneal from the present state until `end`, the temperature falling geometrically with time.
  void anneal(double end, Best& B, double hot, double cold) {
    const int kBatch = 500;
    double t0 = meter.now(), len = end - t0, r = std::log(cold / hot), T = hot, credit = 0;
    if (len <= 0) return;
    if (beta_ == 0) beta_ = 2 * hot;
    int batches = 0, since = 0, checkEvery = P.n >= 10000 ? 1 : 8;
    uint64_t sweeps = 0;
    while (true) {
      exchange(T, kBatch);
      for (credit += kBatch / every; credit >= 1; credit -= 1) {
        if (P.n >= 10000 && meter.now() >= end) break;
        if (rng.next() & 1024) merge(T); else split(T);
      }
      since += kBatch;
      if (since >= P.n) { since = 0; endSweep(T, B); if (++sweeps % 2000 == 0) S.recount(); }
      if (++batches % checkEvery == 0) {
        double now = meter.now();
        if (now >= end) break;
        T = hot * std::exp(r * (now - t0) / len);
      }
    }
    S.recount();
    consider(B);
  }

  // Exchanges that improve, from a valid state, until none is left.
  void polish(Best& B, double end) {
    double beta = beta_, few = few_, many = many_;
    beta_ = few_ = many_ = 1e9;
    for (int dry = 0; dry < 30 && meter.now() < end;) {
      int kept = 0;
      for (int i = 0; i < P.n && meter.now() < end; i += 512) kept += exchange(0, std::min(512, P.n - i));
      dry = kept ? 0 : dry + 1;
    }
    S.recount();
    consider(B);
    beta_ = beta; few_ = few; many_ = many;
  }

  // One place to the region of a random neighbour, `count` times. How many were made.
  int exchange(double T, int count = 1) {
    const int *off = P.off.data(), *nbr = P.nbr.data(), *lab = S.lab.data();
    const double *price = P.price.data();
    const int p = P.p, n = P.n;
    const int few = p < 8 ? p : 0;   // variables to take one by one
    const bool hasPrice = P.hasPrice, hasLimits = P.hasLimits;
    const double perT = T > 0 ? 1 / T : 0;
    Rng g = rng;
    int at = at_, run = run_, made = 0;
    uint64_t scored = 0;
    for (int i = 0; i < count; i++) {
      if (!run) { at = g.below(n); run = 8; }   // eight in a row from a random place: neighbours are in the cache
      run--;
      int v = at;
      at = at + 1 == n ? 0 : at + 1;
      int d0 = off[v], d1 = off[v + 1];
      if (d0 == d1) continue;
      int a = lab[v], b = lab[nbr[d0 + g.below(d1 - d0)]];
      if (a == b) continue;
      scored++;
      Region &A = S.reg[a], &B = S.reg[b];
      double cv = P.cnt[v];
      bool last = A.cnt == cv;   // whole numbers
      if (last && S.k - 1 < fewest()) continue;
      const double *xv = P.row(v);
      double *sa = S.sum(a), *sb = S.sum(b);
      double ta = 0, tb = 0;
      for (int c = 0; c < few; c++) { ta += sa[c] * xv[c]; tb += sb[c] * xv[c]; }
      if (few < p) { ta = dot(sa, xv, p); tb = dot(sb, xv, p); }   // apart, since compilers then take several values at a time
      double newA = A.ss - 2 * ta + P.xx[v], newB = B.ss + 2 * tb + P.xx[v];
      double partA = last ? 0 : newA / (A.cnt - cv), partB = newB / (B.cnt + cv);
      double dF = partB - B.part - A.part + partA;
      double dCut = 0, dViol = 0;
      if (hasPrice) for (int e = d0; e < d1; e++) {
        int l = lab[nbr[e]];
        double c = price[e];
        dCut += l == a ? c : l == b ? -c : 0.0;   // no branches: a processor cannot foresee them
      }
      double d = -dF + dCut;
      if (hasLimits) {
        dViol = (last ? 0 : S.outside(A.wt - P.w[v])) + S.outside(B.wt + P.w[v]) - S.outside(A.wt) - S.outside(B.wt);
        d += beta_ * dViol;
      }
      if (last) d += countPrice(S.k - 1) - countPrice(S.k);
      if (d > 0) {
        if (T <= 0) continue;
        double z = d / T;
        if (z > 30) continue;
        double u = g.u(), y = d * perT;
        if (u * (1 + y * (1 + 0.5 * y)) > 1 + 1e-9) continue;   // sooner known, and enough: exp(-z) < 1 / (1 + z + z^2 / 2)
        if (u >= std::exp(-z)) continue;
      } else if (T <= 0 && d > -1e-11) continue;
      if (!last && !S.canLeave(v)) continue;
      for (int c = 0; c < p; c++) { sa[c] -= xv[c]; sb[c] += xv[c]; }
      A = {A.cnt - cv, A.wt - P.w[v], newA, partA}; B = {B.cnt + cv, B.wt + P.w[v], newB, partB};
      S.F += dF; S.cut += dCut; S.viol = std::max(0.0, S.viol + dViol);
      S.setRegion(v, b);
      if (last) { S.freeSlots.push_back(a); S.k--; }
      made++;
    }
    rng = g; at_ = at; run_ = run;
    meter.work.proposals += count; meter.work.scored += scored; meter.work.scoredValues += scored * p; meter.work.kept += made;
    return made;
  }

  // Two neighbouring regions into one.
  void merge(double T) {
    if (S.k - 1 < fewest()) return;
    int r = -1, q = -1;
    for (int g = 0; g < 50 && r < 0; g++) {
      int v = rng.below(P.n), deg = P.off[v + 1] - P.off[v];
      if (!deg) continue;
      int u = P.nbr[P.off[v] + rng.below(deg)];
      if (S.lab[u] != S.lab[v]) { r = S.lab[v]; q = S.lab[u]; }
    }
    if (r < 0) return;
    double together = 0;
    for (int c = 0; c < P.p; c++) { double t = S.sum(r)[c] + S.sum(q)[c]; together += t * t; }
    double dF = together / (S.reg[r].cnt + S.reg[q].cnt) - S.reg[r].part - S.reg[q].part, dCut = -between(r, q);
    double dViol = P.hasLimits ? S.outside(S.reg[r].wt + S.reg[q].wt) - S.outside(S.reg[r].wt) - S.outside(S.reg[q].wt) : 0;
    if (!accept(-dF + dCut + beta_ * dViol + countPrice(S.k - 1) - countPrice(S.k), T)) return;
    if (S.mem[r].size() < S.mem[q].size()) std::swap(r, q);
    while (!S.mem[q].empty()) S.setRegion(S.mem[q].back(), r);
    S.sumRegion(r);
    S.F += dF; S.cut += dCut; S.viol = std::max(0.0, S.viol + dViol);
    S.freeSlots.push_back(q); S.k--;
  }

  // One region into two, at the best edge of a random spanning tree that favours links between
  // similar places (Prim's method on squared distance times a random factor).
  void split(double T) {
    if (S.k >= P.kmax + 1 || S.k >= P.n) return;
    int r = S.lab[rng.below(P.n)], p = P.p;
    const vector<int>& M = S.mem[r];
    int m = static_cast<int>(M.size());
    if (m < 2) return;
    meter.work.tree += m; meter.work.treeValues += static_cast<uint64_t>(m) * p;
    growTree(M);

    // what lies below each edge of the tree: sum of x, weight, places, and price of the borders a cut there makes
    below_.resize(static_cast<size_t>(m) * p); weight_.resize(m); count_.resize(m); border_.assign(m, 0);
    for (int i = 0; i < m; i++) {
      int v = order_[i];
      std::copy_n(P.row(v), p, &below_[static_cast<size_t>(i) * p]);
      weight_[i] = P.w[v]; count_[i] = P.cnt[v];
    }
    if (P.hasPrice) {
      above_.assign(m, 1);
      for (int i = 1; i < m; i++) if (i - parent_[i] < 64) above_[i] |= above_[parent_[i]] << (i - parent_[i]);
      for (int v : M) for (int e = P.off[v]; e < P.off[v + 1]; e++) {
        int u = P.nbr[e], a = rank_[v];
        if (S.lab[u] != r) continue;
        border_[a] += P.price[e];
        if (u < v) continue;
        border_[meet(a, rank_[u])] -= 2 * P.price[e];   // from where its two ends meet upwards, this pair lies wholly below
      }
    }
    const double* sr = S.sum(r);
    double whole = S.reg[r].part, wasOutside = P.hasLimits ? S.outside(S.reg[r].wt) : 0;
    double bestD = 1e300, bestF = 0, bestCut = 0, bestViol = 0;
    int best = -1;
    for (int i = m - 1; i > 0; i--) {
      int q = parent_[i];
      double a2 = 0, b2 = 0, *y = &below_[static_cast<size_t>(i) * p], *up = &below_[static_cast<size_t>(q) * p];
      for (int c = 0; c < p; c++) { double z = sr[c] - y[c]; a2 += y[c] * y[c]; b2 += z * z; up[c] += y[c]; }
      weight_[q] += weight_[i]; count_[q] += count_[i]; border_[q] += border_[i];
      double dF = a2 / count_[i] + b2 / (S.reg[r].cnt - count_[i]) - whole;
      double dViol = P.hasLimits ? S.outside(weight_[i]) + S.outside(S.reg[r].wt - weight_[i]) - wasOutside : 0;
      double d = -dF + border_[i] + beta_ * dViol;
      if (d < bestD) { bestD = d; best = i; bestF = dF; bestCut = border_[i]; bestViol = dViol; }
    }
    if (best < 0) return;
    gain_ += 0.05 * (std::fabs(bestD) - gain_);
    if (!accept(bestD + countPrice(S.k + 1) - countPrice(S.k), T)) return;
    side_.assign(m, 0); side_[best] = 1;
    vector<int> moving;
    for (int i = best; i < m; i++) {
      if (i > best) side_[i] = side_[parent_[i]];
      if (side_[i]) moving.push_back(order_[i]);
    }
    int q = S.newSlot();   // M is not valid beyond this line
    for (int v : moving) S.setRegion(v, q);
    S.sumRegion(r); S.sumRegion(q);
    S.F += bestF; S.cut += bestCut; S.viol = std::max(0.0, S.viol + bestViol); S.k++;
  }

 private:
  double beta_ = 0;              // price of weight outside the limits
  double few_ = 0, many_ = 0;    // prices of too few and too many regions; they may go below zero
  double gain_ = 0;              // what a split has lately been worth: the scale the prices move on
  int at_ = 0, run_ = 0;
  vector<int> order_, parent_;   // the tree of the last split: its places, each after its parent, and where in this order the parent is
  vector<int> rank_, from_;      // by place: where it is in the order, and where the parent it would have now is
  vector<int> open_;             // links from one place to places still outside the tree
  vector<double> below_, weight_, count_, border_;
  vector<double> key_;           // by place: of its best link to the tree so far; below 0 in the tree and outside the region
  vector<uint64_t> above_;       // bit j: the place j earlier in the order is on the way up to the root, or is the place itself
  vector<char> side_;
  struct Entry { double key; int place; };
  vector<Entry> heap_;           // places next to the tree, the smallest key first
  vector<int> slot_;             // by place: where it is in the heap

  int fewest() const { return std::max(1, P.kmin - 1); }
  double countPrice(int k) const { return k < P.kmin ? few_ * (P.kmin - k) : k > P.kmax ? many_ * (k - P.kmax) : 0.0; }
  bool accept(double d, double T) {
    if (d <= 0) return T > 0 || d < -1e-10;
    return T > 0 && rng.u() < std::exp(-d / T);
  }
  double between(int r, int q) const {   // price of the border between two regions
    if (!P.hasPrice) return 0;
    if (S.mem[r].size() > S.mem[q].size()) std::swap(r, q);
    double b = 0;
    for (int v : S.mem[r]) for (int e = P.off[v]; e < P.off[v + 1]; e++) if (S.lab[P.nbr[e]] == q) b += P.price[e];
    meter.work.scanned += S.mem[r].size();
    return b;
  }
  void endSweep(double T, Best& B) {
    consider(B);
    if (P.hasLimits) beta_ *= S.viol > 1e-10 ? 1.02 : 1 / 1.02;
    beta_ = std::min(1e6, std::max(0.01 * T, beta_));
    double step = std::max(0.05 * T, kPull * gain_) + 1e-12;
    few_ += step * ((S.k < P.kmin ? 1.0 : 0.0) - kStray);
    many_ += step * ((S.k > P.kmax ? 1.0 : 0.0) - kStray);
  }
  int meet(int a, int b) const {   // where the ways from two places up to the root of the tree come together
    while (true) {
      if (a > b) std::swap(a, b);
      uint64_t both = b - a < 64 ? above_[a] & above_[b] >> (b - a) : 0;
      if (both) return a - lowestBit(both);
      b = parent_[b];
    }
  }
  // A binary heap by hand: the place of the first can be given to a new entry straight away, and an entry
  // whose key falls can move up.
  void put(int i, Entry x) { heap_[i] = x; slot_[x.place] = i; }
  void rise(int i, Entry x) {   // x into position i or above
    for (; i > 0 && x.key < heap_[(i - 1) / 2].key; i = (i - 1) / 2) put(i, heap_[(i - 1) / 2]);
    put(i, x);
  }
  void sink(Entry x) {   // x into the first position or below
    int i = 0, n = static_cast<int>(heap_.size());
    for (int c = 1; c < n; c = 2 * i + 1) {
      if (c + 1 < n) c += heap_[c + 1].key < heap_[c].key;
      if (!(heap_[c].key < x.key)) break;
      put(i, heap_[c]); i = c;
    }
    put(i, x);
  }
  void growTree(const vector<int>& M) {
    if (key_.empty()) { key_.assign(P.n, -1); rank_.assign(P.n, 0); from_.assign(P.n, 0); slot_.assign(P.n, 0); }
    for (int v : M) key_[v] = 1e300;
    order_.clear(); parent_.clear(); heap_.clear();
    int root = M[rng.below(static_cast<int>(M.size()))];
    from_[root] = -1;
    heap_.push_back({0, root});
    while (!heap_.empty()) {
      int v = heap_[0].place;
      key_[v] = -1;
      int at = rank_[v] = static_cast<int>(order_.size());
      order_.push_back(v); parent_.push_back(from_[v]);
      if ((order_.size() & 4095) == 0) meter.poll();
      heap_[0].key = -1;   // v stays first until a new entry takes its place
      bool first = true;
      int deg = P.off[v + 1] - P.off[v], c = 0;
      if (static_cast<int>(open_.size()) < deg) open_.resize(deg);
      for (int e = P.off[v]; e < P.off[v + 1]; e++) { open_[c] = e; c += key_[P.nbr[e]] >= 0; }   // no branches
      for (int i = 0; i < c; i++) {
        int e = open_[i], u = P.nbr[e];
        double d = P.apart[e] * rng.u();
        if (d >= key_[u]) continue;
        bool fresh = key_[u] == 1e300;
        key_[u] = d; from_[u] = at;
        if (fresh && first) { sink({d, u}); first = false; continue; }
        if (fresh) { slot_[u] = static_cast<int>(heap_.size()); heap_.emplace_back(); }
        rise(slot_[u], {d, u});
      }
      if (!first) continue;
      Entry last = heap_.back();
      heap_.pop_back();
      if (!heap_.empty()) sink(last);
    }
  }
};

}  // namespace detail
}  // namespace geoseam
