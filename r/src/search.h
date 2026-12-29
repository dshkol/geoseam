// Annealing with three kinds of change: exchange, merge and split. See docs/algorithm.md.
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
      for (int i = 0; i < kBatch; i++) exchange(T);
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
      for (int i = 0; i < P.n; i++) {
        if ((i & 511) == 0 && meter.now() >= end) break;
        kept += exchange(0);
      }
      dry = kept ? 0 : dry + 1;
    }
    S.recount();
    consider(B);
    beta_ = beta; few_ = few; many_ = many;
  }

  // One place to the region of a random neighbour. True if it was made.
  bool exchange(double T) {
    meter.work.proposals++;
    if (!run_) { at_ = rng.below(P.n); run_ = 8; }   // eight in a row from a random place: neighbours are in the cache
    run_--;
    int v = at_;
    if (++at_ == P.n) at_ = 0;
    int d0 = P.off[v], deg = P.off[v + 1] - d0, p = P.p;
    if (!deg) return false;
    int a = S.lab[v], b = S.lab[P.nbr[d0 + rng.below(deg)]];
    if (a == b) return false;
    meter.work.scored++; meter.work.scoredValues += p;
    double ca = S.cnt[a], cb = S.cnt[b], cv = P.cnt[v];
    bool last = S.mem[a].size() == 1;
    if (last && S.k - 1 < fewest()) return false;
    double newA = S.ss[a] - 2 * S.dot(a, v) + P.xx[v], newB = S.ss[b] + 2 * S.dot(b, v) + P.xx[v];
    double dF = newB / (cb + cv) - S.ss[b] / cb - S.ss[a] / ca + (last ? 0 : newA / (ca - cv));
    double dCut = 0, dViol = 0;
    if (P.hasPrice) for (int e = d0; e < d0 + deg; e++) {
      int l = S.lab[P.nbr[e]];
      double c = P.price[e];
      dCut += l == a ? c : l == b ? -c : 0.0;   // no branches: a processor cannot foresee them
    }
    double d = -dF + dCut;
    if (P.hasLimits) {
      dViol = (last ? 0 : S.outside(S.wt[a] - P.w[v])) + S.outside(S.wt[b] + P.w[v]) - S.outside(S.wt[a]) - S.outside(S.wt[b]);
      d += beta_ * dViol;
    }
    if (last) d += countPrice(S.k - 1) - countPrice(S.k);
    if (d > 0) {
      if (T <= 0) return false;
      double z = d / T;
      if (z > 30 || rng.u() >= std::exp(-z)) return false;
    } else if (T <= 0 && d > -1e-11) return false;
    if (!last && !S.canLeave(v)) return false;
    const double* xv = P.row(v);
    double *sa = S.sum(a), *sb = S.sum(b);
    for (int c = 0; c < p; c++) { sa[c] -= xv[c]; sb[c] += xv[c]; }
    S.ss[a] = newA; S.ss[b] = newB; S.cnt[a] = ca - cv; S.cnt[b] = cb + cv; S.wt[a] -= P.w[v]; S.wt[b] += P.w[v];
    S.F += dF; S.cut += dCut; S.viol = std::max(0.0, S.viol + dViol);
    S.setRegion(v, b);
    if (last) { S.freeSlots.push_back(a); S.k--; }
    meter.work.kept++;
    return true;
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
    double dF = together / (S.cnt[r] + S.cnt[q]) - S.ss[r] / S.cnt[r] - S.ss[q] / S.cnt[q], dCut = -between(r, q);
    double dViol = P.hasLimits ? S.outside(S.wt[r] + S.wt[q]) - S.outside(S.wt[r]) - S.outside(S.wt[q]) : 0;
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
    growTree(r, m);

    // what lies below each edge of the tree: sum of x, weight, places, and price of the borders a cut there makes
    below_.assign(static_cast<size_t>(m) * p, 0); weight_.assign(m, 0); count_.assign(m, 0); border_.assign(m, 0);
    for (int i = 0; i < m; i++) {
      int v = M[i];
      std::copy_n(P.row(v), p, &below_[static_cast<size_t>(i) * p]);
      weight_[i] = P.w[v]; count_[i] = P.cnt[v];
      if (P.hasPrice) for (int e = P.off[v]; e < P.off[v + 1]; e++) {
        int u = P.nbr[e];
        if (S.lab[u] != r) continue;
        border_[i] += P.price[e];
        if (u < v) continue;
        int a = i, b = local_[u];   // from where its two ends meet upwards, this pair lies wholly below
        while (a != b) { if (depth_[a] < depth_[b]) std::swap(a, b); a = parent_[a]; }
        border_[a] -= 2 * P.price[e];
      }
    }
    const double* sr = S.sum(r);
    double whole = S.ss[r] / S.cnt[r], wasOutside = P.hasLimits ? S.outside(S.wt[r]) : 0;
    double bestD = 1e300, bestF = 0, bestCut = 0, bestViol = 0;
    int best = -1;
    for (int t = m - 1; t > 0; t--) {
      int i = order_[t], q = parent_[i];
      double a2 = 0, b2 = 0, *y = &below_[static_cast<size_t>(i) * p], *up = &below_[static_cast<size_t>(q) * p];
      for (int c = 0; c < p; c++) { double z = sr[c] - y[c]; a2 += y[c] * y[c]; b2 += z * z; up[c] += y[c]; }
      weight_[q] += weight_[i]; count_[q] += count_[i]; border_[q] += border_[i];
      double dF = a2 / count_[i] + b2 / (S.cnt[r] - count_[i]) - whole;
      double dViol = P.hasLimits ? S.outside(weight_[i]) + S.outside(S.wt[r] - weight_[i]) - wasOutside : 0;
      double d = -dF + border_[i] + beta_ * dViol;
      if (d < bestD) { bestD = d; best = i; bestF = dF; bestCut = border_[i]; bestViol = dViol; }
    }
    if (best < 0) return;
    gain_ += 0.05 * (std::fabs(bestD) - gain_);
    if (!accept(bestD + countPrice(S.k + 1) - countPrice(S.k), T)) return;
    side_.assign(m, 0); side_[best] = 1;
    vector<int> moving;
    for (int i : order_) {
      if (parent_[i] >= 0 && side_[parent_[i]]) side_[i] = 1;
      if (side_[i]) moving.push_back(M[i]);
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
  vector<int> order_, parent_, local_, from_, depth_;   // the tree of the last split, by position in the region
  vector<double> below_, weight_, count_, border_, key_;
  vector<char> side_, in_;
  vector<std::pair<double, int>> heap_;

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
  void growTree(int r, int m) {
    const vector<int>& M = S.mem[r];
    if (local_.empty()) local_.assign(P.n, -1);
    for (int i = 0; i < m; i++) local_[M[i]] = i;
    order_.clear(); heap_.clear();
    parent_.assign(m, -1); in_.assign(m, 0); from_.assign(m, -1); depth_.assign(m, 0); key_.assign(m, 1e300);
    auto later = [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a.first > b.first; };
    int root = rng.below(m);
    heap_.push_back({0, root}); key_[root] = 0;
    while (!heap_.empty()) {
      std::pop_heap(heap_.begin(), heap_.end(), later);
      int i = heap_.back().second;
      heap_.pop_back();
      if (in_[i]) continue;
      in_[i] = 1; parent_[i] = from_[i];
      if (from_[i] >= 0) depth_[i] = depth_[from_[i]] + 1;
      order_.push_back(i);
      if ((order_.size() & 4095) == 0) meter.poll();
      int v = M[i];
      const double* xv = P.row(v);
      for (int e = P.off[v]; e < P.off[v + 1]; e++) {
        int u = P.nbr[e];
        if (S.lab[u] != r) continue;
        int j = local_[u];
        if (in_[j]) continue;
        const double* xu = P.row(u);
        double d = 1e-9;
        for (int c = 0; c < P.p; c++) { double t = xv[c] / P.cnt[v] - xu[c] / P.cnt[u]; d += t * t; }
        d *= rng.u();
        if (d < key_[j]) { key_[j] = d; from_[j] = i; heap_.push_back({d, j}); std::push_heap(heap_.begin(), heap_.end(), later); }
      }
    }
  }
};

}  // namespace detail
}  // namespace geoseam
