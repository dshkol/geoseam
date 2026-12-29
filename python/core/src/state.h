// A division of the map into regions that can be changed quickly.
#pragma once
#include <unordered_map>
#include "graph.h"

namespace geoseam {
namespace detail {

inline int lowestBit(uint64_t v) {   // v is not 0
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_ctzll(v);
#else
  int i = 0;
  for (int half = 32; half; half /= 2) if (!(v & ((1ull << half) - 1))) { v >>= half; i += half; }
  return i;
#endif
}

inline double dot(const double* a, const double* b, int p) {
  double t = 0;
  for (int c = 0; c < p; c++) t += a[c] * b[c];
  return t;
}

struct Region { double cnt = 0, wt = 0, ss = 0, part = 0; };   // places, weight, |sum of x|^2, and that over places

struct State {
  static const int kLimit = 40;   // places visited before the connectivity search gives up
  static const int kFan = 256;    // neighbours in the region it starts from at most

  const Graph* P = nullptr;
  Meter* meter = nullptr;
  vector<int> lab, pos;
  vector<vector<int>> mem;         // members of each region; an empty one is a free slot
  vector<Region> reg;
  vector<double> s;                // sum of x in each region
  vector<int> freeSlots;
  int k = 0;
  double F = 0, cut = 0, viol = 0;
  int limit = kLimit;

  const double* sum(int r) const { return &s[static_cast<size_t>(r) * P->p]; }
  double* sum(int r) { return &s[static_cast<size_t>(r) * P->p]; }

  // How far a region's weight is outside the limits, as a share of the limit it breaks.
  double outside(double W) const {
    return W < P->lo ? (P->lo - W) / P->loScale : W > P->hi ? (W - P->hi) / P->hiScale : 0.0;
  }
  double cost() const { return P->base - F + cut; }
  bool weightsOk() const {
    if (!P->hasLimits) return true;
    for (size_t r = 0; r < mem.size(); r++) if (!mem[r].empty() && (reg[r].wt < P->lo || reg[r].wt > P->hi)) return false;
    return true;
  }
  bool feasible() const { return k >= P->kmin && k <= P->kmax && weightsOk(); }

  void init(const Graph& graph, Meter& m, const vector<int>& labels) {
    P = &graph; meter = &m;
    int n = graph.n;
    lab.assign(n, 0); pos.assign(n, 0);
    std::unordered_map<int, int> id;
    for (int v = 0; v < n; v++) lab[v] = id.emplace(labels[v], static_cast<int>(id.size())).first->second;
    k = static_cast<int>(id.size());
    mem.assign(k, {}); freeSlots.clear();
    for (int v = 0; v < n; v++) { pos[v] = static_cast<int>(mem[lab[v]].size()); mem[lab[v]].push_back(v); }
    reg.assign(k, {}); s.assign(static_cast<size_t>(k) * graph.p, 0);
    mark.clear(); stamp = 0;
    meter->work.scanned += 4 * static_cast<uint64_t>(n);
    recount();
  }
  void sumRegion(int r) {
    int p = P->p;
    double* sr = sum(r);
    std::fill(sr, sr + p, 0.0);
    Region& R = reg[r] = Region();
    for (int v : mem[r]) {
      R.cnt += P->cnt[v]; R.wt += P->w[v];
      const double* xv = P->row(v);
      for (int c = 0; c < p; c++) sr[c] += xv[c];
    }
    for (int c = 0; c < p; c++) R.ss += sr[c] * sr[c];
    R.part = R.ss / R.cnt;
    meter->work.scanned += mem[r].size();
  }
  void recount() {   // everything from the labels, so that rounding cannot build up
    F = cut = viol = 0;
    for (size_t r = 0; r < mem.size(); r++) if (!mem[r].empty()) {
      sumRegion(static_cast<int>(r));
      F += reg[r].part;
      if (P->hasLimits) viol += outside(reg[r].wt);
    }
    if (!P->hasPrice) return;
    for (int v = 0; v < P->n; v++) for (int e = P->off[v]; e < P->off[v + 1]; e++) if (lab[P->nbr[e]] != lab[v]) cut += P->price[e];
    cut *= 0.5;
    meter->work.scanned += P->n;
  }
  int newSlot() {
    if (!freeSlots.empty()) { int r = freeSlots.back(); freeSlots.pop_back(); return r; }
    mem.emplace_back(); reg.emplace_back(); s.resize(s.size() + P->p, 0.0);
    return static_cast<int>(mem.size()) - 1;
  }
  void setRegion(int v, int b) {   // membership only
    vector<int>& A = mem[lab[v]];
    int q = pos[v], last = A.back();
    A[q] = last; pos[last] = q; A.pop_back();
    pos[v] = static_cast<int>(mem[b].size()); mem[b].push_back(v); lab[v] = b;
  }

  // Is region lab[v] still connected without v? A yes is certain. After `limit` places the search gives
  // up and says no: a long way round is not worth its time.
  bool canLeave(int v) {
    int a = lab[v], d0 = P->off[v], d1 = P->off[v + 1], deg = d1 - d0;
    if (deg <= 64) {   // most often the neighbours are joined to each other directly
      uint64_t in = 0;
      for (int i = 0; i < deg; i++) if (lab[P->nbr[d0 + i]] == a) in |= 1ull << i;
      if (!(in & (in - 1))) return true;
      uint64_t seen = in & (~in + 1), front = seen;
      while (front) {
        int i = lowestBit(front);
        front &= front - 1;
        uint64_t fresh = P->nadj[d0 + i] & in & ~seen;
        seen |= fresh; front |= fresh;
      }
      if (seen == in) return true;
    }
    // searches from every neighbour in the region, side by side, until they meet or one runs dry
    if (mark.empty()) mark.assign(P->n, 0);
    if (stamp > 2000000000) { std::fill(mark.begin(), mark.end(), 0); stamp = 0; }
    int g = 0, base = stamp + 1;
    for (int e = d0; e < d1; e++) {
      int u = P->nbr[e];
      if (lab[u] != a) continue;
      if (g == kFan) { stamp = base + g; return false; }
      if (static_cast<int>(queue.size()) <= g) { queue.emplace_back(); head.push_back(0); }
      queue[g].assign(1, u); head[g] = 0; join[g] = g; mark[u] = base + g; g++;
    }
    stamp = base + g;
    if (g <= 1) return true;
    int groups = g, seen = 0;
    bool alive[kFan];
    while (true) {
      for (int i = 0; i < g; i++) {
        if (head[i] >= queue[i].size()) continue;
        int u = queue[i][head[i]++];
        if (++seen > limit) return false;
        meter->work.visited++;
        int m = P->off[u + 1] - P->off[u], c = 0;
        if (static_cast<int>(sifted.size()) < m) sifted.resize(m);
        for (const int *t = &P->nbr[P->off[u]], *end = t + m; t < end; t++) {   // no branches: those few that may matter
          int inside = lab[*t] == a, other = *t != v, news = mark[*t] != base + i;
          sifted[c] = *t; c += inside & other & news;
        }
        for (int j = 0; j < c; j++) {
          int t = sifted[j];
          if (mark[t] >= base) {
            int ra = root(i), rb = root(mark[t] - base);
            if (ra != rb) { join[ra] = rb; if (--groups == 1) return true; }
          } else { mark[t] = base + i; queue[i].push_back(t); }
        }
      }
      std::fill(alive, alive + g, false);
      for (int i = 0; i < g; i++) if (head[i] < queue[i].size()) alive[root(i)] = true;
      for (int i = 0; i < g; i++) if (root(i) == i && !alive[i]) return false;
    }
  }

 private:   // scratch for canLeave
  vector<int> mark, sifted;
  int stamp = 0;
  vector<vector<int>> queue;
  vector<size_t> head;
  int join[kFan];
  int root(int i) const { while (join[i] != i) i = join[i]; return i; }
};

struct Best { vector<int> lab; double cost = 1e300; int k = 0; bool ok = false; };

inline bool better(const Graph& P, int k, double cost, const Best& b) {
  if (!b.ok) return true;
  if (P.mostRegions && k != b.k) return k > b.k;
  return cost < b.cost - 1e-10;
}

}  // namespace detail
}  // namespace geoseam
