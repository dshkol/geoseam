// geoSEAM: starting partitions and the arguments.
#pragma once
#include "core.hpp"
// k parts grown side by side from random seeds, the lightest first
static vector<int> grow(const Prob& P, int k, Rng& R) {
  int n = P.n; vector<int> lab(n, -1); vector<vector<int>> q(k); vector<double> wt(k, 0); vector<std::pair<double, int>> h;
  auto cmp = [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a.first > b.first; };
  for (int r = 0; r < k; r++) { int v; do v = R.below(n); while (lab[v] >= 0); lab[v] = r; wt[r] = P.w[v]; q[r].push_back(v); h.push_back({wt[r], r}); }
  std::make_heap(h.begin(), h.end(), cmp); vector<size_t> hd(k, 0);
  vector<int> next = P.off; // an occupied neighbour never becomes free during growth
  while (!h.empty()) {
    std::pop_heap(h.begin(), h.end(), cmp); int r = h.back().second; h.pop_back(); bool got = false;
    while (hd[r] < q[r].size() && !got) { int u = q[r][hd[r]]; while (next[u] < P.off[u + 1]) { int t = P.nbr[next[u]++]; if (lab[t] < 0) { lab[t] = r; wt[r] += P.w[t] + 1e-9; q[r].push_back(t); got = true; break; } } if (!got) hd[r]++; }
    if (got) { h.push_back({wt[r], r}); std::push_heap(h.begin(), h.end(), cmp); }
  }
  return lab;
}

struct Args { std::string task, out, method = "plain", dump; uint64_t seed = 1; double deadline = 5; int runs = 1; bool verbose = false; Params A; double par(const char* k, double d) const { auto it = kv.find(k); return it == kv.end() ? d : it->second; } std::unordered_map<std::string, double> kv; };

static int kStart(const Prob& P) { int hi = P.kmax, lo = P.kmin; if (hi >= P.n) hi = std::max(lo, std::min(P.n, std::max(2, P.n / 50))); return std::max(1, std::min(P.n, (lo + hi) / 2)); }

