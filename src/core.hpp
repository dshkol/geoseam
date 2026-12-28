// geoSEAM: the problem, a partition that can be changed quickly, and annealing on it.
// Costs are in the contract's points throughout: x is scaled so that squared distances are points,
// and edge weights so that a cut edge costs its share of the cut term.
#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>
using std::vector;

struct Clock {
  std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  double s() const { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
};
extern Clock CLK;

struct Rng {
  uint64_t a, b;
  explicit Rng(uint64_t seed) { a = seed * 0x9E3779B97F4A7C15ull + 1; b = seed ^ 0xD1B54A32D192ED03ull; for (int i = 0; i < 8; i++) next(); }
  inline uint64_t next() { uint64_t s1 = a, s0 = b, r = s0 + s1; a = s0; s1 ^= s1 << 23; b = s1 ^ s0 ^ (s1 >> 18) ^ (s0 >> 5); return r; }
  inline double u() { return (next() >> 11) * 0x1.0p-53; }
  inline uint32_t below(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }
};

// A vertex here may stand for a group of vertices of the task (`cnt` of them): then x is their sum
// and `inner` the squared distances inside groups, so the same search runs on contracted graphs.
struct Prob {
  int n = 0, p = 0;
  vector<int> off, nbr;
  vector<double> ew;          // cost of cutting each adjacency entry
  vector<double> x, xx, w, cnt;
  double base = 0;            // cost = base - sum |s|^2/count + cut
  double lo = 0, hi = 1e300, wscale = 1, loScale = 1, hiScale = 1;
  int kmin = 1, kmax = 1;
  bool parts = false, hasCut = false, hasW = false, infeasible = false;
  double N = 0;               // task vertices in all
  vector<int> orig;           // the task's number for each vertex
  vector<uint64_t> nadj;      // for degree <= 64: which neighbours of v are joined to its i-th neighbour
  void prep() {
    xx.assign(n, 0);
    for (int v = 0; v < n; v++) for (int c = 0; c < p; c++) xx[v] += x[(size_t)v * p + c] * x[(size_t)v * p + c];
    nadj.assign(nbr.size(), 0);
    vector<int> at(n, -1);
    for (int v = 0; v < n; v++) {
      int dv = off[v + 1] - off[v];
      if (dv <= 1 || dv > 64) continue;
      for (int e = off[v]; e < off[v + 1]; e++) at[nbr[e]] = e - off[v];
      for (int e = off[v]; e < off[v + 1]; e++) {
        int u = nbr[e];
        if (off[u + 1] - off[u] > 64) continue;
        int i = e - off[v]; uint64_t m = 0;
        for (int g = off[u]; g < off[u + 1]; g++) { int j = at[nbr[g]]; if (j >= 0) { m |= 1ull << j; nadj[off[v] + j] |= 1ull << i; } }
        nadj[e] |= m;
      }
      for (int e = off[v]; e < off[v + 1]; e++) at[nbr[e]] = -1;
    }
  }
};

inline int LIMIT = 40; inline double PULL = 0.002;
struct State {
  const Prob* P;
  vector<int> lab, pos;
  vector<vector<int>> mem;       // members; an empty slot is a free part
  vector<double> cnt, wt, s, ss; // per part: vertices, weight, sum of x, |sum|^2
  vector<int> freeSlots;
  int k = 0;
  double F = 0, cut = 0, viol = 0;

  double partViol(double W) const { return W < P->lo ? (P->lo - W) / P->loScale : W > P->hi ? (W - P->hi) / P->hiScale : 0.0; }
  double cost() const { return P->base - F + cut; }
  bool weightsOk() const {
    if (!P->hasW) return true;
    for (int r = 0; r < (int)mem.size(); r++) if (!mem[r].empty() && (wt[r] < P->lo || wt[r] > P->hi)) return false;
    return true;
  }
  bool feasible() const { return k >= P->kmin && k <= P->kmax && weightsOk(); }

  void init(const Prob& pr, const vector<int>& labels) {
    P = &pr; int n = pr.n, p = pr.p; lab.assign(n, 0); pos.assign(n, 0);
    std::unordered_map<int, int> id; for (int v = 0; v < n; v++) { auto it = id.find(labels[v]); int r; if (it == id.end()) { r = (int)id.size(); id[labels[v]] = r; } else r = it->second; lab[v] = r; }
    k = (int)id.size(); mem.assign(k, {}); freeSlots.clear();
    for (int v = 0; v < n; v++) { pos[v] = (int)mem[lab[v]].size(); mem[lab[v]].push_back(v); }
    cnt.assign(k, 0); wt.assign(k, 0); s.assign((size_t)k * p, 0); ss.assign(k, 0);
    recount();
  }
  void sumPart(int r) {
    int p = P->p; double* sr = &s[(size_t)r * p]; for (int c = 0; c < p; c++) sr[c] = 0; cnt[r] = wt[r] = 0;
    for (int v : mem[r]) { cnt[r] += P->cnt[v]; wt[r] += P->w[v]; const double* xv = &P->x[(size_t)v * p]; for (int c = 0; c < p; c++) sr[c] += xv[c]; }
    ss[r] = 0; for (int c = 0; c < p; c++) ss[r] += sr[c] * sr[c];
  }
  void recount() {              // everything from the labels, so that rounding cannot build up
    F = cut = viol = 0;
    for (int r = 0; r < (int)mem.size(); r++) if (!mem[r].empty()) { sumPart(r); F += ss[r] / cnt[r]; if (P->hasW) viol += partViol(wt[r]); }
    if (P->hasCut) { for (int v = 0; v < P->n; v++) for (int e = P->off[v]; e < P->off[v + 1]; e++) if (lab[P->nbr[e]] != lab[v]) cut += P->ew[e]; cut *= 0.5; }
  }
  int newSlot() {
    if (!freeSlots.empty()) { int r = freeSlots.back(); freeSlots.pop_back(); return r; }
    int r = (int)mem.size(); mem.emplace_back(); cnt.push_back(0); wt.push_back(0); s.resize(s.size() + P->p, 0.0); ss.push_back(0); return r;
  }
  inline void setPart(int v, int b) {   // membership only
    int a = lab[v]; auto& A = mem[a]; int q = pos[v]; int last = A.back(); A[q] = last; pos[last] = q; A.pop_back();
    pos[v] = (int)mem[b].size(); mem[b].push_back(v); lab[v] = b;
  }

  // scratch for connectivity
  vector<int> mark; int stamp = 0; vector<vector<int>> qs; vector<size_t> qh; int uf[256];
  int root(int i) { while (uf[i] != i) i = uf[i]; return i; }
  // Is part lab[v] still connected without v? A yes is certain. After `limit` vertices the search gives up
  // and says no: a long way round is not worth its time (it is most of the time spent, otherwise).
  int limit = LIMIT;
  bool canLeave(int v) {
    int a = lab[v], d0 = P->off[v], d1 = P->off[v + 1], deg = d1 - d0;
    if (deg <= 64) {
      uint64_t in = 0; for (int i = 0; i < deg; i++) if (lab[P->nbr[d0 + i]] == a) in |= 1ull << i;
      if (!(in & (in - 1))) return true;
      uint64_t seen = in & -in, fr = seen;
      while (fr) { int i = __builtin_ctzll(fr); fr &= fr - 1; uint64_t nw = P->nadj[d0 + i] & in & ~seen; seen |= nw; fr |= nw; }
      if (seen == in) return true;
    }
    // searches from every neighbour in the part, side by side, until they meet or one runs dry
    if (mark.empty()) mark.assign(P->n, 0);
    if (stamp > 2000000000) { std::fill(mark.begin(), mark.end(), 0); stamp = 0; }
    int g = 0, base = stamp + 1;
    for (int e = d0; e < d1; e++) { int u = P->nbr[e]; if (lab[u] != a) continue; if (g == 256) { stamp = base + g; return false; } if ((int)qs.size() <= g) { qs.emplace_back(); qh.push_back(0); } qs[g].clear(); qs[g].push_back(u); qh[g] = 0; uf[g] = g; mark[u] = base + g; g++; }
    stamp = base + g; int groups = g; if (g <= 1) return true;
    bool alive[256]; int seen = 0;
    while (true) {
      for (int i = 0; i < g; i++) alive[i] = false;
      for (int i = 0; i < g; i++) {
        if (qh[i] < qs[i].size()) {
          int u = qs[i][qh[i]++]; if (++seen > limit) return false;
          for (int e = P->off[u]; e < P->off[u + 1]; e++) {
            int t = P->nbr[e]; if (t == v || lab[t] != a) continue;
            if (mark[t] >= base) { int ra = root(i), rb = root(mark[t] - base); if (ra != rb) { uf[ra] = rb; if (--groups == 1) return true; } }
            else { mark[t] = base + i; qs[i].push_back(t); }
          }
        }
      }
      for (int i = 0; i < g; i++) if (qh[i] < qs[i].size()) alive[root(i)] = true;
      for (int i = 0; i < g; i++) if (root(i) == i && !alive[i]) return false;
    }
  }
  inline double dot(int r, int v) const { const double *a = &s[(size_t)r * P->p], *b = &P->x[(size_t)v * P->p]; double t = 0; for (int c = 0; c < P->p; c++) t += a[c] * b[c]; return t; }
};

// ---- compound moves ---------------------------------------------------------------------------
struct Tree {      // a random spanning tree of one part and its best cut
  vector<int> order, par, sub, stampv; vector<double> S, W, C, X; vector<int> local; vector<std::pair<double, int>> heap;
  vector<int> bestSide;
};

struct Params {
  double T0 = 1.0, T1 = 0.03;    // in units of the mean cost a vertex carries at the start
  double kEvery = 400;           // proposals between attempts to change the number of parts; 0: never
  double stray = 0.15;           // share of time wanted on each side of the allowed numbers of parts
  bool polish = true;
};

struct Best { vector<int> lab; double cost = 1e300; int k = 0; bool ok = false; };
inline bool better(const Prob& P, int k, double c, const Best& b) {
  if (!b.ok) return true; if (P.parts && k != b.k) return k > b.k; return c < b.cost - 1e-10;
}

struct Stats { uint64_t prop = 0, kept = 0, merges = 0, splits = 0, mergeKept = 0, splitKept = 0, swLow = 0, swHigh = 0, sw = 0; double secs = 0; };

struct Search {
  const Prob& P; State S; Rng rng; Stats st; Tree T;
  double gain_ = 0;   // what a split has lately been worth: the scale on which the prices move
  double gLo = 0, gHi = 0, beta = 0, reward = 0; // prices: too few parts, too many, weight outside bounds; reward per part ("parts")
  int at_ = 0, run_ = 0;
  Search(const Prob& p, uint64_t seed) : P(p), rng(seed) {}
  double kPrice(int k) const { return (k < P.kmin ? gLo * (P.kmin - k) : k > P.kmax ? gHi * (k - P.kmax) : 0.0) - reward * k; }

  double between(int r, int s) { if (!P.hasCut) return 0; if (S.mem[r].size() > S.mem[s].size()) std::swap(r, s); double b = 0; for (int v : S.mem[r]) for (int e = P.off[v]; e < P.off[v + 1]; e++) if (S.lab[P.nbr[e]] == s) b += P.ew[e]; return b; }

  inline void consider(Best& B) {
    if (!S.feasible() || !better(P, S.k, S.cost(), B)) return;
    S.recount();
    if (S.feasible() && better(P, S.k, S.cost(), B)) { B.lab = S.lab; B.cost = S.cost(); B.k = S.k; B.ok = true; }
  }

  // One proposal: vertex v to the part of a random neighbour. True if it was made.
  inline bool flip(double T_) {
    st.prop++;
    if (!run_) { at_ = rng.below(P.n); run_ = 8; } run_--; int v = at_; if (++at_ == P.n) at_ = 0;   // eight in a row from a random place: neighbours are in the cache
    int d0 = P.off[v], deg = P.off[v + 1] - d0; if (!deg) return false;
    int u = P.nbr[d0 + rng.below(deg)], a = S.lab[v], b = S.lab[u]; if (a == b) return false;
    double ca = S.cnt[a], cb = S.cnt[b], cv = P.cnt[v];
    bool last = S.mem[a].size() == 1;
    if (last && S.k - 1 < std::max(1, P.kmin - 1)) return false;
    double da = S.dot(a, v), db = S.dot(b, v), nssa = S.ss[a] - 2 * da + P.xx[v], nssb = S.ss[b] + 2 * db + P.xx[v];
    double dF = nssb / (cb + cv) - S.ss[b] / cb - S.ss[a] / ca + (last ? 0 : nssa / (ca - cv));
    double dcut = 0, dv = 0;
    if (P.hasCut) for (int e = d0; e < d0 + deg; e++) { int l = S.lab[P.nbr[e]]; if (l == a) dcut += P.ew[e]; else if (l == b) dcut -= P.ew[e]; }
    double d = -dF + dcut;
    if (P.hasW) { dv = (last ? 0 : S.partViol(S.wt[a] - P.w[v])) + S.partViol(S.wt[b] + P.w[v]) - S.partViol(S.wt[a]) - S.partViol(S.wt[b]); d += beta * dv; }
    if (last) d += kPrice(S.k - 1) - kPrice(S.k);
    if (d > 0) { if (T_ <= 0) return false; double z = d / T_; if (z > 30 || rng.u() >= std::exp(-z)) return false; }
    else if (T_ <= 0 && d > -1e-11) return false;
    if (!last && !S.canLeave(v)) return false;
    int p = P.p; const double* xv = &P.x[(size_t)v * p]; double *sa = &S.s[(size_t)a * p], *sb = &S.s[(size_t)b * p];
    for (int c = 0; c < p; c++) { sa[c] -= xv[c]; sb[c] += xv[c]; }
    S.ss[a] = nssa; S.ss[b] = nssb; S.cnt[a] = ca - cv; S.cnt[b] = cb + cv; S.wt[a] -= P.w[v]; S.wt[b] += P.w[v];
    S.F += dF; S.cut += dcut; S.viol += dv; if (S.viol < 0) S.viol = 0;
    S.setPart(v, b); if (last) { S.freeSlots.push_back(a); S.k--; }
    st.kept++; return true;
  }

  bool accept(double d, double T_) { if (d <= 0) return T_ > 0 || d < -1e-10; if (T_ <= 0) return false; return rng.u() < std::exp(-d / T_); }

  void merge(double T_) {
    if (S.k - 1 < std::max(1, P.kmin - 1)) return; st.merges++;
    int r = -1, q = -1; for (int g = 0; g < 50; g++) { int v = rng.below(P.n), d = P.off[v + 1] - P.off[v]; if (!d) continue; int u = P.nbr[P.off[v] + rng.below(d)]; if (S.lab[u] != S.lab[v]) { r = S.lab[v]; q = S.lab[u]; break; } }
    if (r < 0) return;
    double ns = 0; for (int c = 0; c < P.p; c++) { double t = S.s[(size_t)r * P.p + c] + S.s[(size_t)q * P.p + c]; ns += t * t; }
    double dF = ns / (S.cnt[r] + S.cnt[q]) - S.ss[r] / S.cnt[r] - S.ss[q] / S.cnt[q], dc = -between(r, q);
    double dv = P.hasW ? S.partViol(S.wt[r] + S.wt[q]) - S.partViol(S.wt[r]) - S.partViol(S.wt[q]) : 0;
    double d = -dF + dc + beta * dv + kPrice(S.k - 1) - kPrice(S.k);
    if (!accept(d, T_)) return;
    if (S.mem[r].size() < S.mem[q].size()) std::swap(r, q);
    while (!S.mem[q].empty()) S.setPart(S.mem[q].back(), r);
    S.sumPart(r); S.F += dF; S.cut += dc; S.viol = std::max(0.0, S.viol + dv); S.freeSlots.push_back(q); S.k--; st.mergeKept++;
  }

  // Random spanning tree of part r (Prim on squared distance times a random factor) and its best cut.
  void split(double T_, bool forced = false) {
    if (S.k + 1 > P.kmax + 1 || S.k + 1 > P.n) return; st.splits++;
    int r = S.lab[rng.below(P.n)]; auto& M = S.mem[r]; int m = (int)M.size(), p = P.p; if (m < 2) return;
    if ((int)T.local.size() < P.n) T.local.assign(P.n, -1);
    T.order.clear(); T.par.assign(m, -1); T.S.assign((size_t)m * p, 0); T.W.assign(m, 0); T.C.assign(m, 0); T.X.assign(m, 0);
    for (int i = 0; i < m; i++) T.local[M[i]] = i;
    auto& H = T.heap; H.clear(); vector<char> in(m, 0); vector<int> from(m, -1), depth(m, 0);
    int root = rng.below(m); H.push_back({0, root}); vector<double> key(m, 1e300); key[root] = 0;
    auto cmp = [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a.first > b.first; };
    while (!H.empty()) {
      std::pop_heap(H.begin(), H.end(), cmp); auto [kk, i] = H.back(); H.pop_back(); if (in[i]) continue; in[i] = 1; T.par[i] = from[i]; if (from[i] >= 0) depth[i] = depth[from[i]] + 1; T.order.push_back(i);
      int v = M[i]; const double* xv = &P.x[(size_t)v * p];
      for (int e = P.off[v]; e < P.off[v + 1]; e++) { int u = P.nbr[e]; if (S.lab[u] != r) continue; int j = T.local[u]; if (in[j]) continue; double d = 1e-9; const double* xu = &P.x[(size_t)u * p]; for (int c = 0; c < p; c++) { double t = xv[c] / P.cnt[v] - xu[c] / P.cnt[u]; d += t * t; } d *= rng.u(); if (d < key[j]) { key[j] = d; from[j] = i; H.push_back({d, j}); std::push_heap(H.begin(), H.end(), cmp); } }
    }
    if ((int)T.order.size() < m) return;
    for (int i = 0; i < m; i++) { int v = M[i]; for (int c = 0; c < p; c++) T.S[(size_t)i * p + c] = P.x[(size_t)v * p + c]; T.W[i] = P.w[v]; T.C[i] = P.cnt[v];
      if (P.hasCut) for (int e = P.off[v]; e < P.off[v + 1]; e++) { int u = P.nbr[e]; if (S.lab[u] != r) continue; int j = T.local[u]; T.X[i] += P.ew[e]; if (u > v) { int a = i, b = j; while (a != b) { if (depth[a] < depth[b]) std::swap(a, b); a = T.par[a]; } T.X[a] -= 2 * P.ew[e]; } } }
    double bd = 1e300, bF = 0, bX = 0, bV = 0; int bi = -1; double f0 = S.ss[r] / S.cnt[r], v0 = P.hasW ? S.partViol(S.wt[r]) : 0; const double* sr = &S.s[(size_t)r * p];
    for (int t = m - 1; t > 0; t--) {
      int i = T.order[t], q = T.par[i]; double a2 = 0, b2 = 0;
      for (int c = 0; c < p; c++) { double y = T.S[(size_t)i * p + c], z = sr[c] - y; a2 += y * y; b2 += z * z; T.S[(size_t)q * p + c] += y; }
      T.W[q] += T.W[i]; T.C[q] += T.C[i]; T.X[q] += T.X[i];
      double dF = a2 / T.C[i] + b2 / (S.cnt[r] - T.C[i]) - f0, dv = P.hasW ? S.partViol(T.W[i]) + S.partViol(S.wt[r] - T.W[i]) - v0 : 0, d = -dF + T.X[i] + beta * dv;
      if (d < bd) { bd = d; bi = i; bF = dF; bX = T.X[i]; bV = dv; }
    }
    double d = bd + kPrice(S.k + 1) - kPrice(S.k);
    if (bi < 0) return; gain_ += 0.05 * (std::fabs(bd) - gain_); if (!forced && !accept(d, T_)) return;
    vector<char> side(m, 0); side[bi] = 1; vector<int> mv; for (int i : T.order) { if (T.par[i] >= 0 && side[T.par[i]]) side[i] = 1; if (side[i]) mv.push_back(M[i]); }
    int q = S.newSlot(); for (int v : mv) S.setPart(v, q);
    S.sumPart(r); S.sumPart(q); S.F += bF; S.cut += bX; S.viol = std::max(0.0, S.viol + bV); S.k++; st.splitKept++;
  }

  double unit() const { return 100.0 / P.N; }

  // Anneal from the present state between two times, temperature falling geometrically.
  void anneal(const Params& A, double tEnd, Best& B, double Th, double Tl) {
    double t0 = CLK.s(), len = tEnd - t0; if (len <= 0) return;
    double T_ = Th; int block = 0; double kAcc = 0; const int BL = 500;
    if (beta == 0) beta = 2 * Th;
    double r = std::log(Tl / Th), now = t0; uint64_t sweep = 0; int since = 0;
    bool kOn = A.kEvery > 0; int checkEvery = P.n >= 10000 ? 1 : 8;
    while (true) {
      for (int i = 0; i < BL; i++) flip(T_);
      if (kOn) { kAcc += BL / A.kEvery; while (kAcc >= 1) { if (P.n >= 10000 && CLK.s() >= tEnd) break; kAcc -= 1; if (rng.next() & 1024) merge(T_); else split(T_); } }
      since += BL;
      if (since >= P.n) {
        since = 0; sweep++; consider(B);
        if (P.hasW) beta *= S.viol > 1e-10 ? 1.02 : 1 / 1.02; if (beta < 0.01 * T_) beta = 0.01 * T_; if (beta > 1e6) beta = 1e6;
        st.sw++; st.swLow += S.k < P.kmin; st.swHigh += S.k > P.kmax; if (kOn) { double eta = std::max(0.05 * T_, PULL * gain_) + 1e-12; gLo += eta * ((S.k < P.kmin ? 1.0 : 0.0) - A.stray); gHi += eta * ((S.k > P.kmax ? 1.0 : 0.0) - A.stray); }
        if (sweep % 2000 == 0) S.recount();
      }
      if (++block % checkEvery == 0) { now = CLK.s(); if (now >= tEnd) break; T_ = Th * std::exp(r * (now - t0) / len); }
    }
    S.recount(); consider(B);
  }
  // Single moves that improve, from a valid state, until none is left.
  void quench(Best& B, double tEnd) {
    double kb = beta, a = gLo, b = gHi; beta = gLo = gHi = 1e9; int dry = 0;
    while (dry < 30 && CLK.s() < tEnd) {
      int kept = 0;
      for (int i = 0; i < P.n; i++) {
        if ((i & 511) == 0 && CLK.s() >= tEnd) break;
        kept += flip(0);
      }
      dry = kept ? 0 : dry + 1;
    }
    S.recount(); consider(B); beta = kb; gLo = a; gHi = b;
  }
};
