// geoSEAM: the best exact cover from a pool of parts (set partitioning), by Lagrangian bounds, reduced
// cost fixing and depth-first search. It starts from a known answer and stops at a node limit,
// so it can be asked at any time and never waits.
#pragma once
#include "core.hpp"
struct PoolStats { long calls = 0, better = 0, proved = 0; double gain = 0, secs = 0; long cols = 0; };

struct Pool {
  const Prob& P; vector<uint64_t> z; std::unordered_map<uint64_t, int> at;
  struct Col { vector<int> v; double c, w; double from; }; vector<Col> cols; int cap;
  Pool(const Prob& p, Rng& R, int cap_) : P(p), z(p.n), cap(cap_) { for (auto& h : z) h = R.next(); }
  // the parts of a valid answer; `from` is the cost of the answer a part was seen in, the lowest one kept
  void add(const Best& b) {
    if (!b.ok) return; std::unordered_map<int, int> id; vector<vector<int>> m; for (int v = 0; v < P.n; v++) { auto it = id.find(b.lab[v]); int r; if (it == id.end()) { r = (int)m.size(); id[b.lab[v]] = r; m.emplace_back(); } else r = it->second; m[r].push_back(v); }
    for (auto& q : m) {
      uint64_t h = 0; for (int v : q) h ^= z[v]; auto it = at.find(h); if (it != at.end()) { cols[it->second].from = std::min(cols[it->second].from, b.cost); continue; }
      vector<double> s(P.p, 0); double c = 0, n = 0; for (int v : q) { n += P.cnt[v]; for (int d = 0; d < P.p; d++) s[d] += P.x[(size_t)v * P.p + d]; c += P.xx[v]; } for (double y : s) c -= y * y / n;
      if (P.hasCut) for (int v : q) for (int e = P.off[v]; e < P.off[v + 1]; e++) if (b.lab[P.nbr[e]] != b.lab[v]) c += 0.5 * P.ew[e];
      at[h] = (int)cols.size(); cols.push_back({q, c, 0, b.cost});
    }
    if ((int)cols.size() > cap) {   // drop the parts seen only in the worst answers
      int keep = std::max(1, cap * 3 / 4);
      vector<int> ord(cols.size()); for (int i = 0; i < (int)cols.size(); i++) ord[i] = i;
      std::nth_element(ord.begin(), ord.begin() + keep, ord.end(), [&](int a, int b) { return cols[a].from < cols[b].from; });
      vector<Col> k; k.reserve(keep); for (int i = 0; i < keep; i++) k.push_back(std::move(cols[ord[i]])); cols.swap(k);
      at.clear(); for (int i = 0; i < (int)cols.size(); i++) { uint64_t h = 0; for (int v : cols[i].v) h ^= z[v]; at[h] = i; }
    }
  }
  // a cover better than `inc`, or inc itself
  Best solve(const Best& inc, long nodeLimit, PoolStats& ps, double deadline = 1e300) {
    double t0 = CLK.s(), tl = std::min(t0 + 1.0, deadline); ps.calls++; int nc = (int)cols.size(); ps.cols = nc; const double R = P.parts ? 1e3 : 0; Best out = inc;
    if (nc == 0 || t0 >= tl) return out;
    // rows: vertices held by exactly the same columns are one row
    vector<uint64_t> h(P.n, 0); Rng rr(12345); for (auto& c : cols) { uint64_t k = rr.next(); for (int v : c.v) h[v] ^= k; }
    std::unordered_map<uint64_t, int> id; vector<int> row(P.n); for (int v = 0; v < P.n; v++) { auto it = id.find(h[v]); if (it == id.end()) { row[v] = (int)id.size(); id[h[v]] = row[v]; } else row[v] = it->second; }
    int m = (int)id.size(); vector<vector<int>> a(nc); { vector<int> last(m, -1); for (int j = 0; j < nc; j++) for (int v : cols[j].v) if (last[row[v]] != j) { last[row[v]] = j; a[j].push_back(row[v]); } }
    vector<double> c(nc); for (int j = 0; j < nc; j++) c[j] = cols[j].c - R;
    double ub = inc.cost - R * inc.k, best = -1e300; vector<double> pi(m, ub / m), bp = pi, rc(nc); double mu = 0, bm = 0, step = 1; int stall = 0;
    { vector<double> pc(P.n + 1, 0), sz(P.n + 1, 0); for (int j = 0; j < nc; j++) if (!cols[j].v.empty()) { int l = inc.lab[cols[j].v[0]]; bool same = true; for (int v : cols[j].v) if (inc.lab[v] != l) { same = false; break; } if (same) for (int v : cols[j].v) { double q = c[j] / cols[j].v.size(); pc[v] = std::max(pc[v], q); sz[v] = 1; } }
      std::fill(pi.begin(), pi.end(), 0); for (int v = 0; v < P.n; v++) pi[row[v]] += pc[v]; }   // start: the cost of the known answer's parts, spread over their vertices
    vector<int> g(m); vector<double> dir(m, 0); double dk = 0; for (int it = 0; it < 6000; it++) {
      if ((it & 63) == 0 && CLK.s() > tl) break;
      double L = mu >= 0 ? mu * P.kmin : mu * P.kmax; for (double y : pi) L += y; std::fill(g.begin(), g.end(), 1); int cnt = 0;
      for (int j = 0; j < nc; j++) { double r = c[j] - mu; for (int i : a[j]) r -= pi[i]; if (r < 0) { L += r; cnt++; for (int i : a[j]) g[i]--; } }
      if (L > best + 1e-9) { if (L > best + 1e-4 * std::fabs(ub - best)) stall = 0; best = L; bp = pi; bm = mu; } else if (++stall > 40) { step *= 0.8; std::fill(dir.begin(), dir.end(), 0.0); dk = 0; stall = 0; pi = bp; mu = bm; if (step < 1e-3) break; continue; }
      if (best > ub - 1e-9) break;
      int gk = (mu >= 0 ? P.kmin : P.kmax) - cnt; if (P.kmin < P.kmax && mu == 0) gk = cnt < P.kmin ? P.kmin - cnt : cnt > P.kmax ? P.kmax - cnt : 0;
      dk = gk + 0.6 * dk; double nn = dk * dk; for (int i = 0; i < m; i++) { dir[i] = g[i] + 0.6 * dir[i]; nn += dir[i] * dir[i]; } if (nn == 0) break; double t = step * (ub - L + 1e-6) / nn; for (int i = 0; i < m; i++) pi[i] += t * dir[i]; double nm = mu + t * dk; if (P.kmin < P.kmax && ((nm > 0) != (mu > 0)) && mu != 0) nm = 0; mu = nm;
    }
    if (best < ub - 1e-7) {
      vector<int> S; for (int j = 0; j < nc; j++) { rc[j] = c[j] - bm; for (int i : a[j]) rc[j] -= bp[i]; }
      for (int j = 0; j < nc; j++) if (best + std::max(0.0, rc[j]) < ub - 1e-7) S.push_back(j);
      std::sort(S.begin(), S.end(), [&](int x, int y) { return rc[x] < rc[y]; });
      int W = (m + 63) / 64, s = (int)S.size(); vector<uint64_t> B((size_t)s * W, 0); for (int q = 0; q < s; q++) for (int i : a[S[q]]) B[(size_t)q * W + i / 64] |= 1ull << (i & 63);
      vector<vector<int>> by(m); for (int q = 0; q < s; q++) for (int i : a[S[q]]) by[i].push_back(q);
      long nodes = 0; vector<int> path, bestPath; vector<uint64_t> cov(W, 0); bool full = true;
      // depth first: the uncovered row with the fewest columns left; bound = chosen + duals of what is uncovered
      auto rec = [&](auto&& self, const vector<int>& live, double val, double left) -> void {
        if (++nodes > nodeLimit || ((nodes & 255) == 0 && CLK.s() > tl)) { full = false; return; }
        int un = -1; { bool any = false; for (int w = 0; w < W && !any; w++) { uint64_t u = ~cov[w]; if (w == W - 1 && (m & 63)) u &= (1ull << (m & 63)) - 1; if (u) any = true; } if (!any) { int k = (int)path.size(); if (k >= P.kmin && k <= P.kmax && val < ub - 1e-7) { ub = val; bestPath = path; } return; } }
        if ((int)path.size() >= P.kmax) return;
        double ng = 0; vector<int> cn(m, 0); for (int q : live) { if (rc[S[q]] < 0) ng += rc[S[q]]; for (int i : a[S[q]]) cn[i]++; }
        double muL = bm >= 0 ? bm * std::max(0, P.kmin - (int)path.size()) : bm * (P.kmax - (int)path.size());
        if (val + left + muL + ng >= ub - 1e-7) return;
        int mn = 1 << 30; for (int i = 0; i < m; i++) if (!(cov[i / 64] >> (i & 63) & 1) && cn[i] < mn) { mn = cn[i]; un = i; } if (mn == 0) return;
        vector<int> pick; for (int q : live) if (B[(size_t)q * W + un / 64] >> (un & 63) & 1) pick.push_back(q);
        vector<int> nl; for (int q : pick) {
          int j = S[q]; nl.clear(); for (int r : live) { bool ok = true; for (int w = 0; w < W; w++) if (B[(size_t)q * W + w] & B[(size_t)r * W + w]) { ok = false; break; } if (ok) nl.push_back(r); }
          double pj = 0; for (int i : a[j]) { pj += bp[i]; } for (int w = 0; w < W; w++) cov[w] |= B[(size_t)q * W + w]; path.push_back(q); self(self, nl, val + c[j], left - pj); path.pop_back(); for (int w = 0; w < W; w++) cov[w] &= ~B[(size_t)q * W + w]; if (nodes > nodeLimit) return;
        }
      };
      vector<int> all(s); for (int q = 0; q < s; q++) all[q] = q; double sp = 0; for (double y : bp) sp += y; if (s) rec(rec, all, 0, sp); if (full) ps.proved++;
      if (!bestPath.empty()) { int l = 0; for (int q : bestPath) { for (int v : cols[S[q]].v) out.lab[v] = l; l++; } out.k = l; out.cost = ub + R * l; ps.better++; ps.gain += inc.cost - out.cost; }
    } else ps.proved++;
    ps.secs += CLK.s() - t0; return out;
  }
};
