// geoSEAM: the plain search, and the two ways of recombining: exact covers and overlays.
#pragma once
#include "pool.hpp"
struct Out {   // the best answer so far, written as it improves
  const Prob& P; std::string path; Best G; double lastW = -1;
  bool offer(const Best& b, bool force = false) { if (!b.ok || !better(P, b.k, b.cost, G)) return false; G = b; if (force || CLK.s() - lastW > 0.2) { writeLabels(path, P, G.lab); lastW = CLK.s(); } return true; }
};
inline void add(Stats& t, const Stats& s) { t.prop += s.prop; t.kept += s.kept; t.merges += s.merges; t.splits += s.splits; t.mergeKept += s.mergeKept; t.splitKept += s.splitKept; t.sw += s.sw; t.swLow += s.swLow; t.swHigh += s.swHigh; }

// The plain search: one annealing from a random start, then single moves to a local optimum.
static Best plainRun(const Prob& P, const Args& a, Rng& R, double tEnd, Stats* tot = nullptr) {
  Search S(P, R.next()); S.S.init(P, grow(P, kStart(P), R)); Best B; S.consider(B); double u = 100.0 / P.N, len = tEnd - CLK.s();
  S.anneal(a.A, tEnd - 0.02 * len, B, a.A.T0 * u, a.A.T1 * u);
  if (B.ok) { S.S.init(P, B.lab); S.quench(B, tEnd); }
  if (tot) add(*tot, S.st), tot->secs += CLK.s() - (tEnd - len);
  return B;
}

// ---- exact covers from two partitions ------------------------------------------------------------
// Parts of A and B that overlap are joined; each connected component covers the same vertices in
// both, and every edge between two components is cut in both. So each component can take
// either side, and only the number of parts ties them together: a dynamic programme over it.
struct Cover { Best b; int comps = 0; bool isNew = false; };
static Cover coverPair(const Prob& P, const Best& A, const Best& B) {
  int n = P.n, ka = 0, kb = 0; for (int v = 0; v < n; v++) { ka = std::max(ka, A.lab[v] + 1); kb = std::max(kb, B.lab[v] + 1); }
  vector<int> uf(ka + kb); for (int i = 0; i < ka + kb; i++) uf[i] = i; auto root = [&](int i) { while (uf[i] != i) i = uf[i] = uf[uf[i]]; return i; };
  for (int v = 0; v < n; v++) { int x = root(A.lab[v]), y = root(ka + B.lab[v]); if (x != y) uf[x] = y; }
  vector<int> cid(ka + kb, -1); Cover C; vector<int> comp(n); for (int v = 0; v < n; v++) { int r = root(A.lab[v]); if (cid[r] < 0) cid[r] = C.comps++; comp[v] = cid[r]; }
  if (C.comps < 2) return C;
  int c = C.comps, p = P.p; vector<double> val[2]; vector<int> num[2];
  for (int side = 0; side < 2; side++) {
    const vector<int>& L = side ? B.lab : A.lab; int K = side ? kb : ka; vector<double> s((size_t)K * p, 0), cn(K, 0); vector<int> of(K, -1); val[side].assign(c, 0); num[side].assign(c, 0);
    for (int v = 0; v < n; v++) { int r = L[v]; of[r] = comp[v]; cn[r] += P.cnt[v]; for (int q = 0; q < p; q++) s[(size_t)r * p + q] += P.x[(size_t)v * p + q]; }
    for (int r = 0; r < K; r++) if (of[r] >= 0) { double t = 0; for (int q = 0; q < p; q++) t += s[(size_t)r * p + q] * s[(size_t)r * p + q]; val[side][of[r]] -= t / cn[r]; num[side][of[r]]++; }
    if (P.hasCut) for (int v = 0; v < n; v++) for (int e = P.off[v]; e < P.off[v + 1]; e++) if (L[P.nbr[e]] != L[v]) val[side][comp[v]] += 0.5 * P.ew[e];
  }
  int lo = 0, hi = 0; for (int i = 0; i < c; i++) { lo += std::min(num[0][i], num[1][i]); hi += std::max(num[0][i], num[1][i]); }
  int W = hi - lo + 1; if ((double)W * c > 5e7) return C; vector<double> D((size_t)(c + 1) * W, 1e300); vector<char> ch((size_t)(c + 1) * W, 0); D[0] = 0;
  for (int i = 0; i < c; i++) { int m = std::min(num[0][i], num[1][i]); for (int j = 0; j < W; j++) { double d = D[(size_t)i * W + j]; if (d > 1e299) continue; for (int s = 0; s < 2; s++) { int q = j + num[s][i] - m; double z = d + val[s][i]; if (z < D[(size_t)(i + 1) * W + q]) { D[(size_t)(i + 1) * W + q] = z; ch[(size_t)(i + 1) * W + q] = (char)s; } } } }
  int bj = -1; double bd = 1e300; for (int j = 0; j < W; j++) { int k = lo + j; if (k < P.kmin || k > P.kmax) continue; double d = D[(size_t)c * W + j]; if (d > 1e299) continue; if (bj < 0 || (P.parts ? j > bj : d < bd)) { bd = d; bj = j; } }
  if (bj < 0) return C;
  vector<char> take(c); int j = bj; for (int i = c - 1; i >= 0; i--) { take[i] = ch[(size_t)(i + 1) * W + j]; j -= num[(int)take[i]][i] - std::min(num[0][i], num[1][i]); }
  C.b.lab.resize(n);
  vector<int> remap(ka + kb, -1); int nextId = 0;
  for (int v = 0; v < n; v++) { int raw = take[comp[v]] ? ka + B.lab[v] : A.lab[v]; if (remap[raw] < 0) remap[raw] = nextId++; C.b.lab[v] = remap[raw]; }
  C.b.cost = P.base + bd; C.b.k = lo + bj; C.b.ok = true;
  const Best& W1 = better(P, A.k, A.cost, B) ? A : B; C.isNew = better(P, C.b.k, C.b.cost - 0 + 1e-9, W1);
  return C;
}

// ---- overlay ----------------------------------------------------------------------------------------
// Vertices together in every parent become one; the pieces are the connected bits of the common
// refinement. The cost on pieces equals the cost on vertices.
static void overlay(const Prob& P, const vector<const vector<int>*>& L, Prob& Q, vector<int>& piece) {
  int n = P.n; piece.assign(n, -1); vector<int> q; Q.n = 0;
  for (int v = 0; v < n; v++) if (piece[v] < 0) { int id = Q.n++; piece[v] = id; q.assign(1, v); for (size_t h = 0; h < q.size(); h++) { int u = q[h]; for (int e = P.off[u]; e < P.off[u + 1]; e++) { int t = P.nbr[e]; if (piece[t] >= 0) continue; bool same = true; for (auto l : L) if ((*l)[t] != (*l)[u]) { same = false; break; } if (same) { piece[t] = id; q.push_back(t); } } } }
  int m = Q.n, p = Q.p = P.p; Q.x.assign((size_t)m * p, 0); Q.w.assign(m, 0); Q.cnt.assign(m, 0); Q.base = P.base; Q.lo = P.lo; Q.hi = P.hi; Q.wscale = P.wscale; Q.loScale = P.loScale; Q.hiScale = P.hiScale; Q.kmin = P.kmin; Q.kmax = std::min(m, P.kmax); Q.parts = P.parts; Q.hasCut = P.hasCut; Q.hasW = P.hasW; Q.N = P.N;
  vector<vector<int>> mem(m); for (int v = 0; v < n; v++) { int g = piece[v]; mem[g].push_back(v); Q.w[g] += P.w[v]; Q.cnt[g] += P.cnt[v]; for (int c = 0; c < p; c++) Q.x[(size_t)g * p + c] += P.x[(size_t)v * p + c]; }
  Q.off.assign(1, 0); Q.nbr.clear(); Q.ew.clear(); vector<int> at(m, -1);
  for (int g = 0; g < m; g++) { int b = (int)Q.nbr.size(); for (int v : mem[g]) for (int e = P.off[v]; e < P.off[v + 1]; e++) { int h = piece[P.nbr[e]]; if (h == g) continue; if (at[h] < b) { at[h] = (int)Q.nbr.size(); Q.nbr.push_back(h); Q.ew.push_back(0); } Q.ew[at[h]] += P.ew[e]; } Q.off.push_back((int)Q.nbr.size()); }
  Q.prep();
}

struct Mix { double tCoarse, tFine; };
struct MixStats { long n = 0, fineCover = 0, coarseGain = 0, covers = 0, coverNew = 0, better = 0; double pieces = 0; Stats fine, coarse; };

static Best combine(const Prob& P, const Args& a, Rng& R, const Best& A, const Best& B, Mix M, MixStats& ms, const Best* X = nullptr) {
  const Best* W = better(P, A.k, A.cost, B) ? &A : &B; Best cur = *W; double u = 100.0 / P.N; ms.n++;
  if (a.par("covers", 1) > 0) { Cover c = coverPair(P, A, B); if (c.comps > 1) ms.covers++; if (c.isNew) { ms.coverNew++; cur = c.b; } }
  if (M.tCoarse > 0) {
    Prob Q; vector<int> piece; if (X) overlay(P, {&A.lab, &B.lab, &X->lab}, Q, piece); else overlay(P, {&A.lab, &B.lab}, Q, piece); ms.pieces += Q.n; if (a.par("csweeps", 0) > 0) M.tCoarse = std::min(M.tCoarse, a.par("csweeps", 0) * Q.n / 3e7);
    Search S(Q, R.next()); vector<int> l(Q.n); for (int v = 0; v < P.n; v++) l[piece[v]] = cur.lab[v]; S.S.init(Q, l); Best c; S.consider(c);
    double g = u * std::pow((double)P.n / Q.n, a.par("cpow", 1)), t0 = CLK.s(); S.anneal(a.A, t0 + 0.95 * M.tCoarse, c, a.par("c0", 0.5) * g, a.par("c1", 0.03) * g);
    if (c.ok) { S.S.init(Q, c.lab); S.quench(c, t0 + M.tCoarse); } add(ms.coarse, S.st);
    if (c.ok && better(P, c.k, c.cost + 1e-9, cur)) { ms.coarseGain++; cur.cost = c.cost; cur.k = c.k; for (int v = 0; v < P.n; v++) cur.lab[v] = c.lab[piece[v]]; }
  }
  if (M.tFine > 0) {
    Search S(P, R.next()); S.S.init(P, cur.lab); Best f; double t0 = CLK.s();
    S.anneal(a.A, t0 + 0.95 * M.tFine, f, a.par("f0", 0.2) * u, a.A.T1 * u); if (f.ok) { S.S.init(P, f.lab); S.quench(f, t0 + M.tFine); } add(ms.fine, S.st);
    if (f.ok && a.par("fcover", 1) > 0) { Cover c = coverPair(P, cur, f); if (c.isNew) { ms.fineCover++; f = c.b; } }   // keep each region's change on its own merits
    if (f.ok && better(P, f.k, f.cost, cur)) cur = f;
  }
  if (better(P, cur.k, cur.cost + 1e-9, *W)) ms.better++;
  return cur;
}

static double differ(const Prob& P, const vector<int>& a, const vector<int>& b) { long d = 0; for (int v = 0; v < P.n; v++) for (int e = P.off[v]; e < P.off[v + 1]; e++) d += (a[v] == a[P.nbr[e]]) != (b[v] == b[P.nbr[e]]); return d / 2.0; }

// A population: short runs first, then children of two members. When nothing new has come for a
// while the population has converged; all but the best make way for fresh runs, and so on.
static void evolve(const Prob& P, const Args& a, Rng& R, double end, Out& O, Stats& st) {
  double t0 = CLK.s(), T = end - t0; int np = (int)a.par("pop", 24); vector<Best> pop; MixStats ms;
  bool usePool = a.par("pool", 1) > 0; Pool pool(P, R, (int)a.par("poolcap", 3000)); PoolStats ps;
  // The first population gets `share` of the time. Runs of at least `msweeps` proposals a vertex, more for
  // large parts, come before a large population; runs are never longer than `rsweeps`.
  double rate = st.prop > 0 && st.secs > 0 ? st.prop / st.secs : 2e7, sz = std::max(1.0, P.n / 100.0 / std::max(1, O.G.ok ? O.G.k : kStart(P)));
  double least = a.par("msweeps", 10000) * sz * P.n / rate, first = a.par("share", 0.4) * T; np = std::max((int)a.par("popmin", 5), std::min(np, (int)(first / least)));
  if (first / np < 0.3 * least) { np = 3; first = 0.85 * T; }   // too little time even for five runs: spend it on three, and recombine at the end
  double tRun = std::min(first / np, a.par("rsweeps", 20000) * sz * P.n / rate), step = std::min(a.par("child", 0.1) * tRun, 0.02 * T);
  auto place = [&](const Best& c) {   // the newcomer takes the place of the member most like it among those no better
    int out = -1; double bd = 1e300; for (int q = 0; q < (int)pop.size(); q++) { double e = differ(P, c.lab, pop[q].lab); if (e == 0) return false; if (!better(P, pop[q].k, pop[q].cost, c) && e < bd) { bd = e; out = q; } } if (out >= 0) pop[out] = c; return out >= 0; };
  auto ask = [&] { if (!usePool || pop.empty() || CLK.s() >= end) return; Best c = pool.solve(O.G, 20000, ps, end); if (better(P, c.k, c.cost + 1e-9, O.G)) { O.offer(c); place(c); } };
  auto fill = [&] { while ((int)pop.size() < np && CLK.s() < end - 0.2 * tRun) { Best b = plainRun(P, a, R, std::min(end, CLK.s() + tRun), &st); if (b.ok) { pop.push_back(b); O.offer(b); pool.add(b); } } ask(); };
  double cs = a.par("coarse", 0.5); int nch = 0, dry = 0, gens = 1, every = (int)a.par("poolevery", 20), patience = (int)(a.par("patience", 3) * np);
  fill(); double init = O.G.cost; if (pop.empty()) { if (!O.G.ok) return; pop.push_back(O.G); }
  while (true) {
    double now = CLK.s(); if (now + 0.5 * step >= end) break; double d = std::min(step, end - now); int m = (int)pop.size();
    if (m < 2 || dry >= patience) { gens++; dry = 0; ask(); pop.assign(1, O.G); fill(); if ((int)pop.size() < 2) { O.offer(plainRun(P, a, R, end, &st), true); break; } continue; }
    auto pick = [&] { int i = R.below(m), j = R.below(m); return better(P, pop[i].k, pop[i].cost, pop[j]) ? i : j; }; int i = pick(), j = pick(); while (j == i) j = R.below(m);
    double cs_ = cs; if (a.par("mate", 1) <= 0) j = i, cs_ = 0;   // the control: the same steps from one parent, nothing recombined
    Best c = combine(P, a, R, pop[i], pop[j], {d * cs_, d * (1 - cs_)}, ms, R.u() < a.par("third", 0) ? &pop[R.below(m)] : nullptr); nch++; O.offer(c); pool.add(c);
    if (place(c)) dry = 0; else dry++;
    if (nch % every == 0) ask();
  }
  if (a.verbose) fprintf(stderr, "population %d run %.3fs child %.4fs; first best %.4f final %.4f populations %d children %d better than parents %ld; covers %ld new %ld; coarse gains %ld fine covers %ld; pieces %.0f; pool calls %ld better %ld proved %ld gain %.4f time %.3f columns %ld\n", np, tRun, step, init, O.G.cost, gens, nch, ms.better, ms.covers, ms.coverNew, ms.coarseGain, ms.fineCover, ms.pieces / std::max(1L, ms.n), ps.calls, ps.better, ps.proved, ps.gain, ps.secs, ps.cols), add(st, ms.fine);
}

// "As many parts as possible": ask for one part more than the best so far, the weight bounds at a
// price, for half of the time; then the best cost at the number reached.
static Best mostParts(Prob P, const Args& a, Rng& R, double end, Stats& st) {
  int kLo = P.kmin, kHi = P.kmax; P.parts = false; double t0 = CLK.s(), half = t0 + 0.5 * (end - t0), step = 0.02 * (end - t0); Out O{P, a.out, {}, -1};
  int k = std::max(kLo, std::min(kHi, (int)(0.7 * kHi))); 
  while (CLK.s() < half && k <= kHi) {
    P.kmin = P.kmax = k; Best b = plainRun(P, a, R, std::min(half, CLK.s() + step), &st);
    if (b.ok) { O.G = Best(); O.offer(b, true); k++; } else if (!O.G.ok && k > kLo) k = std::max(kLo, (int)(0.9 * k) == k ? k - 1 : (int)(0.9 * k)); else step *= 1.5;
  }
  if (O.G.ok) { P.kmin = P.kmax = O.G.k; if (a.method == "evolve") evolve(P, a, R, end, O, st); else while (end - CLK.s() > 0.05) O.offer(plainRun(P, a, R, std::min(end, CLK.s() + (end - half) / std::max(1, a.runs)), &st), true); }
  return O.G;
}

static Best run(const Prob& P, const Args& a, double end) {
  Out O{P, a.out, {}, -1}; Rng R(a.seed); Stats st; FILE* D = a.dump.empty() ? nullptr : fopen(a.dump.c_str(), "w");
  if (P.parts) return mostParts(P, a, R, end, st);
  double t0 = CLK.s(); O.offer(plainRun(P, a, R, t0 + 0.03 * (end - t0), &st), true);
  t0 = CLK.s();
  if (a.method == "evolve") evolve(P, a, R, end, O, st);
  else if (a.method == "cover") {   // many short runs and nothing but the best cover of all their parts
    Pool pool(P, R, 20000); PoolStats ps; for (int i = 0; i < a.runs; i++) { Best b = plainRun(P, a, R, t0 + 0.93 * (end - t0) * (i + 1) / a.runs, &st); O.offer(b); pool.add(b); }
    double b0 = O.G.cost; O.offer(pool.solve(O.G, 200000, ps, end), true); if (a.verbose) fprintf(stderr, "best run %.4f cover %.4f columns %ld proved %ld time %.3f\n", b0, O.G.cost, ps.cols, ps.proved, ps.secs);
  } else for (int i = 0; i < a.runs; i++) { Best b = plainRun(P, a, R, t0 + (end - t0) * (i + 1) / a.runs, &st); if (a.verbose) fprintf(stderr, "run %d k %d cost %.4f\n", i, b.k, b.cost); O.offer(b, true);
    if (D && b.ok) { fprintf(D, "[%.10f", b.cost); for (int l : b.lab) fprintf(D, ",%d", l); fprintf(D, "]\n"); } }
  if (D) fclose(D);
  if (a.verbose) fprintf(stderr, "proposals %.1fM kept %.1fM merges %llu/%llu splits %llu/%llu too few %.2f too many %.2f of %llu sweeps\n", st.prop / 1e6, st.kept / 1e6, st.mergeKept, st.merges, st.splitKept, st.splits, st.swLow / (double)st.sw, st.swHigh / (double)st.sw, st.sw);
  return O.G;
}
