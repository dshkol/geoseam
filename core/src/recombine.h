// The whole search: single runs from random starts, then pairs of answers combined.
#pragma once
#include "search.h"
#include "team.h"

namespace geoseam {
namespace detail {

// What one job does: a single run, or a child of two answers. It has a meter and random numbers of its own.
struct Worker {
  const Graph& P;
  Meter& meter;
  Rng rng;
  double every;         // exchanges between attempts to split or merge

  // A split costs time in proportion to the region, so there are fewer of them where regions are large.
  Worker(const Graph& graph, Meter& m, uint64_t seed)
      : P(graph), meter(m), rng(seed), every(8 * std::max(5.0, P.n / static_cast<double>(startCount(P)))) {}

  static int startCount(const Graph& P) {
    int lo = P.kmin, hi = P.kmax;
    if (hi >= P.n) hi = std::max(lo, std::min(P.n, std::max(2, P.n / 50)));
    return std::max(1, std::min(P.n, (lo + hi) / 2));
  }

  // k regions grown side by side from random places, the lightest first; every separate piece of the map gets one.
  vector<int> grow(int k) {
    int n = P.n;
    vector<int> lab(n, -1), cursor(P.off.begin(), P.off.begin() + n);
    vector<vector<int>> queue(k);
    vector<size_t> head(k, 0);
    vector<double> wt(k, 0);
    vector<std::pair<double, int>> heap;
    auto later = [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a.first > b.first; };
    for (int r = 0; r < k; r++) {
      int v, first = 0, count = n;
      if (P.pieces() > 1 && r < P.pieces()) { first = P.piece[r]; count = P.piece[r + 1] - first; }
      do v = first + rng.below(count); while (lab[v] >= 0);
      lab[v] = r; wt[r] = P.w[v]; queue[r].push_back(v); heap.push_back({wt[r], r});
    }
    std::make_heap(heap.begin(), heap.end(), later);
    while (!heap.empty()) {
      std::pop_heap(heap.begin(), heap.end(), later);
      int r = heap.back().second;
      heap.pop_back();
      bool got = false;
      while (head[r] < queue[r].size() && !got) {
        int u = queue[r][head[r]];
        for (int& e = cursor[u]; e < P.off[u + 1];) {
          int t = P.nbr[e++];
          if (lab[t] >= 0) continue;
          lab[t] = r; wt[r] += P.w[t] + 1e-9; queue[r].push_back(t); got = true;
          break;
        }
        if (!got) head[r]++;
      }
      if (got) { heap.push_back({wt[r], r}); std::push_heap(heap.begin(), heap.end(), later); }
    }
    meter.work.scanned += 8 * static_cast<uint64_t>(n);
    meter.poll();
    return lab;
  }

  // One annealing from a random start, then single moves to a local optimum.
  Best singleRun(double end) {
    double unit = 100.0 / P.places;
    Search s(P, meter, rng.next(), every);
    s.begin(grow(startCount(P)));
    Best b;
    s.consider(b);
    double t0 = meter.now();
    s.anneal(end - 0.02 * (end - t0), b, Search::kStart * unit, Search::kEnd * unit);
    if (b.ok) { s.begin(b.lab); s.polish(b, end); }
    return b;
  }

  // Places together in every parent become one vertex: the connected bits of the parents laid over each
  // other. The cost on these pieces equals the cost on places, whatever the sign of the prices.
  void overlay(const vector<int>& A, const vector<int>& B, Graph& Q, vector<int>& pieceOf) const {
    int n = P.n, p = P.p;
    vector<int> order, start;
    pieceOf.assign(n, -1); order.reserve(n);
    for (int v = 0; v < n; v++) if (pieceOf[v] < 0) {
      int id = static_cast<int>(start.size());
      size_t h = order.size();
      start.push_back(static_cast<int>(h));
      pieceOf[v] = id; order.push_back(v);
      for (; h < order.size(); h++) {
        int u = order[h];
        for (int e = P.off[u]; e < P.off[u + 1]; e++) {
          int t = P.nbr[e];
          if (pieceOf[t] < 0 && A[t] == A[u] && B[t] == B[u]) { pieceOf[t] = id; order.push_back(t); }
        }
      }
    }
    int m = Q.n = static_cast<int>(start.size());
    start.push_back(n);
    Q.p = p; Q.base = P.base; Q.places = P.places; Q.mostRegions = P.mostRegions;
    Q.lo = P.lo; Q.hi = P.hi; Q.loScale = P.loScale; Q.hiScale = P.hiScale; Q.hasLimits = P.hasLimits; Q.hasPrice = P.hasPrice;
    Q.kmin = P.kmin; Q.kmax = std::min(m, P.kmax);
    Q.x.assign(static_cast<size_t>(m) * p, 0); Q.w.assign(m, 0); Q.cnt.assign(m, 0);
    Q.off.assign(1, 0); Q.nbr.clear(); Q.price.clear();
    vector<int> at(m, -1);
    for (int g = 0; g < m; g++) {
      int first = static_cast<int>(Q.nbr.size());
      double* xg = &Q.x[static_cast<size_t>(g) * p];
      for (int i = start[g]; i < start[g + 1]; i++) {
        int v = order[i];
        Q.w[g] += P.w[v]; Q.cnt[g] += P.cnt[v];
        for (int c = 0; c < p; c++) xg[c] += P.row(v)[c];
        for (int e = P.off[v]; e < P.off[v + 1]; e++) {
          int h = pieceOf[P.nbr[e]];
          if (h == g) continue;
          if (at[h] < first) { at[h] = static_cast<int>(Q.nbr.size()); Q.nbr.push_back(h); Q.price.push_back(0); }
          Q.price[at[h]] += P.price[e];
        }
      }
      Q.off.push_back(static_cast<int>(Q.nbr.size()));
    }
    meter.work.scanned += 6 * static_cast<uint64_t>(n);
    Q.prepare(meter);
  }

  // A child of two answers: a search on the pieces of their overlay, then one on places.
  Best combine(const Best& A, const Best& B, double end) {
    const Best& parent = better(P, A.k, A.cost, B) ? A : B;
    Best child = parent;
    double unit = 100.0 / P.places, half = 0.5 * (end - meter.now());
    {
      Graph Q;
      vector<int> pieceOf;
      overlay(A.lab, B.lab, Q, pieceOf);
      vector<int> labels(Q.n);
      for (int v = 0; v < P.n; v++) labels[pieceOf[v]] = child.lab[v];
      Search s(Q, meter, rng.next(), every);
      s.begin(labels);
      Best c;
      s.consider(c);
      double u = unit * P.n / Q.n, t0 = meter.now();
      s.anneal(t0 + 0.95 * half, c, 0.5 * u, 0.03 * u);
      if (c.ok) { s.begin(c.lab); s.polish(c, t0 + half); }
      if (c.ok && better(P, c.k, c.cost + 1e-9, child)) {
        child.cost = c.cost; child.k = c.k;
        for (int v = 0; v < P.n; v++) child.lab[v] = c.lab[pieceOf[v]];
      }
    }
    Search s(P, meter, rng.next(), every);
    s.begin(child.lab);
    Best f;
    double t0 = meter.now();
    s.anneal(t0 + 0.95 * half, f, 0.2 * unit, Search::kEnd * unit);
    if (f.ok) { s.begin(f.lab); s.polish(f, t0 + half); }
    return f.ok && better(P, f.k, f.cost, child) ? f : child;
  }
};

struct Solver {
  static const int kAhead = 8;   // children under way at a time, when going by work
  static const int kRow = 4;     // runs come in multiples of this, when going by work

  const Graph& P;
  Meter& meter;         // of the whole search: the work of a job is added when its answer is taken
  Rng rng;
  Team team;
  Best best;            // the best answer so far

  Solver(const Graph& graph, Meter& m, uint64_t seed, int cores) : P(graph), meter(m), rng(seed), team{m, cores} {}

  // By the clock, all cores work at the same time; by work, how many there are must not matter.
  int row() const { return meter.byClock ? team.cores : kRow; }

  bool offer(const Best& b) {
    if (!b.ok || !better(P, b.k, b.cost, best)) return false;
    best = b;
    return true;
  }

  double differ(const vector<int>& a, const vector<int>& b) const {   // borders in one and not in the other
    long d = 0;
    for (int v = 0; v < P.n; v++) for (int e = P.off[v]; e < P.off[v + 1]; e++)
      d += (a[v] == a[P.nbr[e]]) != (b[v] == b[P.nbr[e]]);
    meter.work.scanned += P.n;
    return d / 2.0;
  }

  // The newcomer takes the place of the member most like it among those no better than it is.
  bool place(vector<Best>& population, const Best& c) const {
    int out = -1;
    double nearest = 1e300;
    for (size_t q = 0; q < population.size(); q++) {
      double d = differ(c.lab, population[q].lab);
      if (d == 0) return false;
      if (!better(P, population[q].k, population[q].cost, c) && d < nearest) { nearest = d; out = static_cast<int>(q); }
    }
    if (out >= 0) population[out] = c;
    return out >= 0;
  }

  Job single(double length) {
    uint64_t seed = rng.next();
    return {length, [this, seed](Meter& m, double stop) { return Worker(P, m, seed).singleRun(stop); }};
  }
  Job child(const Best& A, const Best& B, double length) {
    uint64_t seed = rng.next();
    return {length, [this, seed, A, B](Meter& m, double stop) { return Worker(P, m, seed).combine(A, B, stop); }};
  }

  // Runs outside the population: one, or by the clock one on each core. Exchanges a core makes in a second.
  double aside(double length) {
    int cores = meter.byClock ? team.cores : 1, given = 0;
    double t0 = meter.now(), before = static_cast<double>(meter.work.proposals);
    team.run(cores, t0 + length, [&](double, int) { return given++ < cores ? single(length) : Job(); }, [&](const Best& b) { offer(b); });
    double rate = (static_cast<double>(meter.work.proposals) - before) / (meter.now() - t0) / cores;
    return rate > 0 ? rate : 2e7;
  }

  // A population of short runs, then children of two members. When nothing new has come for a while all
  // but the best make way for fresh runs, and so on. `rate` is exchanges a core makes in a second.
  void evolve(double end, double rate) {
    const double total = end - meter.now(), cores = meter.byClock ? team.cores : 1;
    double size = std::max(1.0, P.n / 100.0 / std::max(1, best.ok ? best.k : Worker::startCount(P)));
    double wanted = 10000 * size * P.n / rate, share = 0.4 * total * cores;   // time for a run of 10,000 sweeps, more for large regions
    auto whole = [&](int m) { return (m + row() - 1) / row() * row(); };   // so that no core waits for the last of them
    int members = std::max(whole(4), std::min(24, static_cast<int>(std::min(1e6, share / wanted))) / row() * row());
    if (share / members < 0.3 * wanted) { members = meter.byClock ? whole(3) : 3; share = 0.85 * total * cores; }   // too little time even for the fewest
    const double run = std::min(share / members, 2 * wanted), step = std::min(0.1 * run, 0.02 * total);
    vector<Best> population;
    auto fill = [&](double length) {
      int fresh = 0;
      team.run(members, end, [&](double left, int under) {
        return fresh + under < members && left > 0.2 * length ? single(std::min(length, left)) : Job();
      }, [&](const Best& b) { offer(b); if (b.ok) { population.push_back(b); fresh++; } });
    };
    auto breed = [&] {
      int dry = 0, m = static_cast<int>(population.size());
      team.run(kAhead, end, [&](double left, int) {
        if (dry >= 3 * members || left <= 0.5 * step) return Job();
        auto pick = [&] {
          int i = rng.below(m), j = rng.below(m);
          return better(P, population[i].k, population[i].cost, population[j]) ? i : j;
        };
        int i = pick(), j = pick();
        while (j == i) j = rng.below(m);
        return child(population[i], population[j], std::min(step, left));
      }, [&](const Best& c) { offer(c); dry = place(population, c) ? 0 : dry + 1; });
    };
    fill(run);
    if (population.empty()) { if (!best.ok) return; population.push_back(best); }
    if (population.size() > 1) breed();
    for (double left; (left = end - meter.now()) > 0.5 * step;) {
      double length = std::min(run, 0.4 * left * cores / members);
      if (length > 0.2 * run) { population.assign(1, best); fill(length); }   // else there is no time for it: go on with the old ones
      if (population.size() < 2) { aside(end - meter.now()); break; }
      breed();
    }
  }

  void solve(double end) {
    double rate = aside(0.03 * (end - meter.now()));   // a pilot: a first answer, and the speed
    evolve(end, rate);
  }
};

// As many regions as possible: ask for more than the best so far, a few numbers side by side, for half of the time;
// then the lowest cost at the number reached.
inline Best mostRegions(Graph P, Meter& meter, uint64_t seed, double end, int cores) {
  int lo = P.kmin, hi = P.kmax, k = std::max(lo, std::min(hi, static_cast<int>(0.7 * hi)));
  P.mostRegions = false;
  const double t0 = meter.now(), half = t0 + 0.5 * (end - t0), before = static_cast<double>(meter.work.proposals);
  double step = 0.02 * (end - t0);
  Solver s(P, meter, seed, cores);
  const int row = s.row();
  while (meter.now() < half && k <= hi) {
    int given = 0;
    bool found = false;
    const double length = std::min(step, (half - meter.now()) * (meter.byClock ? cores : 1) / row);
    s.team.run(row, half, [&](double, int) {
      if (given == row) return Job();
      int ask = k + static_cast<int>(static_cast<int64_t>(hi - k) * given++ / row);   // spread over what is left; near the end several at the same number
      uint64_t own = s.rng.next();
      return Job{length, [&P, ask, own](Meter& m, double stop) { Graph Q = P; Q.kmin = Q.kmax = ask; return Worker(Q, m, own).singleRun(stop); }};
    }, [&](const Best& b) { if (b.ok && b.k > s.best.k) { s.best = b; found = true; } });
    if (found) k = s.best.k + 1;
    else if (!s.best.ok && k > lo) k = std::max(lo, std::min(k - 1, static_cast<int>(0.9 * k)));
    else step *= 1.5;
  }
  double rate = (static_cast<double>(meter.work.proposals) - before) / (meter.now() - t0) / (meter.byClock ? cores : 1);
  if (s.best.ok) { P.kmin = P.kmax = s.best.k; s.evolve(end, rate); }
  return s.best;
}

}  // namespace detail
}  // namespace geoseam
