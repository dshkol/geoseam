// Tests of the core that need C++: bookkeeping, small maps where every answer can be listed, repeatable
// answers, and calls side by side. core_test NAME; prints "ok" or what failed.
#include <cstdio>
#include <cstring>
#include <thread>
#include "../src/recombine.h"
using namespace geoseam;
using namespace geoseam::detail;
#define CHECK(c, ...) if (!(c)) { printf("FAILED " __VA_ARGS__); printf("\n"); return 1; }

struct Built { Problem q; Meter meter{false, nullptr}; Graph P; Verdict v; explicit Built(Problem p) : q(std::move(p)) { v = build(q, P, meter); } };

static Problem grid(int rows, int cols, int p, uint64_t seed) {
  Problem q; Rng r(seed); q.n = rows * cols; q.p = p;
  for (int v = 0; v < q.n * p; v++) q.x.push_back(3.0 * v / (q.n * p) + r.u() + r.u());
  for (int v = 0; v < q.n; v++) {
    if (v % cols + 1 < cols) { q.from.push_back(v); q.to.push_back(v + 1); }
    if (v + cols < q.n) { q.from.push_back(v + cols); q.to.push_back(v); }
  }
  return q;
}
// Worked out from the definition, without anything the solver keeps.
static double costOf(const Problem& q, const vector<int>& lab, double* left = nullptr) {
  int n = q.n, p = q.p, k = *std::max_element(lab.begin(), lab.end()) + 1;
  vector<double> mean(static_cast<size_t>(k) * p), all(p), size(k);
  for (int v = 0; v < n; v++) { size[lab[v]]++; for (int c = 0; c < p; c++) { mean[lab[v] * p + c] += q.x[v * p + c]; all[c] += q.x[v * p + c] / n; } }
  double within = 0, total = 0, price = 0;
  for (int v = 0; v < n; v++) for (int c = 0; c < p; c++) {
    double x = q.x[v * p + c], a = x - mean[lab[v] * p + c] / size[lab[v]], b = x - all[c];
    within += a * a; total += b * b;
  }
  for (size_t e = 0; e < q.price.size(); e++) if (lab[q.from[e]] != lab[q.to[e]]) price += q.price[e];
  if (left) *left = 100 * within / total;
  return 100 * within / total + price;
}
static bool valid(const Problem& q, const vector<int>& lab) {
  int k = *std::max_element(lab.begin(), lab.end()) + 1, parts = q.n;
  if (k < q.k_min || k > q.k_max) return false;
  vector<int> up(q.n); for (int v = 0; v < q.n; v++) up[v] = v;
  auto top = [&](int v) { while (up[v] != v) v = up[v]; return v; };
  for (size_t e = 0; e < q.from.size(); e++) if (lab[q.from[e]] == lab[q.to[e]]) { int a = top(q.from[e]), b = top(q.to[e]); if (a != b) { up[a] = b; parts--; } }
  if (parts != k) return false;
  vector<double> w(k); for (int v = 0; v < q.n; v++) w[lab[v]] += q.weight.empty() ? 1 : q.weight[v];
  for (double x : w) if (x < q.lower * (1 - 1e-9) || x > q.upper * (1 + 1e-9)) return false;
  return true;
}

static int totals() {   // what is kept up to date move by move, against a full recount
  for (int trial = 0; trial < 5; trial++) {
    Problem q = grid(15, 20, 2, trial + 1); Rng r(trial);
    q.k_min = trial == 1 ? 5 : 8; q.k_max = trial == 1 ? 12 : 8;
    if (trial >= 2) q.lower = 20;
    if (trial == 4) q.from.erase(q.from.begin() + 100), q.to.erase(q.to.begin() + 100);
    for (size_t e = 0; e < q.from.size(); e++) q.price.push_back(trial >= 3 ? 0.4 * (r.u() - 0.5) : 0.1);
    Built b(q); CHECK(b.v.status == Status::ok, "%s", b.v.reason.c_str());
    const Graph& P = b.P; double u = 100.0 / P.n; vector<Best> pool; Worker solver(P, b.meter, trial);
    for (int run = 0; run < 6; run++) {
      Search s(P, b.meter, r.next(), solver.every); s.begin(solver.grow(Worker::startCount(P))); int cuts = 0;
      for (int i = 0; i < 40000; i++) {
        s.exchange(u); if (i % 200 == 0) { s.merge(u); s.split(u); }
        if (i % 97 == 0) {
          int x = r.below(P.n), a = s.S.lab[x], want = 0; if (s.S.mem[a].size() < 2) continue;
          vector<char> seen(P.n); vector<int> o;
          for (int v = 0; v < P.n; v++) if (s.S.lab[v] == a && v != x) { want++; if (o.empty()) { o.push_back(v); seen[v] = 1; } }
          for (size_t h = 0; h < o.size(); h++) for (int e = P.off[o[h]]; e < P.off[o[h] + 1]; e++) { int t = P.nbr[e]; if (t != x && s.S.lab[t] == a && !seen[t]) { seen[t] = 1; o.push_back(t); } }
          bool can = static_cast<int>(o.size()) == want;
          CHECK(can || !s.S.canLeave(x), "canLeave(%d) says yes and is wrong", x);
          s.S.limit = 1 << 30; CHECK(can == s.S.canLeave(x), "canLeave(%d) says %d", x, !can); s.S.limit = State::kLimit + 0; cuts += !can;
        }
        if (i % 5000 == 4999) {
          double c = s.S.cost(), w = s.S.viol; int k = s.S.k; s.S.recount();
          CHECK(std::fabs(c - s.S.cost()) < 1e-7 && std::fabs(w - s.S.viol) < 1e-7, "running cost %.12g, recount %.12g; weight %.12g, %.12g", c, s.S.cost(), w, s.S.viol);
          State t; t.init(P, b.meter, s.S.lab); CHECK(t.k == k && std::fabs(t.cost() - c) < 1e-7, "k %d, from labels %d", k, t.k);
        }
      }
      CHECK(cuts > 0, "no cut vertex was ever met");
      Best one = solver.singleRun(b.meter.now() + 0.02); if (one.ok) pool.push_back(one);
    }
    CHECK(pool.size() > 1, "no runs to lay over each other");
    for (auto& x : pool) for (auto& y : pool) {   // contraction keeps the cost, also with negative prices
      if (&x == &y) continue;
      Graph Q; vector<int> piece; solver.overlay(x.lab, y.lab, Q, piece); vector<int> l(Q.n);
      for (int v = 0; v < P.n; v++) l[piece[v]] = x.lab[v];
      State t; t.init(Q, b.meter, l); CHECK(std::fabs(t.cost() - x.cost) < 1e-7, "cost on pieces %.10g, on places %.10g", t.cost(), x.cost);
    }
  }
  return 0;
}

static int hub() {   // the 257th neighbour ends the first search; its marks must not leak into the next
  Problem q; q.n = 261; q.p = 1; q.x.assign(q.n, 0); q.x[0] = 1; q.k_min = q.k_max = 2;
  auto link = [&](int a, int b) { q.from.push_back(a); q.to.push_back(b); };
  for (int i = 1; i <= 257; i++) link(0, i);
  link(2, 258); link(258, 259); link(259, 260);
  Built b(q); vector<int> now(q.n); for (int i = 0; i < q.n; i++) now[b.P.orig[i]] = i;
  State s; s.init(b.P, b.meter, vector<int>(q.n));
  CHECK(!s.canLeave(now[0]), "the hub may leave"); CHECK(!s.canLeave(now[259]), "a cut vertex may leave");
  return 0;
}

static int start() {   // a run without time still returns a valid start
  Problem q = grid(1, 4, 1, 1); q.k_min = q.k_max = 2; Built b(q); Worker s(b.P, b.meter, 1);
  CHECK(s.singleRun(-1).ok, "the start was lost");
  return 0;
}

static int small() {   // every answer listed
  int with[4] = {0, 0, 0, 0}, impossible = 0;
  for (int trial = 0; trial < 160; trial++) {
    Rng r(trial + 100); Problem q; q.n = 4 + trial % 9; q.p = 1 + r.below(3); int n = q.n;
    for (int i = 0; i < n * q.p; i++) q.x.push_back(r.u());
    for (int v = 1; v < n; v++) if (trial % 5 || v != n / 2) { q.from.push_back(v); q.to.push_back(trial % 5 || v < n / 2 ? r.below(v) : n / 2 + r.below(v - n / 2)); }   // in two pieces every fifth time
    for (int a = 0; a < n; a++) for (int b = 0; b < a; b++) if (r.u() < 0.15 && (trial % 5 || (a < n / 2) == (b < n / 2))) {
      bool there = false; for (size_t e = 0; e < q.from.size(); e++) there |= (q.from[e] == a && q.to[e] == b); if (!there) { q.from.push_back(a); q.to.push_back(b); } }
    int sign = trial % 4; double size = trial % 3 ? 5 : 40;   // no price, positive, negative, both
    if (sign) for (size_t e = 0; e < q.from.size(); e++) q.price.push_back(size * (sign == 1 ? r.u() : sign == 2 ? -r.u() : 2 * r.u() - 1));
    q.k_min = 1 + r.below(std::min(5, n)); q.k_max = std::min(n, q.k_min + (r.u() < 0.5 ? 0 : r.below(n)));
    double all = n;
    if (r.u() < 0.5) { all = 0; for (int v = 0; v < n; v++) { q.weight.push_back(r.below(5)); all += q.weight[v]; } }
    if (r.u() < 0.4) q.lower = std::floor(all / q.k_max * r.u());
    if (r.u() < 0.4) q.upper = std::ceil(all / q.k_min * (1 + r.u()));
    double best = 1e300; vector<int> lab(n), most(n);   // all partitions, as strings that grow by at most one
    while (true) {
      if (valid(q, lab)) best = std::min(best, costOf(q, lab));
      int i = n - 1; for (; i > 0; i--) if (lab[i] <= most[i - 1] && lab[i] + 1 < q.k_max) break;
      if (i <= 0) break;
      lab[i]++; most[i] = std::max(most[i - 1], lab[i]);
      for (int j = i + 1; j < n; j++) { lab[j] = 0; most[j] = most[i]; }
    }
    Options o; o.seed = trial; Answer a = solve(q, o);   // effort 1, what a user gets
    if (best > 1e299) { impossible++; CHECK(a.status == Status::impossible || a.status == Status::not_found, "trial %d has no answer, got one", trial); continue; }
    CHECK(a.status == Status::ok, "trial %d: %s", trial, a.reason.c_str()); CHECK(valid(q, a.labels), "trial %d is not valid", trial);
    CHECK(std::fabs(costOf(q, a.labels) - a.cost) < 1e-8, "trial %d reports %.10g for %.10g", trial, a.cost, costOf(q, a.labels));
    CHECK(a.cost < best + 1e-8, "trial %d: n %d k %d-%d cost %.8g, best %.8g", trial, n, q.k_min, q.k_max, a.cost, best); with[sign]++;
  }
  printf("ok best found: %d without price, %d positive, %d negative, %d mixed; %d impossible\n", with[0], with[1], with[2], with[3], impossible);
  return 0;
}

static int answers() {   // valid, and the reported cost and variation are the real ones
  for (int trial = 0; trial < 24; trial++) {
    Problem q = grid(12 + trial, 15, 3, trial); Rng r(trial);
    if (trial % 3) for (size_t e = 0; e < q.from.size(); e++) q.price.push_back(trial % 3 == 1 ? 0.05 : 0.6 * (r.u() - 0.5));
    if (trial % 2) for (int v = 0; v < q.n; v++) q.weight.push_back(1 + r.below(9));
    double all = 0; for (double w : q.weight) all += w; if (q.weight.empty()) all = q.n;
    if (trial % 4 == 1 || trial % 4 == 2) { q.lower = 0.6 * all / 10; q.upper = 1.5 * all / 10; }
    q.k_min = trial % 5 == 0 ? 6 : 10; q.k_max = trial % 5 == 0 ? 14 : 10; q.most_regions = trial == 5;
    Options o; o.effort = 0.05; o.seed = trial; Answer a = solve(q, o); double left;
    CHECK(a.status == Status::ok, "trial %d: %s", trial, a.reason.c_str()); CHECK(valid(q, a.labels), "trial %d is not valid", trial);
    CHECK(std::fabs(costOf(q, a.labels, &left) - a.cost) < 1e-7 && std::fabs(left - a.variation) < 1e-7, "trial %d reports %.10g, is %.10g", trial, a.cost, costOf(q, a.labels));
    int seen = 0; for (int l : a.labels) { CHECK(l <= seen, "labels are not in order of appearance"); seen = std::max(seen, l + 1); } CHECK(seen == a.k, "k is wrong");
  }
  return 0;
}

static int same() {   // same seed and effort, ten times in a row and eight at once
  Problem q = grid(30, 30, 4, 3); q.k_min = q.k_max = 12; q.price.assign(q.from.size(), 0.01); q.lower = 30;
  Options o; o.effort = 0.08; o.seed = 9; Answer first = solve(q, o); CHECK(first.status == Status::ok, "%s", first.reason.c_str());
  for (int i = 0; i < 9; i++) { Answer a = solve(q, o); CHECK(a.labels == first.labels && a.cost == first.cost && a.moves == first.moves, "run %d differs", i); }
  vector<Answer> got(8); vector<std::thread> t;
  for (int i = 0; i < 8; i++) t.emplace_back([&, i] {
    if (i % 2) { Problem other = grid(20 + i, 20, 2, i); other.k_min = other.k_max = 5; Options w; w.effort = 0.08; solve(other, w); }   // different work beside it
    got[i] = solve(q, o); });
  for (auto& x : t) x.join();
  for (int i = 0; i < 8; i++) CHECK(got[i].labels == first.labels && got[i].cost == first.cost, "thread %d differs", i);
  Options z = o; z.seed = 10; CHECK(solve(q, z).moves != first.moves, "the seed does nothing");
  return 0;
}

static int cores() {   // the same answer with any number of threads, in all the ways the search can go; by the clock, on time
  for (int trial = 0; trial < 8; trial++) {   // plain, limits, prices of both signs, most regions, a range of k, two pieces, tight limits, hardly any work
    Problem q = grid(20 + trial, 25, 3, trial); Rng r(trial); q.k_min = q.k_max = 12;
    if (trial == 1) q.lower = 30;
    if (trial == 2) for (size_t e = 0; e < q.from.size(); e++) q.price.push_back(0.3 * (r.u() - 0.3));
    if (trial == 3 || trial == 6) { for (int v = 0; v < q.n; v++) q.weight.push_back(1 + r.below(9)); q.lower = trial == 3 ? 60 : 200; q.k_min = trial == 3 ? 1 : 13; q.k_max = trial == 3 ? q.n : 13; q.most_regions = trial == 3; }
    if (trial == 4) { q.k_min = 5; q.k_max = 20; }
    if (trial == 5) for (size_t e = q.from.size(); e-- > 0;) if ((q.from[e] % 25 < 12) != (q.to[e] % 25 < 12)) { q.from.erase(q.from.begin() + e); q.to.erase(q.to.begin() + e); }
    Options o; o.seed = trial; o.effort = trial == 7 ? 0.0001 : 0.06; Answer one = solve(q, o);
    CHECK(one.status == Status::ok && valid(q, one.labels), "trial %d: %s", trial, one.reason.c_str());
    for (int c : {2, 3, 4, 7, 30}) { o.cores = c; Answer a = solve(q, o); CHECK(a.labels == one.labels && a.cost == one.cost && a.moves == one.moves && a.spent == one.spent, "trial %d differs at %d cores", trial, c); }
    using C = std::chrono::steady_clock; C::time_point t = C::now();
    o.seconds = 0.3; o.cores = 3; Answer a = solve(q, o); double s = std::chrono::duration<double>(C::now() - t).count();
    CHECK(a.status == Status::ok && valid(q, a.labels), "trial %d by the clock: %s", trial, a.reason.c_str()); CHECK(s < 0.45, "trial %d took %.2f s of 0.3", trial, s);
  }
  Problem q = grid(4, 4, 1, 1); q.k_min = q.k_max = 3; Options o; o.cores = 0; CHECK(solve(q, o).status == Status::bad_input, "0 cores accepted");
  return 0;
}

static int halt() {   // several threads: only the caller's is asked whether to stop, and all are gone soon after a yes or an exception
  using C = std::chrono::steady_clock;
  for (int side : {20, 300}) for (int seconds = 0; seconds < 2; seconds++) for (int wait : {0, 3, 9}) for (int throws = 0; throws < 2; throws++) {
    Problem q = grid(side, side, 3, 1); q.k_min = q.k_max = side == 20 ? 10 : 30; q.most_regions = wait == 9;
    std::thread::id me = std::this_thread::get_id(); bool other = false; int asked = 0; C::time_point yes;
    Options o; o.effort = 50; o.seconds = 50 * seconds; o.cores = 4;
    o.interrupted = [&] { other |= std::this_thread::get_id() != me; if (asked++ < wait) return false; yes = C::now(); if (throws) throw 7; return true; };
    int thrown = 0; Status got = Status::ok; try { got = solve(q, o).status; } catch (int x) { thrown = x; }
    double s = std::chrono::duration<double>(C::now() - yes).count();
    CHECK(throws ? thrown == 7 : got == Status::interrupted, "it went on"); CHECK(!other, "asked in another thread"); CHECK(asked == wait + 1, "asked again after a yes"); CHECK(s < 0.2, "%.2f s to stop", s);
  }
  return 0;
}

static int team() {   // results in order; an exception in any thread comes out, and the others stop
  for (int cores : {1, 2, 5}) for (int fails : {-1, 0, 13}) {
    Meter meter(false, nullptr); Team t{meter, cores}; int given = 0, taken = 0, caught = 0; bool order = true;
    try {
      t.run(6, 1e9, [&](double, int) { int i = given; if (i == 40) return Job(); given++;
        return Job{1, [i, fails](Meter& m, double) { std::this_thread::sleep_for(std::chrono::milliseconds(i * 7 % 5)); m.poll(); if (i == fails) throw std::bad_alloc(); Best b; b.k = i; return b; }}; },
        [&](const Best& b) { order &= b.k == taken++ && given <= taken + 5; });
    } catch (const std::bad_alloc&) { caught = 1; }
    CHECK(order, "%d threads: out of order", cores); CHECK(caught == (fails >= 0), "%d threads: the exception was lost", cores); CHECK(fails >= 0 || taken == 40, "%d threads: %d taken", cores, taken);
  }
  return 0;
}

static int stop() {   // the callback is asked often, on a large map too, and stops the search
  for (int side : {20, 400}) {
    Problem q = grid(side, side, 3, 1); q.k_min = q.k_max = side == 20 ? 10 : 3;
    using C = std::chrono::steady_clock; C::time_point last = C::now(); double longest = 0; int asked = 0;
    Options o; o.effort = side == 20 ? 0.3 : 0.004;
    o.interrupted = [&] { C::time_point t = C::now(); longest = std::max(longest, std::chrono::duration<double>(t - last).count()); last = t; asked++; return false; };
    CHECK(solve(q, o).status == Status::ok, "no answer"); CHECK(asked > 3 && longest < 0.4, "asked %d times, once after %.2f s", asked, longest);
    printf("%d places: asked %d times, at most %.3f s apart\n", q.n, asked, longest);
    o.effort = 50; o.interrupted = [&] { return true; }; C::time_point t = C::now(); Answer a = solve(q, o);
    CHECK(a.status == Status::interrupted && a.labels.empty(), "it went on"); CHECK(std::chrono::duration<double>(C::now() - t).count() < 1, "it was slow to stop");
  }
  return 0;
}

static int refused() {
  auto why = [](Problem q) { Options o; o.effort = 0.01; Answer a = solve(q, o); return a.status == Status::bad_input ? "bad: " + a.reason : a.status == Status::impossible ? "impossible: " + a.reason : std::string("accepted"); };
  Problem q = grid(4, 4, 1, 1); q.k_min = q.k_max = 3; CHECK(why(q) == "accepted", "%s", why(q).c_str());
  auto expect = [&](const char* word, std::function<void(Problem&)> f) { Problem z = q; f(z); std::string w = why(z); bool ok = w.find(word) != std::string::npos; if (!ok) printf("FAILED expected '%s', got '%s'\n", word, w.c_str()); return ok; };
  bool ok = expect("bad: x has", [](Problem& z) { z.x[3] = NAN; }) && expect("listed twice", [](Problem& z) { z.from.push_back(z.to[0]); z.to.push_back(z.from[0]); })
    && expect("to itself", [](Problem& z) { z.to[0] = z.from[0]; }) && expect("does not exist", [](Problem& z) { z.to[0] = 16; }) && expect("17 regions", [](Problem& z) { z.k_min = z.k_max = 17; })
    && expect("one place weighs", [](Problem& z) { z.weight.assign(16, 1); z.weight[2] = 9; z.upper = 8; }) && expect("at least 4 regions", [](Problem& z) { z.upper = 5; }) && expect("at most 2 regions", [](Problem& z) { z.lower = 7; })
    && expect("separate pieces", [](Problem& z) { z.from.clear(); z.to.clear(); }) && expect("above the upper", [](Problem& z) { z.lower = 5; z.upper = 4; });
  return !ok;
}

// Noise: mean 0, spread 1, about 5% beyond 1.96, the same for a seed, another for the next seed, and a longer run starts alike.
static int noise() {
  const std::vector<double> v = geoseam::noise(100001, 7), again = geoseam::noise(5, 7), other = geoseam::noise(5, 8);
  double sum = 0, squares = 0, far = 0, next = 0;
  for (size_t i = 0; i < v.size(); i++) {
    if (!std::isfinite(v[i])) return 1;
    sum += v[i]; squares += v[i] * v[i]; far += std::fabs(v[i]) > 1.96;
    if (i) next += v[i] * v[i - 1];
  }
  const double n = static_cast<double>(v.size());
  if (std::fabs(sum / n) > 0.015 || std::fabs(squares / n - 1) > 0.02 || std::fabs(far / n - 0.05) > 0.004 || std::fabs(next / n) > 0.015) return 1;
  for (int i = 0; i < 4; i++) if (again[i] != v[i] || again[i] == other[i]) return 1;
  return geoseam::noise(0, 1).empty() ? 0 : 1;
}

int main(int argc, char** argv) {
  std::string t = argc > 1 ? argv[1] : "";
  int bad = t == "totals" ? totals() : t == "hub" ? hub() : t == "start" ? start() : t == "small" ? small() : t == "answers" ? answers() : t == "same" ? same() : t == "cores" ? cores() : t == "halt" ? halt() : t == "team" ? team() : t == "stop" ? stop() : t == "refused" ? refused() : t == "noise" ? noise() : 2;
  if (!bad) printf("ok\n");
  return bad;
}
