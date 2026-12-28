// Checks of the parts that bookkeeping errors would hide in. selftest TASK SEED; prints "ok" or the failure.
#include "io.hpp"
Clock CLK;
#include "start.hpp"
#include "recombine.hpp"
#define CHECK(c, ...) if (!(c)) { printf("FAILED " __VA_ARGS__); printf("\n"); return 1; }
static bool connectedWithout(const Prob& P, const vector<int>& lab, int v) {
  int a = lab[v], n = P.n; vector<char> seen(n, 0); vector<int> q; int want = 0;
  for (int u = 0; u < n; u++) if (lab[u] == a && u != v) { want++; if (q.empty()) { q.push_back(u); seen[u] = 1; } }
  for (size_t h = 0; h < q.size(); h++) for (int e = P.off[q[h]]; e < P.off[q[h] + 1]; e++) { int t = P.nbr[e]; if (t != v && lab[t] == a && !seen[t]) { seen[t] = 1; q.push_back(t); } }
  return (int)q.size() == want;
}
int main(int c, char** v) {
  Prob P; if (c < 3 || !readTask(v[1], P)) return 2; Rng R(atoi(v[2])); double u = 100.0 / P.N; Args a;
  vector<Best> pool;
  for (int r = 0; r < 6; r++) {
    Search S(P, R.next()); S.S.init(P, grow(P, kStart(P), R)); S.beta = u; int kills = 0;
    for (int i = 0; i < 40000; i++) {
      S.flip(u); if (i % 200 == 0) { S.merge(u); S.split(u); }
      if (i % 97 == 0) { int x = R.below(P.n); if (S.S.mem[S.S.lab[x]].size() > 1) { bool q = connectedWithout(P, S.S.lab, x); S.S.limit = 40; CHECK(q || !S.S.canLeave(x), "canLeave(%d) says yes and is wrong", x); S.S.limit = 1 << 30; CHECK(q == S.S.canLeave(x), "canLeave(%d) says %d", x, !q); S.S.limit = 40; kills += !q; } }
      if (i % 5000 == 4999) { double e = S.S.cost(), w = S.S.viol; int k = S.S.k; S.S.recount(); CHECK(std::fabs(e - S.S.cost()) < 1e-7 && std::fabs(w - S.S.viol) < 1e-7, "running cost %.12g, recount %.12g; violation %.12g, %.12g", e, S.S.cost(), w, S.S.viol); State T; T.init(P, S.S.lab); CHECK(T.k == k && std::fabs(T.cost() - e) < 1e-7, "k %d, from labels %d", k, T.k); }
    }
    CHECK(kills > 0 || P.n < 20, "no cut vertex was ever met");
    Best b = plainRun(P, a, R, CLK.s() + 0.02); if (b.ok) pool.push_back(b);
  }
  int covers = 0;
  for (auto& x : pool) for (auto& y : pool) {
    if (&x == &y) continue; Prob Q; vector<int> piece; overlay(P, {&x.lab, &y.lab}, Q, piece); vector<int> l(Q.n); for (int q = 0; q < P.n; q++) l[piece[q]] = x.lab[q];
    State T; T.init(Q, l); CHECK(std::fabs(T.cost() - x.cost) < 1e-7, "cost on pieces %.10g, on vertices %.10g", T.cost(), x.cost);
    Cover C = coverPair(P, x, y); if (C.comps < 2) continue; covers++; CHECK(C.b.ok, "a cover of two answers must exist"); State Z; Z.init(P, C.b.lab);
    CHECK(std::fabs(Z.cost() - C.b.cost) < 1e-7 && Z.k == C.b.k && Z.feasible(), "cover cost %.10g, from labels %.10g, k %d %d", C.b.cost, Z.cost(), C.b.k, Z.k); CHECK(P.parts || C.b.cost <= std::min(x.cost, y.cost) + 1e-9, "cover above both parents");
  }
  printf("ok pool %zu covers %d\n", pool.size(), covers); return 0;
}
