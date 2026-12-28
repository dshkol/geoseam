// The 257th neighbour aborts the first search. A stale mark on vertex 2
// must not impersonate the search from vertex 260 on the next call.
#include "core.hpp"
Clock CLK;

int main() {
  Prob p;
  p.n = 261;
  p.p = 1;
  p.x.resize(p.n);
  p.w.resize(p.n, 1);
  p.cnt = p.w;
  vector<vector<int>> adj(p.n);
  auto link = [&](int a, int b) {
    adj[a].push_back(b);
    adj[b].push_back(a);
  };
  for (int i = 1; i <= 257; ++i) link(0, i);
  link(2, 258);
  link(258, 259);
  link(259, 260);

  for (const auto& row : adj) {
    p.off.push_back(p.nbr.size());
    p.nbr.insert(p.nbr.end(), row.begin(), row.end());
  }
  p.off.push_back(p.nbr.size());
  p.prep();

  State s;
  s.init(p, vector<int>(p.n));
  return s.canLeave(0) || s.canLeave(259);
}
