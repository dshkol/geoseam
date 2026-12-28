// geoSEAM: read a task, write a labelling.
#pragma once
#include "core.hpp"
#include <unistd.h>
#include <zlib.h>

struct Json {   // just enough JSON for a task file: walks the text once, keeps numbers in flat arrays
  std::string t; size_t i = 0;
  void ws() { while (i < t.size() && (t[i] == ' ' || t[i] == '\n' || t[i] == '\t' || t[i] == '\r')) i++; }
  char peek() { ws(); return i < t.size() ? t[i] : 0; }
  bool eat(char c) { if (peek() == c) { i++; return true; } return false; }
  std::string str() { std::string o; ws(); i++; while (i < t.size() && t[i] != '"') { if (t[i] == '\\') i++; o += t[i++]; } i++; return o; }
  double num() { ws(); char* e; double v = strtod(&t[i], &e); i = e - t.data(); return v; }
  void flat(vector<double>& o) { char c = peek(); if (c == '[') { i++; if (eat(']')) return; do flat(o); while (eat(',')); eat(']'); } else if (c == 'n') { i += 4; o.push_back(NAN); } else o.push_back(num()); }
  void skip() { char c = peek(); if (c == '"') str(); else if (c == '{' || c == '[') { char d = c == '{' ? '}' : ']'; i++; if (eat(d)) return; do { if (c == '{') { str(); eat(':'); } skip(); } while (eat(',')); eat(d); } else while (i < t.size() && !strchr(",]} \n\r\t", t[i])) i++; }
  template <class Fn> void object(Fn f) { if (!eat('{')) return; if (eat('}')) return; do { std::string k = str(); eat(':'); f(k); } while (eat(',')); eat('}'); }
};

inline bool readTask(const std::string& path, Prob& P) {
  gzFile f = gzopen(path.c_str(), "rb"); if (!f) return false; gzbuffer(f, 1 << 20);
  Json J; size_t cap = 1 << 22, len = 0; J.t.resize(cap); int g; while ((g = gzread(f, &J.t[len], (unsigned)(cap - len))) > 0) { len += g; if (len == cap) J.t.resize(cap *= 2); } gzclose(f); J.t.resize(len);
  vector<double> K, E, X, W, EW, one; double lam = 0, lo = NAN, hi = NAN; bool kNull = true; int xr = 0;
  J.object([&](const std::string& k) {
    if (k == "problem") J.object([&](const std::string& q) {
      if (q == "k") { if (J.peek() == 'n') J.skip(); else { kNull = false; bool arr = J.peek() == '['; J.flat(K); if (!arr) K.push_back(K[0]); } }
      else if (q == "lambda") { if (J.peek() == 'n') J.skip(); else lam = J.num(); }
      else if (q == "lower") { if (J.peek() == 'n') J.skip(); else lo = J.num(); }
      else if (q == "upper") { if (J.peek() == 'n') J.skip(); else hi = J.num(); }
      else if (q == "objective") P.parts = J.str() == "parts"; else J.skip(); });
    else if (k == "instance") J.object([&](const std::string& q) {
      if (q == "n") P.n = (int)J.num(); else if (q == "edges") J.flat(E); else if (q == "x") J.flat(X);
      else if (q == "w") { if (J.peek() == 'n') J.skip(); else J.flat(W); } else if (q == "edge_weight") { if (J.peek() == 'n') J.skip(); else J.flat(EW); } else J.skip(); });
    else J.skip(); });
  (void)xr; int n = P.n, m = (int)E.size() / 2; if (n <= 0) return false; P.p = (int)(X.size() / n); if (P.p == 0) { P.p = 1; X.assign(n, 0); }
  int p = P.p; P.N = n; P.cnt.assign(n, 1); P.w = W.empty() ? vector<double>(n, 1) : W; P.x = X;
  vector<double> mean(p, 0); for (int v = 0; v < n; v++) for (int c = 0; c < p; c++) mean[c] += X[(size_t)v * p + c] / n;
  double T = 0; for (int v = 0; v < n; v++) for (int c = 0; c < p; c++) { double& y = P.x[(size_t)v * p + c]; y -= mean[c]; T += y * y; }
  // Vertices are renumbered breadth first, so that neighbours lie close in memory; `orig` maps back.
  { vector<vector<int>> ad(n); for (int e = 0; e < m; e++) { int i = (int)E[2 * e], j = (int)E[2 * e + 1]; ad[i].push_back(j); ad[j].push_back(i); }
    auto bfs = [&](int s) { vector<int> o{s}; vector<char> in(n, 0); in[s] = 1; for (size_t h = 0; h < o.size(); h++) for (int u : ad[o[h]]) if (!in[u]) { in[u] = 1; o.push_back(u); } for (int v = 0; v < n; v++) if (!in[v]) o.push_back(v); return o; };
    P.orig = bfs(bfs(0).back()); vector<int> nw(n); for (int i = 0; i < n; i++) nw[P.orig[i]] = i; for (double& e : E) e = nw[(int)e];
    vector<double> x2((size_t)n * p), w2(n); for (int i = 0; i < n; i++) { w2[i] = P.w[P.orig[i]]; for (int c = 0; c < p; c++) x2[(size_t)i * p + c] = P.x[(size_t)P.orig[i] * p + c]; } P.x.swap(x2); P.w.swap(w2); }
  double a = T > 0 ? std::sqrt(100 / T) : 0; for (double& y : P.x) y *= a; P.base = 0; for (double y : P.x) P.base += y * y;
  double Et = 0; if (EW.empty()) EW.assign(m, 1); for (double e : EW) Et += e; double ce = Et > 0 ? lam * 100 / Et : 0; P.hasCut = ce > 0;
  P.off.assign(n + 1, 0); for (double e : E) P.off[(int)e + 1]++; for (int v = 0; v < n; v++) P.off[v + 1] += P.off[v];
  P.nbr.assign(2 * m, 0); P.ew.assign(2 * m, 0); vector<int> at(P.off.begin(), P.off.end() - 1);
  for (int e = 0; e < m; e++) { int i = (int)E[2 * e], j = (int)E[2 * e + 1]; P.nbr[at[i]] = j; P.ew[at[i]++] = EW[e] * ce; P.nbr[at[j]] = i; P.ew[at[j]++] = EW[e] * ce; }
  double Wt = 0, wmin = 1e300; for (double w : P.w) { Wt += w; wmin = std::min(wmin, w); }
  P.lo = std::isnan(lo) ? -1e300 : lo * (1 - 5e-10); P.hi = std::isnan(hi) ? 1e300 : hi * (1 + 5e-10);
  if (!std::isnan(lo) && lo <= wmin) P.lo = -1e300; if (P.hi >= Wt) P.hi = 1e300;
  P.hasW = P.lo > -1e299 || P.hi < 1e299;
  P.kmin = 1; P.kmax = n; if (!kNull) { P.kmin = std::max(1, (int)K[0]); P.kmax = std::isnan(K[1]) ? n : std::min(n, (int)K[1]); }
  if (P.lo > 0) P.kmax = std::min(P.kmax, (int)std::floor(Wt / P.lo + 1e-9)); if (P.hi < 1e299) P.kmin = std::max(P.kmin, (int)std::ceil(Wt / P.hi - 1e-9));
  if (P.kmax < P.kmin) P.kmax = P.kmin;
  P.wscale = P.lo > 0 && P.hi < 1e299 ? (P.lo + P.hi) / 2 : P.lo > 0 ? P.lo : P.hi < 1e299 ? P.hi : 1;
  P.prep(); return true;
}

inline void writeLabels(const std::string& out, const Prob& P, const vector<int>& l) {
  vector<int> lab(l.size()); for (size_t i = 0; i < l.size(); i++) lab[P.orig[i]] = l[i];
  std::string tmp = out + ".tmp" + std::to_string(getpid()), b; b.reserve(lab.size() * 5 + 2); b += '['; char s[16];
  for (size_t i = 0; i < lab.size(); i++) { if (i) b += ','; int l = snprintf(s, 16, "%d", lab[i]); b.append(s, l); } b += ']';
  FILE* f = fopen(tmp.c_str(), "wb"); if (!f) return; fwrite(b.data(), 1, b.size(), f); fclose(f); rename(tmp.c_str(), out.c_str());
}
