// geoSEAM: read a task, write a labelling.
#pragma once
#include "core.hpp"
#include <unistd.h>
#include <climits>
#include <stdexcept>
#include <zlib.h>

struct Json {   // just enough JSON for a task file: walks the text once, keeps numbers in flat arrays
  std::string t; size_t i = 0;
  void ws() { while (i < t.size() && (t[i] == ' ' || t[i] == '\n' || t[i] == '\t' || t[i] == '\r')) i++; }
  char peek() { ws(); return i < t.size() ? t[i] : 0; }
  bool eat(char c) { if (peek() == c) { i++; return true; } return false; }
  void require(bool ok) { if (!ok) throw std::invalid_argument("invalid task"); }
  std::string str() {
    require(eat('"'));
    std::string o;
    while (i < t.size() && t[i] != '"') {
      if (t[i] == '\\') ++i;
      require(i < t.size());
      o += t[i++];
    }
    require(eat('"'));
    return o;
  }
  double num() {
    ws(); char* e;
    double v = strtod(t.c_str()+i, &e);
    require(e != t.c_str()+i && std::isfinite(v));
    i = e - t.data();
    return v;
  }
  bool nullValue() {
    if (peek() != 'n') return false;
    require(t.compare(i, 4, "null") == 0);
    i += 4;
    return true;
  }
  void numbers(vector<double>& o, bool allowOpen = false) {
    require(eat('['));
    if (eat(']')) return;
    do {
      if (allowOpen && o.size() == 1 && nullValue()) o.push_back(NAN);
      else o.push_back(num());
    } while (eat(','));
    require(eat(']'));
  }
  size_t matrix(vector<double>& o, size_t width = 0) {
    require(eat('['));
    if (eat(']')) return 0;
    do {
      size_t start = o.size();
      numbers(o);
      if (!width) width = o.size() - start;
      require(width && o.size() - start == width);
    } while (eat(','));
    require(eat(']'));
    return width;
  }
  void skip(int depth=0) { require(depth < 100); char c = peek(); if (c == '"') str(); else if (c == '{' || c == '[') { char d = c == '{' ? '}' : ']'; i++; if (eat(d)) return; do { if (c == '{') { str(); eat(':'); } skip(depth+1); } while (eat(',')); eat(d); } else while (i < t.size() && !strchr(",]} \n\r\t", t[i])) i++; }
  template <class Fn> void object(Fn f) { require(eat('{')); if (eat('}')) return; do { std::string k = str(); require(eat(':')); f(k); } while (eat(',')); require(eat('}')); }
};

inline bool readTask(const std::string& path, Prob& P) try {
  gzFile f = gzopen(path.c_str(), "rb"); if (!f) return false; gzbuffer(f, 1 << 20);
  Json J; size_t cap = 1 << 22, len = 0; J.t.resize(cap); int g; while ((g = gzread(f, &J.t[len], (unsigned)(cap - len))) > 0) { len += g; if (len == cap) J.t.resize(cap *= 2); } if (gzclose(f) != Z_OK || g < 0) return false; J.t.resize(len);
  vector<double> K, E, X, W, EW; double lam = 0, lo = NAN, hi = NAN; bool kNull = true, haveW = false, haveEW = false; size_t width = 0;
  J.object([&](const std::string& k) {
    if (k == "problem") J.object([&](const std::string& q) {
      if (q == "k") { if (!J.nullValue()) { kNull = false; bool arr = J.peek() == '['; if (arr) J.numbers(K,true); else K.assign(2,J.num()); } }
      else if (q == "lambda") { if (!J.nullValue()) lam = J.num(); }
      else if (q == "lower") { if (!J.nullValue()) lo = J.num(); }
      else if (q == "upper") { if (!J.nullValue()) hi = J.num(); }
      else if (q == "objective") P.parts = J.str() == "parts"; else J.skip(); });
    else if (k == "instance") J.object([&](const std::string& q) {
      if (q == "n") { double n = J.num(); J.require(n >= 1 && n < INT_MAX && n == floor(n)); P.n = (int)n; } else if (q == "edges") J.matrix(E,2); else if (q == "x") width = J.matrix(X);
      else if (q == "w") { if (!J.nullValue()) { haveW = true; J.numbers(W); } } else if (q == "edge_weight") { if (!J.nullValue()) { haveEW = true; J.numbers(EW); } } else J.skip(); });
    else J.skip(); });
  int n = P.n;
  if (J.peek() || n <= 0 || E.size() > INT_MAX || !width || width > INT_MAX ||
      X.size()/width != (size_t)n || (haveW && W.size() != (size_t)n) ||
      (haveEW && EW.size() != E.size()/2) || lam < 0 || lo < 0 || hi < 0 || lo > hi) return false;
  for (double v : E) if (v < 0 || v >= n || v != floor(v)) return false;
  for (size_t j = 0; j < E.size(); j += 2) if (E[j] == E[j+1]) return false;
  for (double x : X) if (std::abs(x) > 1e100 || (x && std::abs(x) < 1e-100)) return false;
  if (lo > 1e100 || hi > 1e100 || lam > 1e100) return false;
  for (double w : W) if (w < 0 || w > 1e100) return false;
  for (double w : EW) if (w <= 0 || w > 1e100) return false;
  if (!kNull) {
    if (K.size() != 2) return false;
    if (std::isnan(K[1])) K[1] = n;
    if (K[0] < 1 || K[1] > n || K[0] > K[1] || K[0] != floor(K[0]) || K[1] != floor(K[1])) return false;
  }
  int m = E.size()/2;
  P.p = width;
  int p = P.p; P.N = n; P.cnt.assign(n, 1); P.w = W.empty() ? vector<double>(n, 1) : W; P.x = X;
  vector<double> mean(p, 0); for (int v = 0; v < n; v++) for (int c = 0; c < p; c++) mean[c] += X[(size_t)v * p + c] / n;
  for (int c = 0; c < p; c++) {
    int v = 1;
    while (v < n && X[(size_t)v*p+c] == X[c]) ++v;
    if (v == n) mean[c] = X[c];
  }
  double T = 0; for (int v = 0; v < n; v++) for (int c = 0; c < p; c++) { double& y = P.x[(size_t)v * p + c]; y -= mean[c]; T += y * y; }
  // Vertices are renumbered breadth first, so that neighbours lie close in memory; `orig` maps back.
  { vector<vector<int>> ad(n); for (int e = 0; e < m; e++) { int i = (int)E[2 * e], j = (int)E[2 * e + 1]; ad[i].push_back(j); ad[j].push_back(i); }
    auto bfs = [&](int s) { vector<int> o{s}; vector<char> in(n, 0); in[s] = 1; for (size_t h = 0; h < o.size(); h++) for (int u : ad[o[h]]) if (!in[u]) { in[u] = 1; o.push_back(u); } J.require(o.size() == (size_t)n); return o; };
    P.orig = bfs(bfs(0).back()); vector<int> nw(n); for (int i = 0; i < n; i++) nw[P.orig[i]] = i; for (double& e : E) e = nw[(int)e];
    vector<double> x2((size_t)n * p), w2(n); for (int i = 0; i < n; i++) { w2[i] = P.w[P.orig[i]]; for (int c = 0; c < p; c++) x2[(size_t)i * p + c] = P.x[(size_t)P.orig[i] * p + c]; } P.x.swap(x2); P.w.swap(w2); }
  double a = T > 0 ? std::sqrt(100 / T) : 0; for (double& y : P.x) y *= a; P.base = 0; for (double y : P.x) P.base += y * y;
  double Et = 0; if (EW.empty()) EW.assign(m, 1); for (double e : EW) Et += e; double ce = Et > 0 ? lam * 100 / Et : 0; P.hasCut = ce > 0;
  P.off.assign(n + 1, 0); for (double e : E) P.off[(int)e + 1]++; for (int v = 0; v < n; v++) P.off[v + 1] += P.off[v];
  P.nbr.assign(2 * m, 0); P.ew.assign(2 * m, 0); vector<int> at(P.off.begin(), P.off.end() - 1);
  for (int e = 0; e < m; e++) { int i = (int)E[2 * e], j = (int)E[2 * e + 1]; P.nbr[at[i]] = j; P.ew[at[i]++] = EW[e] * ce; P.nbr[at[j]] = i; P.ew[at[j]++] = EW[e] * ce; }
  double Wt = 0, wmin = 1e300; for (double w : P.w) { Wt += w; wmin = std::min(wmin, w); }
  if (!std::isfinite(Wt) || (hi == 0 && Wt > 0)) return false;
  P.lo = std::isnan(lo) ? -1e300 : lo * (1 - 5e-10); P.hi = std::isnan(hi) ? 1e300 : hi * (1 + 5e-10);
  if (!std::isnan(lo) && lo <= wmin) P.lo = -1e300; if (P.hi >= Wt) P.hi = 1e300;
  P.hasW = P.lo > -1e299 || P.hi < 1e299;
  P.kmin = 1; P.kmax = n; if (!kNull) { P.kmin = std::max(1, (int)K[0]); P.kmax = std::isnan(K[1]) ? n : std::min(n, (int)K[1]); }
  if (P.lo > 0) P.kmax = (int)std::min<double>(P.kmax, floor(Wt/P.lo + 1e-9));
  if (P.hi < 1e299) {
    double needed = ceil(Wt/P.hi - 1e-9);
    if (needed > P.kmax) return false;
    P.kmin = std::max(P.kmin, (int)needed);
  }
  if (P.kmax < P.kmin) return false;
  P.wscale = P.lo > 0 && P.hi < 1e299 ? (P.lo + P.hi) / 2 : P.lo > 0 ? P.lo : P.hi < 1e299 ? P.hi : 1;
  P.prep(); return true;
} catch (const std::invalid_argument&) { return false; }

inline bool writeLabels(const std::string& out, const Prob& P, const vector<int>& l) {
  vector<int> lab(l.size()); for (size_t i = 0; i < l.size(); i++) lab[P.orig[i]] = l[i];
  std::string tmp = out + ".tmp" + std::to_string(getpid()), b; b.reserve(lab.size() * 5 + 2); b += '['; char s[16];
  for (size_t i = 0; i < lab.size(); i++) { if (i) b += ','; int l = snprintf(s, 16, "%d", lab[i]); b.append(s, l); } b += ']';
  FILE* f = fopen(tmp.c_str(), "wb"); if (!f) return false;
  bool ok = fwrite(b.data(), 1, b.size(), f) == b.size();
  if (fclose(f) || !ok || rename(tmp.c_str(), out.c_str())) { unlink(tmp.c_str()); return false; }
  return true;
}
