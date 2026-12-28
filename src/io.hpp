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
  std::string str() {
    std::string o; ws(); if (i >= t.size() || t[i] != '"') return o; i++;
    while (i < t.size() && t[i] != '"') { if (t[i] == '\\') { i++; if (i >= t.size()) break; } o += t[i++]; }
    if (i < t.size()) i++;
    return o;
  }
  double num() { ws(); if (i >= t.size()) return NAN; char* e; double v = strtod(&t[i], &e); if (e == &t[i]) return NAN; i = e - t.data(); return v; }
  void flat(vector<double>& o) {
    char c = peek();
    if (c == '[') { i++; if (eat(']')) return; do flat(o); while (eat(',')); eat(']'); }
    else if (c == 'n') { i = std::min(t.size(), i + 4); o.push_back(NAN); }
    else o.push_back(num());
  }
  void skip() {
    char c = peek();
    if (c == '"') str();
    else if (c == '{' || c == '[') { char d = c == '{' ? '}' : ']'; i++; if (eat(d)) return; do { if (c == '{') { str(); eat(':'); } skip(); } while (eat(',')); eat(d); }
    else while (i < t.size() && !strchr(",]} \n\r\t", t[i])) i++;
  }
  template <class Fn> void object(Fn f) { if (!eat('{')) return; if (eat('}')) return; do { std::string k = str(); if (!eat(':')) return; f(k); } while (eat(',')); eat('}'); }
};

inline bool readGzipText(const std::string& path, std::string& out) {
  gzFile f = gzopen(path.c_str(), "rb"); if (!f) return false; gzbuffer(f, 1 << 20);
  size_t cap = 1 << 22, len = 0; out.resize(cap); int g;
  while ((g = gzread(f, &out[len], (unsigned)std::min<size_t>(cap - len, 1u << 28))) > 0) {
    len += (size_t)g; if (len == cap) out.resize(cap *= 2);
  }
  gzclose(f); if (g < 0) return false; out.resize(len); return true;
}

inline bool readTask(const std::string& path, Prob& P) {
  Json J; if (!readGzipText(path, J.t)) return false;
  vector<double> K, E, X, W, EW; double lam = 0, lo = NAN, hi = NAN; bool kNull = true, kArr = false, hasInst = false;
  std::string instFile;
  auto readInst = [&](Json& I) {
    hasInst = true;
    I.object([&](const std::string& q) {
      if (q == "n") P.n = (int)I.num();
      else if (q == "edges") I.flat(E);
      else if (q == "x") I.flat(X);
      else if (q == "w") { if (I.peek() == 'n') I.skip(); else I.flat(W); }
      else if (q == "edge_weight") { if (I.peek() == 'n') I.skip(); else I.flat(EW); }
      else I.skip();
    });
  };
  J.object([&](const std::string& k) {
    if (k == "problem") J.object([&](const std::string& q) {
      if (q == "k") {
        if (J.peek() == 'n') J.skip();
        else { kNull = false; kArr = J.peek() == '['; J.flat(K); if (!kArr && !K.empty()) K.push_back(K[0]); }
      }
      else if (q == "lambda") { if (J.peek() == 'n') J.skip(); else lam = J.num(); }
      else if (q == "lower") { if (J.peek() == 'n') J.skip(); else lo = J.num(); }
      else if (q == "upper") { if (J.peek() == 'n') J.skip(); else hi = J.num(); }
      else if (q == "objective") P.parts = J.str() == "parts";
      else J.skip();
    });
    else if (k == "instance") readInst(J);
    else if (k == "instance_file") instFile = J.str();
    else J.skip();
  });
  if (!hasInst && !instFile.empty()) {
    std::string full = instFile;
    if (!instFile.empty() && instFile[0] != '/') {
      auto slash = path.find_last_of('/');
      if (slash != std::string::npos) full = path.substr(0, slash + 1) + instFile;
    }
    Json IJ; if (!readGzipText(full, IJ.t)) return false;
    readInst(IJ);
  }
  int n = P.n;
  if (n <= 0 || (E.size() & 1)) return false;
  int m = (int)(E.size() / 2);
  if (!kNull) {
    if (K.size() != 2 || std::isnan(K[0]) || !std::isfinite(K[0])) return false;
    if (!std::isnan(K[1]) && !std::isfinite(K[1])) return false;
    if (K[0] < 1 || (!std::isnan(K[1]) && K[1] < K[0])) return false;
  }
  if (!std::isfinite(lam) || lam < 0) return false;
  if (!std::isnan(lo) && (!std::isfinite(lo) || lo < 0)) return false;
  if (!std::isnan(hi) && (!std::isfinite(hi) || hi < 0)) return false;
  if (!W.empty() && (int)W.size() != n) return false;
  if (!EW.empty() && (int)EW.size() != m) return false;
  if (!X.empty() && (int)(X.size() % n) != 0) return false;
  for (double v : X) if (!std::isfinite(v)) return false;
  for (double v : W) if (!std::isfinite(v) || v < 0) return false;
  for (double v : EW) if (!std::isfinite(v) || v <= 0) return false;
  for (double v : E) if (!std::isfinite(v) || v < 0 || v >= n) return false;

  P.p = (int)(X.size() / n); if (P.p == 0) { P.p = 1; X.assign(n, 0); }
  int p = P.p; P.N = n; P.cnt.assign(n, 1); P.w = W.empty() ? vector<double>(n, 1) : W; P.x = X;
  // Center columns and prescale by max absolute deviation so squaring cannot overflow or underflow.
  vector<double> mean(p, 0);
  for (int c = 0; c < p; c++) {
    double mx = 0; for (int v = 0; v < n; v++) mx = std::max(mx, std::fabs(X[(size_t)v * p + c]));
    if (mx == 0) continue;
    double s = 0; for (int v = 0; v < n; v++) s += X[(size_t)v * p + c] / mx;
    mean[c] = (s / n) * mx;
  }
  double maxd = 0;
  for (int v = 0; v < n; v++) for (int c = 0; c < p; c++) {
    double& y = P.x[(size_t)v * p + c]; y -= mean[c];
    maxd = std::max(maxd, std::fabs(y));
  }
  double T = 0;
  if (maxd > 0) {
    for (double& y : P.x) { y /= maxd; T += y * y; }
  } else {
    std::fill(P.x.begin(), P.x.end(), 0.0);
  }
  // Vertices are renumbered breadth first, so that neighbours lie close in memory; `orig` maps back.
  { vector<vector<int>> ad(n);
    for (int e = 0; e < m; e++) { int i = (int)E[2 * e], j = (int)E[2 * e + 1]; ad[i].push_back(j); ad[j].push_back(i); }
    auto bfs = [&](int s) { vector<int> o{s}; vector<char> in(n, 0); in[s] = 1; for (size_t h = 0; h < o.size(); h++) for (int u : ad[o[h]]) if (!in[u]) { in[u] = 1; o.push_back(u); } return o; };
    vector<int> first = bfs(0);
    if ((int)first.size() != n) return false;
    P.orig = bfs(first.back());
    vector<int> nw(n); for (int i = 0; i < n; i++) nw[P.orig[i]] = i; for (double& e : E) e = nw[(int)e];
    vector<double> x2((size_t)n * p), w2(n);
    for (int i = 0; i < n; i++) { w2[i] = P.w[P.orig[i]]; for (int c = 0; c < p; c++) x2[(size_t)i * p + c] = P.x[(size_t)P.orig[i] * p + c]; }
    P.x.swap(x2); P.w.swap(w2); }
  double a = T > 0 ? std::sqrt(100.0 / T) : 0.0; for (double& y : P.x) y *= a; P.base = 0; for (double y : P.x) P.base += y * y;
  double Et = 0; if (EW.empty()) EW.assign(m, 1); for (double e : EW) Et += e; double ce = Et > 0 ? lam * 100 / Et : 0; P.hasCut = ce > 0;
  P.off.assign(n + 1, 0); for (double e : E) P.off[(int)e + 1]++; for (int v = 0; v < n; v++) P.off[v + 1] += P.off[v];
  P.nbr.assign(2 * m, 0); P.ew.assign(2 * m, 0); vector<int> at(P.off.begin(), P.off.end() - 1);
  for (int e = 0; e < m; e++) { int i = (int)E[2 * e], j = (int)E[2 * e + 1]; P.nbr[at[i]] = j; P.ew[at[i]++] = EW[e] * ce; P.nbr[at[j]] = i; P.ew[at[j]++] = EW[e] * ce; }
  double Wt = 0, wmin = 1e300; for (double w : P.w) { Wt += w; wmin = std::min(wmin, w); }
  P.infeasible = false;
  if (!std::isnan(lo) && !std::isnan(hi) && lo > hi * (1 + 1e-9)) { P.infeasible = true; return true; }
  if (!std::isnan(hi) && hi == 0 && Wt > 0) { P.infeasible = true; return true; }
  if (!std::isnan(lo) && lo > 0 && Wt == 0) { P.infeasible = true; return true; }
  P.lo = std::isnan(lo) ? -1e300 : lo * (1 - 5e-10); P.hi = std::isnan(hi) ? 1e300 : hi * (1 + 5e-10);
  if (!std::isnan(lo) && lo <= wmin) P.lo = -1e300;
  if (P.hi >= Wt) P.hi = 1e300;
  P.hasW = P.lo > -1e299 || P.hi < 1e299;
  P.kmin = 1; P.kmax = n;
  if (!kNull) {
    if (K[0] > n) { P.infeasible = true; return true; }
    P.kmin = std::max(1, (int)K[0]);
    P.kmax = std::isnan(K[1]) ? n : std::min(n, (int)K[1]);
  }
  if (P.lo > 0) P.kmax = std::min(P.kmax, (int)std::min<double>(n, std::floor(Wt / P.lo + 1e-9)));
  if (P.hi < 1e299) {
    double req = std::ceil(Wt / P.hi - 1e-9);
    if (req > n) { P.infeasible = true; return true; }
    P.kmin = std::max(P.kmin, (int)req);
  }
  if (P.kmax < P.kmin) { P.infeasible = true; return true; }
  P.wscale = P.lo > 0 && P.hi < 1e299 ? (P.lo + P.hi) / 2 : P.lo > 0 ? P.lo : P.hi < 1e299 ? P.hi : 1;
  P.loScale = P.lo > 0 ? P.lo : 1.0;
  P.hiScale = P.hi < 1e299 ? P.hi : 1.0;
  P.prep(); return true;
}

inline bool writeLabels(const std::string& out, const Prob& P, const vector<int>& l) {
  if (out.empty()) return false;
  vector<int> lab(l.size());
  std::unordered_map<int, int> id;
  for (size_t i = 0; i < l.size(); i++) {
    auto it = id.find(l[i]);
    int r = it == id.end() ? (id[l[i]] = (int)id.size()) : it->second;
    lab[P.orig[i]] = r;
  }
  std::string tmp = out + ".tmp" + std::to_string(getpid()), b; b.reserve(lab.size() * 5 + 2); b += '['; char s[16];
  for (size_t i = 0; i < lab.size(); i++) { if (i) b += ','; int nch = snprintf(s, 16, "%d", lab[i]); b.append(s, nch); } b += ']';
  FILE* f = fopen(tmp.c_str(), "wb"); if (!f) return false;
  bool ok = fwrite(b.data(), 1, b.size(), f) == b.size();
  if (fclose(f) != 0) ok = false;
  if (!ok) { unlink(tmp.c_str()); return false; }
  if (rename(tmp.c_str(), out.c_str()) != 0) { unlink(tmp.c_str()); return false; }
  return true;
}
