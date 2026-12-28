// The command line's files: read a task (JSON, gzipped or not), write a labelling.
#pragma once
#include <unistd.h>
#include <zlib.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include "../src/geoseam.hpp"
using std::vector;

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

inline bool readTask(const std::string& path, geoseam::Problem& P) {
  Json J; if (!readGzipText(path, J.t)) return false;
  vector<double> K, E, EW; double lam = 0; bool kNull = true, hasInst = false;
  std::string instFile;
  auto maybe = [](Json& I, double& v) { if (I.peek() == 'n') I.skip(); else v = I.num(); };
  auto list = [](Json& I, vector<double>& v) { if (I.peek() == 'n') I.skip(); else I.flat(v); };
  auto readInst = [&](Json& I) {
    hasInst = true;
    I.object([&](const std::string& q) {
      if (q == "n") { double n = I.num(); P.n = n >= 1 && n < 1e9 ? (int)n : 0; }
      else if (q == "edges") I.flat(E);
      else if (q == "x") I.flat(P.x);
      else if (q == "w") list(I, P.weight);
      else if (q == "edge_weight") list(I, EW);
      else I.skip();
    });
  };
  J.object([&](const std::string& k) {
    if (k == "problem") J.object([&](const std::string& q) {
      if (q == "k") {
        if (J.peek() == 'n') J.skip();
        else { kNull = false; bool pair = J.peek() == '['; J.flat(K); if (!pair && !K.empty()) K.push_back(K[0]); }
      }
      else if (q == "lambda") maybe(J, lam);
      else if (q == "lower") maybe(J, P.lower);
      else if (q == "upper") maybe(J, P.upper);
      else if (q == "objective") P.most_regions = J.str() == "parts";
      else J.skip();
    });
    else if (k == "instance") readInst(J);
    else if (k == "instance_file") instFile = J.str();
    else J.skip();
  });
  if (!hasInst && !instFile.empty()) {
    std::string full = instFile;
    size_t slash = path.find_last_of('/');
    if (instFile[0] != '/' && slash != std::string::npos) full = path.substr(0, slash + 1) + instFile;
    Json IJ; if (!readGzipText(full, IJ.t)) return false;
    readInst(IJ);
  }
  size_t n = P.n, m = E.size() / 2;
  if (!n || (E.size() & 1) || P.x.size() % n || (!EW.empty() && EW.size() != m)) return false;
  P.p = (int)(P.x.size() / n);
  P.k_min = 1; P.k_max = P.n;
  if (!kNull) {
    if (K.size() != 2 || !(K[0] >= 1 && K[0] < 1e9)) return false;
    if (std::isnan(K[1])) K[1] = std::max<double>(P.n, K[0]);
    if (!(K[1] >= K[0] && K[1] < 1e9)) return false;
    P.k_min = (int)K[0]; P.k_max = (int)K[1];
  }
  if (!std::isfinite(lam) || lam < 0) return false;
  for (double l : {P.lower, P.upper}) if (std::isnan(l) || (std::isfinite(l) && l < 0)) return false;
  for (double v : E) { if (!(v >= 0 && v < (double)n)) return false; }
  for (size_t e = 0; e < m; e++) { P.from.push_back((int)E[2 * e]); P.to.push_back((int)E[2 * e + 1]); }
  // cost = 100 * D / T + lambda * 100 * (weight of the borders / weight of all pairs)
  double total = 0;
  if (EW.empty()) EW.assign(m, 1);
  for (double w : EW) { if (!std::isfinite(w) || w <= 0) return false; total += w; }
  if (lam > 0) for (double w : EW) P.price.push_back(w * (lam * 100 / total));
  return true;
}

inline bool writeLabels(const std::string& out, const vector<int>& lab) {
  if (out.empty()) return false;
  std::string tmp = out + ".tmp" + std::to_string(getpid()), b = "[";
  for (size_t i = 0; i < lab.size(); i++) { if (i) b += ','; b += std::to_string(lab[i]); }
  b += ']';
  FILE* f = fopen(tmp.c_str(), "wb"); if (!f) return false;
  bool ok = fwrite(b.data(), 1, b.size(), f) == b.size();
  if (fclose(f) != 0) ok = false;
  if (ok && rename(tmp.c_str(), out.c_str()) == 0) return true;
  unlink(tmp.c_str());
  return false;
}
