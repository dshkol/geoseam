// The only file that knows both R and the core.
#include <Rcpp.h>
#include "geoseam.h"

static void ask(void*) { R_CheckUserInterrupt(); }
static bool interrupted() { return R_ToplevelExec(ask, nullptr) == FALSE; }

// x has one column per place, so that the values of a place lie together. Pairs count from 1.
// [[Rcpp::export(rng = false)]]
Rcpp::List solve_cpp(Rcpp::NumericMatrix x, Rcpp::IntegerVector from, Rcpp::IntegerVector to, Rcpp::NumericVector price,
                     Rcpp::NumericVector weight, double lower, double upper, int k_min, int k_max, double seed,
                     double effort, double seconds, int cores) {
  geoseam::Problem p;
  p.n = x.ncol();
  p.p = x.nrow();
  p.x.assign(x.begin(), x.end());
  p.from.assign(from.begin(), from.end());
  p.to.assign(to.begin(), to.end());
  for (int& v : p.from) v--;
  for (int& v : p.to) v--;
  p.price.assign(price.begin(), price.end());
  p.weight.assign(weight.begin(), weight.end());
  p.lower = lower;
  p.upper = upper;
  p.k_min = k_min;
  p.k_max = k_max;
  geoseam::Options o;
  o.seed = static_cast<uint64_t>(seed);
  o.effort = effort;
  o.seconds = seconds;
  o.cores = cores;
  o.interrupted = interrupted;
  geoseam::Answer a = geoseam::solve(p, o);
  if (a.status == geoseam::Status::interrupted) throw Rcpp::internal::InterruptedException();
  static const char* names[] = {"ok", "bad_input", "impossible", "not_found"};
  return Rcpp::List::create(
      Rcpp::_["status"] = names[static_cast<int>(a.status)], Rcpp::_["reason"] = a.reason,
      Rcpp::_["labels"] = Rcpp::wrap(a.labels), Rcpp::_["k"] = a.k, Rcpp::_["variation"] = a.variation,
      Rcpp::_["cost"] = a.cost, Rcpp::_["moves"] = static_cast<double>(a.moves));
}

// Which separate piece of the map each of n places is in, numbered in order of first appearance.
// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector pieces_cpp(int n, Rcpp::IntegerVector from, Rcpp::IntegerVector to) {
  std::vector<int> up(n), number(n, 0);
  for (int v = 0; v < n; v++) up[v] = v;
  auto top = [&](int v) {
    while (up[v] != v) v = up[v] = up[up[v]];
    return v;
  };
  for (R_xlen_t e = 0; e < from.size(); e++) up[top(from[e] - 1)] = top(to[e] - 1);
  Rcpp::IntegerVector out(n);
  int k = 0;
  for (int v = 0; v < n; v++) {
    int t = top(v);
    if (!number[t]) number[t] = ++k;
    out[v] = number[t];
  }
  return out;
}

// Numbers from the standard normal distribution, the same for a seed in R and in Python.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector noise_cpp(double count, double seed) {
  return Rcpp::wrap(geoseam::noise(static_cast<std::size_t>(count), static_cast<uint64_t>(seed)));
}
