#include "geoseam.h"
#include "recombine.h"

namespace geoseam {

using namespace detail;

static Answer finish(const Graph& P, Meter& meter, const Best& best) {
  Answer out;
  if (!best.ok) {
    out.reason = P.hasLimits ? "no division within the weight limits was found; try a longer search or looser limits"
                             : "no division with the number of regions asked for was found; try a longer search";
    return out;
  }
  std::vector<int> lab(P.n), number;
  for (int i = 0; i < P.n; i++) lab[P.orig[i]] = best.lab[i];
  for (int& l : lab) {
    if (l >= static_cast<int>(number.size())) number.resize(l + 1, -1);
    if (number[l] < 0) number[l] = out.k++;
    l = number[l];
  }
  State s;
  s.init(P, meter, best.lab);
  out.status = Status::ok;
  out.labels = std::move(lab);
  out.cost = s.cost();
  out.variation = P.base - s.F;
  return out;
}

// With one region per separate piece, or one per place, there is nothing to search for.
static bool onlyOneAnswer(const Graph& P, Meter& meter, Best& b) {
  if (P.kmin != P.kmax || (P.kmin != P.pieces() && P.kmin != P.n)) return false;
  b.lab.assign(P.n, 0);
  for (int g = 0; g < P.pieces(); g++) for (int v = P.piece[g]; v < P.piece[g + 1]; v++) b.lab[v] = P.kmin == P.n ? v : g;
  State s;
  s.init(P, meter, b.lab);
  b.ok = s.feasible(); b.k = s.k; b.cost = s.cost();
  return true;
}

// Reference machine seconds for effort 1. Small maps are searched well enough with less; how the rule was
// chosen is in design/library-design.md.
static double workFor(int n) { return 5 * std::min(1.0, n / 500.0) + 5 * n / 1000.0; }

Answer solve(const Problem& problem, const Options& options) {
  Answer out;
  bool byClock = options.seconds > 0;
  if (!std::isfinite(options.seconds) || (!byClock && !(options.effort > 0 && std::isfinite(options.effort)))) {
    out.status = Status::bad_input;
    out.reason = "effort, or seconds, must be a number above 0";
    return out;
  }
  if (options.cores < 1) {
    out.status = Status::bad_input;
    out.reason = "cores must be 1 or more";
    return out;
  }
  const int cores = std::min(options.cores, 256);
  Meter meter(byClock, options.interrupted);
  double end = byClock ? options.seconds : options.effort * workFor(std::max(0, problem.n));
  try {
    Graph P;
    Verdict v = build(problem, P, meter);
    if (v.status != Status::ok) { out.status = v.status; out.reason = v.reason; return out; }
    Best best;
    if (!onlyOneAnswer(P, meter, best)) {
      if (P.mostRegions) best = mostRegions(P, meter, options.seed, end, cores);
      else { Solver s(P, meter, options.seed, cores); s.solve(end); best = std::move(s.best); }
    }
    out = finish(P, meter, best);
  } catch (const Interrupted&) {
    out = Answer();
    out.status = Status::interrupted;
    out.reason = "interrupted";
  }
  out.moves = meter.work.proposals;
  out.spent = byClock ? meter.elapsed() : meter.work.seconds();
  return out;
}

std::vector<double> noise(std::size_t count, uint64_t seed) {
  std::vector<double> out(count);
  Rng rng(seed ^ 0x6E6F697365ull);   // not the numbers a search with this seed uses
  for (std::size_t i = 0; i < count; i += 2) {   // Box and Muller: two at a time
    const double r = std::sqrt(-2 * std::log(1 - rng.u())), a = 6.283185307179586 * rng.u();
    out[i] = r * std::cos(a);
    if (i + 1 < count) out[i + 1] = r * std::sin(a);
  }
  return out;
}

}  // namespace geoseam
