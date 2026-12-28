// geoSEAM: the command line. Usage is in README.md.
#include "io.hpp"
Clock CLK;

#include "start.hpp"
#include "recombine.hpp"

int main(int argc, char** argv) {
  if (argc % 2 == 0) return 2;
  Args a; for (int i = 1; i + 1 < argc; i += 2) { std::string k = argv[i], v = argv[i + 1];
    if (k == "--task") a.task = v; else if (k == "--out") a.out = v; else if (k == "--seed") a.seed = strtoull(v.c_str(), 0, 10); else if (k == "--deadline") a.deadline = atof(v.c_str()); else if (k == "--method") a.method = v; else if (k == "--dump") a.dump = v; else {
      double x = atof(v.c_str());
      if (k.size() < 3 || !std::isfinite(x) || std::abs(x) > 1e9) return 2;
      a.kv[k.substr(2)] = x;
    } }
  if (a.method != "evolve" && a.method != "plain") return 2;
  if (!std::isfinite(a.deadline) || a.deadline <= 0 || a.par("popmin",5) < 1 || a.par("runs",1) < 1 ||
      a.par("msweeps",10000) <= 0 || a.par("rsweeps",20000) <= 0 ||
      a.par("kevery",400) < 0 || (a.par("kevery",400) > 0 && a.par("kevery",400) < 1) ||
      a.par("kper",8) < 0 || (a.par("kper",8) > 0 && a.par("kper",8) < 1)) return 2;
  a.runs = (int)a.par("runs", 1); a.verbose = a.par("verbose", 0) > 0; a.A.T0 = a.par("T0", a.A.T0); a.A.T1 = a.par("T1", a.A.T1); a.A.kEvery = a.par("kevery", a.A.kEvery); a.A.stray = a.par("stray", a.A.stray);
  PULL = a.par("pull", 0.002); LIMIT = (int)a.par("limit", 40);
  Prob P; if (!readTask(a.task, P)) { fprintf(stderr, "cannot read the task\n"); return 2; }
  if (!a.kv.count("kevery")) a.A.kEvery = a.par("kper", 8) * std::max(5.0, P.n / (double)kStart(P));   // a split costs time in proportion to the part
  double end = a.deadline - std::max(0.12, 0.01 * a.deadline) - P.n * 1e-6;
  Best G = run(P, a, end);
  if (!G.ok) { fprintf(stderr, "no valid answer found\n"); return 3; }
  return writeLabels(a.out, P, G.lab) ? 0 : 4;
}
