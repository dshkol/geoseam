// The command line: geoseam --task FILE --out FILE [--seed N] [--deadline SECONDS | --effort AMOUNT] [--cores N]
// Exit codes: 0 an answer was written, 2 the arguments or the task cannot be read, 3 no valid answer.
#include <chrono>
#include "io.h"

int main(int argc, char** argv) {
  auto start = std::chrono::steady_clock::now();
  std::string task, out; double deadline = 5; geoseam::Options o; bool byWork = false;
  for (int i = 1; i < argc; i += 2) {
    if (i + 1 >= argc) { fprintf(stderr, "missing value for %s\n", argv[i]); return 2; }
    std::string k = argv[i], v = argv[i + 1];
    if (k == "--task") task = v;
    else if (k == "--out") out = v;
    else if (k == "--seed") o.seed = strtoull(v.c_str(), nullptr, 10);
    else if (k == "--deadline") { deadline = atof(v.c_str()); byWork = false; }
    else if (k == "--effort") { o.effort = atof(v.c_str()); byWork = true; }
    else if (k == "--cores") o.cores = atoi(v.c_str());
    else if (k == "--method" && v == "evolve") {}   // the only one; the lab's scripts name it
    else { fprintf(stderr, "bad argument: %s %s\n", argv[i], argv[i + 1]); return 2; }
  }
  geoseam::Problem p;
  if (!readTask(task, p)) { fprintf(stderr, "cannot read the task\n"); return 2; }
  if (!byWork) {   // what is left after reading, less a reserve for writing
    double used = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    o.seconds = std::max(1e-3, deadline - std::max(0.12, 0.01 * deadline) - p.n * 1e-6 - used);
  }
  geoseam::Answer a = geoseam::solve(p, o);
  if (a.status != geoseam::Status::ok) {
    fprintf(stderr, "%s: %s\n", a.status == geoseam::Status::bad_input ? "cannot read the task" : "no valid answer found", a.reason.c_str());
    return a.status == geoseam::Status::bad_input ? 2 : 3;
  }
  if (!writeLabels(out, a.labels)) { fprintf(stderr, "cannot write labels\n"); return 2; }
  return 0;
}
