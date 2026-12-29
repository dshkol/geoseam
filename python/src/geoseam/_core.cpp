// The only file that knows both Python and the core.
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>

#include <algorithm>
#include <cstdint>
#include <type_traits>
#include <vector>

#include "geoseam.h"

namespace nb = nanobind;
using namespace nb::literals;

template <class T, class Shape>
using In = nb::ndarray<const T, Shape, nb::c_contig, nb::device::cpu>;
using Numbers = In<double, nb::ndim<1>>;
using Places = In<int, nb::ndim<1>>;
using Out = nb::ndarray<nb::numpy, int, nb::ndim<1>>;

template <class A>
static auto copied(const A& a) {
  return std::vector<std::decay_t<decltype(*a.data())>>(a.data(), a.data() + a.size());
}

static Out array(const std::vector<int>& v) {
  int* data = new int[std::max<size_t>(v.size(), 1)];
  std::copy(v.begin(), v.end(), data);
  nb::capsule owner(data, [](void* p) noexcept { delete[] static_cast<int*>(p); });
  return Out(data, {v.size()}, owner);
}

// x has one row per place. Pairs count from 0. An empty weight is 1 for each place.
static nb::dict solve(In<double, nb::ndim<2>> x, Places start, Places end, Numbers price, Numbers weight, double lower,
                      double upper, int k_min, int k_max, uint64_t seed, double effort, double seconds,
                      int cores) {
  geoseam::Problem p;
  p.n = static_cast<int>(x.shape(0));
  p.p = static_cast<int>(x.shape(1));
  p.x = copied(x);
  p.from = copied(start);
  p.to = copied(end);
  p.price = copied(price);
  p.weight = copied(weight);
  p.lower = lower;
  p.upper = upper;
  p.k_min = k_min;
  p.k_max = k_max;
  geoseam::Options o;
  o.seed = seed;
  o.effort = effort;
  o.seconds = seconds;
  o.cores = cores;
  // Runs the handlers of signals that have come in. Python only does so on its main thread; elsewhere this does nothing.
  o.interrupted = [] {
    nb::gil_scoped_acquire held;
    return PyErr_CheckSignals() != 0;
  };
  geoseam::Answer a;
  {
    nb::gil_scoped_release released;
    a = geoseam::solve(p, o);
  }
  if (a.status == geoseam::Status::interrupted) throw nb::python_error();   // what the handler raised
  static const char* names[] = {"ok", "bad_input", "impossible", "not_found"};
  nb::dict out;
  out["status"] = names[static_cast<int>(a.status)];
  out["reason"] = a.reason;
  out["labels"] = array(a.labels);
  out["k"] = a.k;
  out["variation"] = a.variation;
  out["cost"] = a.cost;
  out["moves"] = a.moves;
  return out;
}

// Which separate piece of the map each of n places is in, numbered from 0 in order of first appearance.
static Out pieces(int n, Places start, Places end) {
  std::vector<int> up(n), number(n, -1), out(n);
  for (int v = 0; v < n; v++) up[v] = v;
  auto top = [&](int v) {
    while (up[v] != v) v = up[v] = up[up[v]];
    return v;
  };
  for (size_t e = 0; e < start.size(); e++) up[top(start(e))] = top(end(e));
  int k = 0;
  for (int v = 0; v < n; v++) {
    int t = top(v);
    if (number[t] < 0) number[t] = k++;
    out[v] = number[t];
  }
  return array(out);
}

// Numbers from the standard normal distribution, the same for a seed in R and in Python.
static nb::ndarray<nb::numpy, double, nb::ndim<1>> noise(size_t count, uint64_t seed) {
  const std::vector<double> v = geoseam::noise(count, seed);
  double* data = new double[std::max<size_t>(count, 1)];
  std::copy(v.begin(), v.end(), data);
  nb::capsule owner(data, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  return {data, {count}, owner};
}

NB_MODULE(_core, m) {
  m.doc() = "The solver in C++. Used by the rest of the package; not a public interface.";
  m.def("solve", &solve, "x"_a, "start"_a, "end"_a, "price"_a, "weight"_a, "lower"_a, "upper"_a, "k_min"_a, "k_max"_a,
        "seed"_a, "effort"_a, "seconds"_a, "cores"_a);
  m.def("pieces", &pieces, "n"_a, "start"_a, "end"_a);
  m.def("noise", &noise, "count"_a, "seed"_a);
}
