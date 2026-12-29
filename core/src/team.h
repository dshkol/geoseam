// Jobs side by side on several threads.
#pragma once
#include <condition_variable>
#include <exception>
#include <list>
#include <mutex>
#include "state.h"

namespace geoseam {
namespace detail {

// `next` gives the next job, told how much time is left and how many jobs are not finished, or an empty one if
// there is none for now; `take` gets what a job found. Both are called by one thread at a time.
//
// By work, results are taken in the order in which the jobs were given out, and a new job is given out when a
// result is taken, never sooner: `ahead` jobs are under way or waiting, however many threads there are. So what
// `next` and `take` see does not depend on the threads. By the clock, there are as many jobs as threads, and a
// result is taken as soon as it is there.
struct Job {
  double length = 0;                          // of the time there is
  std::function<Best(Meter&, double)> work;   // told when to stop
};

struct Team {
  Meter& meter;   // of the whole search: the work of a job is added when its result is taken
  int cores;

  void run(int ahead, double end, const std::function<Job(double, int)>& next, const std::function<void(const Best&)>& take) {
    enum Stage { waiting, begun, done };
    struct Entry { Job job; Meter meter; Best found; Stage stage; };
    std::list<Entry> entries;
    std::mutex lock;
    std::condition_variable changed;
    std::exception_ptr failed;
    const bool byClock = meter.byClock;

    auto give = [&] {
      while (static_cast<int>(entries.size()) < ahead) {
        double left = end - meter.now();
        if (!byClock) for (const Entry& e : entries) left -= e.job.length;
        Job job = next(left, static_cast<int>(entries.size()));
        if (!job.work) break;
        entries.push_back({std::move(job), meter.fresh(), Best(), waiting});
      }
    };
    auto accept = [&](std::list<Entry>::iterator e) {
      meter.work.add(e->meter.work);
      Best found = std::move(e->found);
      entries.erase(e);
      take(found);
      give();
    };
    auto work = [&](bool caller) {
      std::unique_lock<std::mutex> hold(lock);
      try {
        while (!failed && !entries.empty()) {
          auto e = std::find_if(entries.begin(), entries.end(), [](const Entry& x) { return x.stage == waiting; });
          if (e != entries.end()) {
            e->stage = begun;
            hold.unlock();
            double stop = e->meter.now() + e->job.length;
            e->found = e->job.work(e->meter, byClock ? std::min(stop, end) : stop);
            hold.lock();
            e->stage = done;
            if (byClock) accept(e);
            else while (!entries.empty() && entries.front().stage == done) accept(entries.begin());
            changed.notify_all();
          } else if (caller) {   // it goes on asking whether to stop
            changed.wait_for(hold, std::chrono::milliseconds(50));
            hold.unlock();
            meter.poll();
            hold.lock();
          } else changed.wait(hold);
        }
      } catch (...) {
        if (!hold.owns_lock()) hold.lock();
        if (!failed) failed = std::current_exception();
        meter.stopAll();
        changed.notify_all();
      }
    };

    vector<std::thread> others;
    {
      std::lock_guard<std::mutex> hold(lock);   // the others wait until the first jobs are there
      int threads = byClock ? cores : std::min(cores, ahead);
      try {
        others.reserve(threads);
        while (static_cast<int>(others.size()) + 1 < threads) others.emplace_back(work, false);
      } catch (const std::exception&) {}        // no more to be had: go on with these
      if (byClock) ahead = static_cast<int>(others.size()) + 1;
      try { give(); } catch (...) { failed = std::current_exception(); }
    }
    work(true);
    for (std::thread& t : others) t.join();
    if (failed) std::rethrow_exception(failed);
  }
};

}  // namespace detail
}  // namespace geoseam
