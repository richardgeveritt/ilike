#ifndef PARALLEL_FOR_H
#define PARALLEL_FOR_H

// The parallel loop of the engine: a ParallelWorker, and parallelFor(begin, end,
// worker, grain_size), which calls it on parts of [begin, end) from the threads of
// TBB. This is the one place that names the library: in R it is RcppParallel (TBB,
// or its own threads where TBB is off), since every R package in a session must
// share one copy of TBB; compiled with ILIKE_WITHOUT_R defined, it is TBB itself.
#ifdef ILIKE_WITHOUT_R
#include <cstddef>
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>
#include <tbb/task_arena.h>
#else
#include <RcppParallel.h>
#endif

namespace ilike
{

#ifdef ILIKE_WITHOUT_R

struct ParallelWorker
{
  ParallelWorker() {}
  virtual ~ParallelWorker() {}
  ParallelWorker(const ParallelWorker&) = delete;
  ParallelWorker& operator=(const ParallelWorker&) = delete;

  virtual void operator()(std::size_t begin, std::size_t end) = 0;
};

// The arena is one of its own, as in RcppParallel: a thread that waits for a loop
// started inside another loop can then not pick up a part of the outer one.
inline void parallelFor(std::size_t begin, std::size_t end, ParallelWorker &worker, std::size_t grain_size)
{
  tbb::task_arena arena;
  arena.execute([&]() {
    tbb::parallel_for(tbb::blocked_range<std::size_t>(begin, end, grain_size),
                      [&](const tbb::blocked_range<std::size_t> &part) { worker(part.begin(), part.end()); });
  });
}

#else

typedef RcppParallel::Worker ParallelWorker;
using RcppParallel::parallelFor;

#endif

}

#endif
