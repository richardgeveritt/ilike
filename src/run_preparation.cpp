#include "run_preparation.h"
#include <atomic>
#include <chrono>
#include <cstdint>

namespace ilike
{

size_t default_seed()
{
  // (the time since a fixed date, and that since the machine started; and the
  // number of calls, since a coarse clock gives two calls the same time)
  static std::atomic<uint64_t> calls{0};
  const uint64_t date = uint64_t(std::chrono::system_clock::now().time_since_epoch().count());
  const uint64_t running = uint64_t(std::chrono::steady_clock::now().time_since_epoch().count());
  uint64_t z = date + (running << 20) + (++calls) * 0x9e3779b97f4a7c15ULL;
  // splitmix64's last step (Steele, Lea and Flood, 2014): seeds of runs started
  // close together are far apart, so that seed + 1, seed + 2, ... of one, which
  // some methods use, are not those of another
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return size_t((z ^ (z >> 31)) >> 11);
}

}
