#include "block_poisson.h"

namespace ilike
{

void block_poisson_seeds(std::vector<uint64_t> &seeds, bool &refresh_one, size_t blocks, RandomNumberGenerator &rng)
{
  if (seeds.size() != blocks)
  {
    seeds.resize(blocks);
    for (size_t l = 0; l < blocks; ++l)
      seeds[l] = uint64_t(rng());
  }
  else if (refresh_one)
  {
    size_t l = std::min(size_t(runif(rng) * double(blocks)), blocks - 1);
    seeds[l] = uint64_t(rng());
  }
  refresh_one = false;
}

double block_poisson_log_abs(const std::vector<std::vector<double>> &estimates, double mean, double lower, double &sign)
{
  const size_t L = estimates.size();
  double log_abs = 0.0;
  sign = 1.0;
  for (size_t l = 0; l < L; ++l)
  {
    log_abs += lower / double(L) + mean;
    for (double x : estimates[l])
    {
      double term = (-x - lower) / (mean * double(L));
      if (term < 0.0)
        sign = -sign;
      log_abs += std::log(std::abs(term));
    }
  }
  return log_abs;
}

}
