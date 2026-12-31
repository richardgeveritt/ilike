#ifndef RQMCPOINTS_H
#define RQMCPOINTS_H

#include "ilike_maths.h"
#include "linear_algebra.h"
#include <boost/random/detail/sobol_table.hpp>
#include <cstdint>
#include <vector>

namespace ilike
{

// (dev/algorithms/kalman.md QM-2, QM-4) Randomised quasi-Monte Carlo points:
// at each step of a filter, N points of a randomised Sobol' point set, point
// i for member (or particle) i, coordinate r the r-th standard normal that
// member draws at the step. Each value is a pure function of (key, step,
// coordinate, index), so coordinates can be added as members need them (a
// Sobol' coordinate and its scramble depend on that coordinate alone) and
// no state is shared.
//
// The points: Sobol' by direct construction, x_i = XOR of the direction
// numbers v_k over the set bits k of i (32 bits), with Joe & Kuo's direction
// numbers as shipped by Boost (3667 coordinates). The randomisation, one per
// (key, step, coordinate): nested uniform (Owen) scrambling by the
// hash-based method of Laine & Karras (2011) as improved by Burley (2020),
// or a random digital shift (XOR with one random 32-bit number). Below the
// 32 bits, a uniform from a hash of (key, step, coordinate, index) fills the
// remaining digits, so each point is uniform on (0, 1) (never 0 or 1).
class RQMCPoints
{
public:
  enum Scramble { owen = 1, shift = 2 };
  uint64_t key = 0;
  int scramble = owen;

  static size_t maximum_coordinates() { return boost::random::detail::qrng_tables::sobol::max_dimension; }

  double uniform(uint64_t step, uint32_t coordinate, uint32_t index) const
  {
    const uint64_t h = mix(mix(this->key ^ (step * 0x9e3779b97f4a7c15ULL)) ^ (uint64_t(coordinate) * 0xbf58476d1ce4e5b9ULL));
    const uint32_t seed = uint32_t(h >> 32);
    uint32_t x = sobol(coordinate, index);
    if (this->scramble == owen)
      x = reverse(owen_permutation(reverse(x), seed));
    else
      x = x ^ seed;
    const uint64_t low = mix(h ^ (uint64_t(index) * 0x94d049bb133111ebULL));
    // x / 2^32 plus (0, 1) / 2^32 from 52 random bits
    return (double(x) + (double(low >> 12) + 0.5) * 0x1.0p-52) * 0x1.0p-32;
  }

  double normal(uint64_t step, uint32_t coordinate, uint32_t index) const
  {
    return maths::normal_quantile(this->uniform(step, coordinate, index));
  }

  // Which point each member takes at a step: a uniformly random permutation
  // of 0, ..., N - 1, new at each step. Without it, member i would take
  // point i at every step, and two scramblings of one Sobol' point are
  // strongly dependent (nested scrambling keeps or flips its leading digits
  // together), so a member's draws at successive steps would be tied
  // (measured: a variance of the log-likelihood estimate that did not fall
  // as N grew). Randomly permuted array-RQMC.
  void order(uint64_t step, size_t N, std::vector<uint32_t> &out) const
  {
    out.resize(N);
    for (size_t i = 0; i < N; ++i)
      out[i] = uint32_t(i);
    uint64_t state = mix(this->key ^ (step * 0x9e3779b97f4a7c15ULL) ^ 0x2545f4914f6cdd1dULL);
    for (size_t i = N; i > 1; --i)
    {
      state = mix(state + 0x9e3779b97f4a7c15ULL);
      const size_t j = size_t((unsigned __int128)(state) * i >> 64);
      std::swap(out[i - 1], out[j]);
    }
  }

private:
  static uint64_t mix(uint64_t z)
  {
    // splitmix64's finaliser
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }

  static uint32_t reverse(uint32_t x)
  {
    x = ((x >> 1) & 0x55555555u) | ((x & 0x55555555u) << 1);
    x = ((x >> 2) & 0x33333333u) | ((x & 0x33333333u) << 2);
    x = ((x >> 4) & 0x0f0f0f0fu) | ((x & 0x0f0f0f0fu) << 4);
    x = ((x >> 8) & 0x00ff00ffu) | ((x & 0x00ff00ffu) << 8);
    return (x >> 16) | (x << 16);
  }

  // Burley (2020), "Practical hash-based Owen scrambling": a hash in which
  // each bit depends only on the bits below it, so on the bit-reversed value
  // it permutes each digit given the digits above it (nested scrambling)
  static uint32_t owen_permutation(uint32_t x, uint32_t seed)
  {
    x ^= x * 0x3d20adeau;
    x += seed;
    x *= (seed >> 16) | 1u;
    x ^= x * 0x05526c56u;
    x ^= x * 0x53a22864u;
    return x;
  }

  // the direction numbers, all coordinates, made once (thread-safe static)
  static const std::vector<uint32_t>& directions()
  {
    static const std::vector<uint32_t> table = make_directions();
    return table;
  }

  static std::vector<uint32_t> make_directions()
  {
    typedef boost::random::detail::qrng_tables::sobol tables;
    const size_t D = tables::max_dimension;
    std::vector<uint32_t> v(D * 32);
    for (size_t k = 0; k < 32; ++k)
      v[k] = uint32_t(1) << (31 - k);
    for (size_t d = 1; d < D; ++d)
    {
      const uint32_t poly = tables::polynomial(d - 1);
      unsigned degree = 0;
      while ((poly >> (degree + 1)) != 0)
        ++degree;
      std::vector<uint32_t> m(32);
      for (unsigned k = 0; k < degree; ++k)
        m[k] = tables::minit(d - 1, k);
      for (unsigned j = degree; j < 32; ++j)
      {
        uint32_t p = poly;
        m[j] = m[j - degree];
        for (unsigned k = 0; k < degree; ++k, p >>= 1)
        {
          unsigned rem = degree - k;
          m[j] ^= ((p & 1u) * m[j - rem]) << rem;
        }
      }
      for (size_t k = 0; k < 32; ++k)
        v[d * 32 + k] = m[k] << (31 - k);
    }
    return v;
  }

  static uint32_t sobol(uint32_t coordinate, uint32_t index)
  {
    const uint32_t* v = &directions()[size_t(coordinate) * 32];
    uint32_t x = 0;
    for (unsigned k = 0; index != 0; ++k, index >>= 1)
      if (index & 1u)
        x ^= v[k];
    return x;
  }
};

}

#endif
