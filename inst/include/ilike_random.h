#ifndef ILIKE_RANDOM_H
#define ILIKE_RANDOM_H

#include <cstdint>
#include <memory>

namespace ilike {

/*!
The random number generator of ilike: xoshiro256+ 1.0. Every draw of a run comes
from one of these, through the functions of distributions.h. It can be given to the
distributions of the standard library and of Boost.

The generator, its jump and its seeding by SplitMix64 were written in 2016-2019 by
David Blackman and Sebastiano Vigna (vigna@acm.org, https://prng.di.unimi.it), and
adapted to C++ in 2018-2023 by Ralf Stubner (daqana GmbH) in the file xoshiro.h of
the R package dqrng (https://github.com/daqana/dqrng). Both dedicated their code to
the public domain, without any warranty:
<http://creativecommons.org/publicdomain/zero/1.0/>. ilike took it from dqrng 0.4.1,
and a seed gives the numbers that dqrng's xoshiro256plus gives.

Only the upper 53 bits of a number should be used: the lowest three fail tests of
linearity.
*/
class RandomNumberGenerator final {
public:
  using result_type = uint64_t;

  static constexpr result_type min() { return 0; }
  static constexpr result_type max() { return ~result_type(0); }

  RandomNumberGenerator() { this->seed(0x85c6ea9eb065ebeeULL); }
  RandomNumberGenerator(result_type seed_in) { this->seed(seed_in); }
  RandomNumberGenerator(result_type seed_in, result_type stream) {
    this->seed(seed_in, stream);
  }

  // the state from a seed, by SplitMix64
  void seed(result_type seed_in) {
    for (int i = 0; i < 4; ++i) {
      uint64_t z = (seed_in += 0x9e3779b97f4a7c15ULL);
      z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
      z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
      this->s[i] = z ^ (z >> 31);
    }
  }

  // the same, then `stream` long jumps: streams of one seed do not overlap
  void seed(result_type seed_in, result_type stream) {
    this->seed(seed_in);
    this->long_jump(stream);
  }

  result_type operator()() {
    const uint64_t result = this->s[0] + this->s[3];
    const uint64_t t = this->s[1] << 17;
    this->s[2] ^= this->s[0];
    this->s[3] ^= this->s[1];
    this->s[1] ^= this->s[2];
    this->s[0] ^= this->s[3];
    this->s[2] ^= t;
    this->s[3] = (this->s[3] << 45) | (this->s[3] >> 19);
    return result;
  }

  // n long jumps, each as far as 2^192 draws
  void long_jump(result_type n) {
    static const uint64_t jump[4] = {0x76e15d3efefdcbbfULL, 0xc5004e441c522fb3ULL,
                                     0x77710069854ee241ULL, 0x39109bb02acbe635ULL};
    for (; n > 0; --n) {
      uint64_t to[4] = {0, 0, 0, 0};
      for (int i = 0; i < 4; ++i)
        for (int b = 0; b < 64; ++b) {
          if (jump[i] & (uint64_t(1) << b))
            for (int k = 0; k < 4; ++k)
              to[k] ^= this->s[k];
          (*this)();
        }
      for (int k = 0; k < 4; ++k)
        this->s[k] = to[k];
    }
  }

  // a copy, `stream` long jumps ahead
  std::unique_ptr<RandomNumberGenerator> clone(result_type stream) const {
    std::unique_ptr<RandomNumberGenerator> copy(new RandomNumberGenerator(*this));
    copy->long_jump(stream);
    return copy;
  }

  // a number of [0, 1) from the upper 53 bits of a draw
  double uniform01() { return double((*this)() >> 11) * 0x1.0p-53; }

private:
  uint64_t s[4];
};

} // namespace ilike

#endif
