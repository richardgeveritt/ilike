#ifndef BERNOULLIFACTORY_H
#define BERNOULLIFACTORY_H

#include "linear_algebra.h"
#include <vector>
#include <memory>
#include "distributions.h"
#include "parameters.h"

namespace ilike
{

// (mcmc-kernels.md BA-2) A factor written bernoulli_factory(flip = cpp::f,
// log_bound = cpp::b, bound = upper | lower): its likelihood L cannot be
// evaluated, but a coin can be flipped at any parameters, and its value in
// the target is the log of a bound b. With bound = upper, b >= L and the coin
// is heads with probability L/b; with bound = lower, b <= L and the coin is
// heads with probability b/L. f(rng, parameters, data) returns true for heads.
typedef bool (*BernoulliFactoryFlipPtr)(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data);

// (BA-3) a coin: flip returns true for heads. The function coin above, and
// the estimator coin (estimator_coin.h) made from a likelihood estimator with
// a known bound (an ABC likelihood: bernoulli_factory(sbi(…))). One virtual
// call per flip; moves without coins never flip.
class BernoulliCoin
{
public:
  virtual ~BernoulliCoin() {}
  virtual bool flip(RandomNumberGenerator &rng, const Parameters &parameters) const=0;
};

class FunctionCoin : public BernoulliCoin
{
public:
  FunctionCoin(BernoulliFactoryFlipPtr flip_in, const Data* data_in) : flip_function(flip_in), data(data_in) {}
  bool flip(RandomNumberGenerator &rng, const Parameters &parameters) const
  {
    return this->flip_function(rng, parameters, *this->data);
  }
private:
  BernoulliFactoryFlipPtr flip_function;
  const Data* data;
};

// The coins of a move's factors (all with upper bounds, or all with lower
// bounds: the product of their probabilities is then one coin of the same
// kind, heads when every coin is heads), held by the move. The decision is
// in accept_step.h (decide_by_factors).
class BernoulliFactory
{
public:
  BernoulliFactory(const std::vector<std::shared_ptr<const BernoulliCoin>> &coins_in, bool lower_in)
    : coins(coins_in), lower(lower_in) {}

  // one flip of the product coin at parameters: stops at the first tail
  bool all_heads(RandomNumberGenerator &rng, const Parameters &parameters) const
  {
    for (const auto &coin : this->coins)
      if (!coin->flip(rng, parameters))
        return false;
    return true;
  }
  bool lower_bounds() const { return this->lower; }
  bool empty() const { return this->coins.empty(); }

private:
  std::vector<std::shared_ptr<const BernoulliCoin>> coins;
  bool lower;
};

}

#endif
