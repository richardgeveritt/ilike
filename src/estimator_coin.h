#ifndef ESTIMATORCOIN_H
#define ESTIMATORCOIN_H

#include "linear_algebra.h"
#include <memory>
#include "bernoulli_factory.h"
#include "likelihood_factor.h"

namespace ilike
{

class LikelihoodEstimator;
class LikelihoodEstimatorOutput;

// (mcmc-kernels.md BA-3) bernoulli_factory(sbi(…)): a coin made from a
// likelihood estimator whose estimate c^ is unbiased, non-negative and at most
// M(theta) = its log_maximum (an ABC likelihood: the mean of the kernel over
// the simulations, at most the kernel's height). One flip draws c^ afresh and
// is heads iff log u < log c^ - M, which happens with probability E[c^]/e^M:
// the likelihood over its bound, an upper coin. The estimator's simulations
// use its own random numbers (as in a pseudo-marginal move); u is the move's.
// The output is made at the first flip and reused, so flips are not
// thread-safe: the bound's factor below says so, which keeps the chains of
// MCMC() from running in parallel.
class EstimatorCoin : public BernoulliCoin
{
public:
  EstimatorCoin(std::shared_ptr<LikelihoodEstimator> estimator_in, const std::string &name_in);
  ~EstimatorCoin();
  bool flip(RandomNumberGenerator &rng, const Parameters &parameters) const;

private:
  std::shared_ptr<LikelihoodEstimator> estimator;
  std::string name;
  mutable std::unique_ptr<LikelihoodEstimatorOutput> output;
};

// The factor's value in the target: the log of the bound, M(theta).
class EstimatorBoundFactor : public LikelihoodFactor
{
public:
  EstimatorBoundFactor(std::shared_ptr<LikelihoodEstimator> estimator_in, const std::string &name_in, Data* data_in);
  Factor* duplicate() const { return new EstimatorBoundFactor(*this); }
  LikelihoodFactor* likelihood_factor_duplicate() const { return new EstimatorBoundFactor(*this); }
  double likelihood_evaluate(const Parameters &input) const;
  arma::mat likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const;
  bool thread_safe() const { return false; }

protected:
  void specific_set_data() {}

private:
  std::shared_ptr<LikelihoodEstimator> estimator;
  std::string name;
};

// the bound M(theta), stopping with a message when the estimator has none
double estimator_coin_log_bound(const LikelihoodEstimator &estimator, const std::string &name, const Parameters &parameters);

}

#endif
