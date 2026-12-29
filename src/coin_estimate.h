#ifndef COINESTIMATE_H
#define COINESTIMATE_H

#include "linear_algebra.h"
#include "bernoulli_factory.h"
#include "custom_independent_proposal_kernel.h"
#include "likelihood_factor.h"
#include "ilike_header.h"

namespace ilike
{

class LikelihoodEstimator;

// (mcmc-kernels.md BA-4) bernoulli_factory(flip = …, log_bound = …, bound = …,
// points = m): the coin's likelihood L estimated without bias, as an
// importance sampler whose m points are draws of the coin at the parameters
// (the proposal, not evaluated: it cancels) and whose weight is the bound.
// - Upper bound (heads with probability p = L/b): a point is one flip, h = 1
//   for heads and 0 for tails, with weight b h; the mean weight is b H/m.
// - Lower bound (heads with probability p = b/L): a point is the number of
//   flips h up to and including the first heads (Geometric(p), mean 1/p),
//   with weight b h; the mean weight estimates b/p = L.
// The weight is log b + log h in both cases.
extern const char *const coin_estimate_variable; // "ilike_coin_flips"

class CoinFlipProposalKernel : public CustomIndependentProposalKernel
{
public:
  CoinFlipProposalKernel(BernoulliFactoryFlipPtr flip_in, const Data* data_in, bool lower_in);
  Kernel* duplicate() const { return new CoinFlipProposalKernel(*this); }
  ProposalKernel* proposal_kernel_duplicate() const { return new CoinFlipProposalKernel(*this); }
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const { return new CoinFlipProposalKernel(*this); }

  Parameters independent_simulate(RandomNumberGenerator &rng) const;
  Parameters independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const;
  void independent_simulate_many(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters,
                                 size_t number_of_points, std::vector<Parameters> &output) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const;

private:
  double draw(RandomNumberGenerator &rng, const Parameters &parameters) const;
  BernoulliFactoryFlipPtr flip;
  const Data* coin_data;
  bool lower;
};

class CoinWeightFactor : public LikelihoodFactor
{
public:
  CoinWeightFactor(EvaluateLogLikelihoodPtr log_bound_in, Data* data_in, bool lower_in);
  Factor* duplicate() const { return new CoinWeightFactor(*this); }
  LikelihoodFactor* likelihood_factor_duplicate() const { return new CoinWeightFactor(*this); }
  double likelihood_evaluate(const Parameters &input) const;
  // the largest weight: b for an upper coin (h is 0 or 1); none for a lower one
  double log_maximum(const Parameters &input) const;
  arma::mat likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const;

protected:
  void specific_set_data() {}

private:
  EvaluateLogLikelihoodPtr log_bound;
  bool lower;
};

// the importance sampler of m points described above
LikelihoodEstimator *make_coin_likelihood_estimator(RandomNumberGenerator *rng_in, size_t *seed_in, Data *data_in,
                                                    BernoulliFactoryFlipPtr flip_in, EvaluateLogLikelihoodPtr log_bound_in,
                                                    bool lower_in, size_t points_in);

}

#endif
