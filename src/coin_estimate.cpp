#include "coin_estimate.h"
#include "hooks.h"
#include "importance_sampler.h"
#include "exact_likelihood_estimator.h"
#include "vector_index.h"

namespace ilike
{

const char *const coin_estimate_variable = "ilike_coin_flips";

CoinFlipProposalKernel::CoinFlipProposalKernel(BernoulliFactoryFlipPtr flip_in, const Data* data_in, bool lower_in)
  : CustomIndependentProposalKernel(), flip(flip_in), coin_data(data_in), lower(lower_in)
{
}

double CoinFlipProposalKernel::draw(RandomNumberGenerator &rng, const Parameters &parameters) const
{
  if (!this->lower)
    return this->flip(rng, parameters, *this->coin_data) ? 1.0 : 0.0;
  // flips up to and including the first heads (no cap: the count is the
  // estimate; an interrupt is possible during a long run of tails)
  double flips = 1.0;
  while (!this->flip(rng, parameters, *this->coin_data))
  {
    flips = flips + 1.0;
    if (std::fmod(flips, 65536.0) == 0.0)
      ilike::check_user_interrupt();
  }
  return flips;
}

Parameters CoinFlipProposalKernel::independent_simulate(RandomNumberGenerator &rng) const
{
  ilike::stop("bernoulli_factory(…, points = m): the coin needs the parameters it is flipped at.");
}

Parameters CoinFlipProposalKernel::independent_simulate(RandomNumberGenerator &rng,
                                                        const Parameters &conditioned_on_parameters) const
{
  return Parameters(coin_estimate_variable, this->draw(rng, conditioned_on_parameters));
}

void CoinFlipProposalKernel::independent_simulate_many(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters,
                                                       size_t number_of_points, std::vector<Parameters> &output) const
{
  for (size_t i = 0; i < number_of_points; ++i)
    output.push_back(Parameters(coin_estimate_variable, this->draw(rng, conditioned_on_parameters)));
}

Parameters CoinFlipProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng) const
{
  return this->independent_simulate(rng);
}

Parameters CoinFlipProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                  const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng, conditioned_on_parameters);
}

CoinWeightFactor::CoinWeightFactor(EvaluateLogLikelihoodPtr log_bound_in, Data* data_in, bool lower_in)
  : LikelihoodFactor(data_in), log_bound(log_bound_in), lower(lower_in)
{
}

double CoinWeightFactor::likelihood_evaluate(const Parameters &input) const
{
  double h = input[coin_estimate_variable][0];
  if (h <= 0.0)
    return -arma::datum::inf;
  return this->log_bound(input, *this->data) + std::log(h);
}

double CoinWeightFactor::log_maximum(const Parameters &input) const
{
  return this->lower ? arma::datum::inf : this->log_bound(input, *this->data);
}

arma::mat CoinWeightFactor::likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  ilike::stop("bernoulli_factory(…, points = m): the estimate has no gradient; use a move without gradients.");
}

LikelihoodEstimator *make_coin_likelihood_estimator(RandomNumberGenerator *rng_in, size_t *seed_in, Data *data_in,
                                                    BernoulliFactoryFlipPtr flip_in, EvaluateLogLikelihoodPtr log_bound_in,
                                                    bool lower_in, size_t points_in)
{
  std::vector<LikelihoodEstimator *> weight;
  weight.push_back(new ExactLikelihoodEstimator(rng_in, seed_in, data_in, new CoinWeightFactor(log_bound_in, data_in, lower_in), true));
  // (as the ABC likelihood: the proposal is the simulator and is not
  // evaluated, so each weight is the factor alone; a fixed target; the
  // points' output not stored)
  return new ImportanceSampler(rng_in, seed_in, data_in, Parameters(), points_in, "", weight,
                               new CoinFlipProposalKernel(flip_in, data_in, lower_in), new VectorIndex(size_t(0)),
                               false, false, true, true, false, false, 100000, "");
}

}
