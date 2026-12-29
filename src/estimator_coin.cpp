#include "estimator_coin.h"
#include "hooks.h"
#include "likelihood_estimator.h"
#include "likelihood_estimator_output.h"

namespace ilike
{

double estimator_coin_log_bound(const LikelihoodEstimator &estimator, const std::string &name, const Parameters &parameters)
{
  double bound = estimator.coin_log_bound(parameters);
  if (!std::isfinite(bound))
    ilike::stop(name + ": bernoulli_factory(sbi(…)) needs an ABC likelihood whose kernel has a known height (euclidean_uniform_abc, "
               "lp_uniform_abc or gaussian_abc) and a fixed tolerance; this one has no known bound at these parameters.");
  return bound;
}

EstimatorCoin::EstimatorCoin(std::shared_ptr<LikelihoodEstimator> estimator_in, const std::string &name_in)
  : estimator(estimator_in), name(name_in)
{
}

EstimatorCoin::~EstimatorCoin()
{
}

bool EstimatorCoin::flip(RandomNumberGenerator &rng, const Parameters &parameters) const
{
  double bound = estimator_coin_log_bound(*this->estimator, this->name, parameters);
  if (!this->output)
  {
    // (the estimator is not among the algorithm's factors, so it is set up
    // here, once, as the algorithm sets up its factors)
    this->estimator->setup(parameters);
    this->output.reset(this->estimator->initialise(parameters));
  }
  this->output->simulate(parameters);
  double estimate = this->output->evaluate(parameters);
  if (estimate == -arma::datum::inf)
    return false;
  // (with the uniform kernel the estimate is 0 or the bound, so a hit is heads
  // without a uniform; the comparison then still draws one, which keeps the
  // rule one line)
  return std::log(runif(rng)) < estimate - bound;
}

EstimatorBoundFactor::EstimatorBoundFactor(std::shared_ptr<LikelihoodEstimator> estimator_in, const std::string &name_in,
                                           Data* data_in)
  : LikelihoodFactor(data_in), estimator(estimator_in), name(name_in)
{
}

double EstimatorBoundFactor::likelihood_evaluate(const Parameters &input) const
{
  return estimator_coin_log_bound(*this->estimator, this->name, input);
}

arma::mat EstimatorBoundFactor::likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  ilike::stop(this->name + ": a bernoulli_factory factor has no gradient; use a move without gradients.");
}

}
