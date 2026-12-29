#include <cmath>
#include "hooks.h"
#include "element_importance_estimator.h"
#include "element_importance_estimator_output.h"
#include "factors.h"
#include "particle.h"
#include "vector_index.h"
#include "rqmc_transform.h"

namespace ilike
{

ElementImportanceEstimator::ElementImportanceEstimator()
  :LikelihoodEstimator()
{
}

ElementImportanceEstimator::ElementImportanceEstimator(RandomNumberGenerator* rng_in, size_t* seed_in, Data* data_in,
                                                       Factors* inner_factors_in, const std::vector<size_t> &data_factors_in,
                                                       const std::string &variable_in, size_t points_in, size_t blocks_in, bool correlated_in,
                                                       SimulateIndependentProposalPtr simulate_in, GetMatrixPtr own_log_in, bool smcfixed_flag_in)
  :LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in),
   latent(variable_in, "integrate " + variable_in + " with is(…, by = element)", std::max(points_in, size_t(1)), simulate_in,
          data_factors_in, own_log_in)
{
  this->inner_factors.reset(inner_factors_in);
  this->variable = variable_in;
  this->points = std::max(points_in, size_t(1));
  this->blocks = std::max(blocks_in, size_t(1));
  this->correlated = correlated_in;
  this->simulate = simulate_in;
}

ElementImportanceEstimator::~ElementImportanceEstimator()
{
}

ElementImportanceEstimator::ElementImportanceEstimator(const ElementImportanceEstimator &another)
  :LikelihoodEstimator(another)
{
  this->make_copy(another);
}

void ElementImportanceEstimator::operator=(const ElementImportanceEstimator &another)
{
  if (this == &another)
    return;
  LikelihoodEstimator::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimator* ElementImportanceEstimator::duplicate() const
{
  return new ElementImportanceEstimator(*this);
}

void ElementImportanceEstimator::make_copy(const ElementImportanceEstimator &another)
{
  this->inner_factors.reset((another.inner_factors != NULL) ? another.inner_factors->duplicate() : NULL);
  this->latent = another.latent;
  this->variable = another.variable;
  this->points = another.points;
  this->blocks = another.blocks;
  this->correlated = another.correlated;
  this->simulate = another.simulate;
  this->random_numbers = another.random_numbers;
  this->transform = another.transform;
}

LikelihoodEstimatorOutput* ElementImportanceEstimator::initialise()
{
  return new ElementImportanceEstimatorOutput(this);
}

LikelihoodEstimatorOutput* ElementImportanceEstimator::initialise(const Parameters &parameters)
{
  return this->initialise();
}

void ElementImportanceEstimator::setup()
{
}

void ElementImportanceEstimator::setup(const Parameters &parameters)
{
}

void ElementImportanceEstimator::specific_change_data(Data* new_data)
{
}

double ElementImportanceEstimator::log_estimate(const Parameters &parameters, const std::vector<uint64_t> &seeds) const
{
  const std::string who = "integrate " + this->variable + " with is(…, by = element)";
  // the values the draws read (u left out: the simulator writes it)
  Parameters given;
  for (auto v = parameters.vector_begin(); v != parameters.vector_end(); ++v)
    if (v->first != this->variable)
      given.overwrite_variable(v->first, *v->second.first);
  for (auto v = parameters.any_begin(); v != parameters.any_end(); ++v)
    if (v->first != this->variable)
      given(v->first) = *v->second.first;
  // the N points, block k's elements of each from block k's generator
  const size_t K = seeds.size(), N = this->points;
  std::vector<arma::mat> candidates(N);
  size_t T = 0;
  // (dev/algorithms/abc.md QM-A1) random_numbers = rqmc: element t of
  // point n from coordinate t of Sobol' point n (E4's arrangement: each
  // element's average over the points is a one-dimensional quasi-Monte Carlo
  // estimate); a new randomisation from the first block's seed
  if (this->random_numbers != 0)
  {
    candidates = rqmc_transformed_points(this->transform, *this->rng, given, this->variable, N, seeds[0], this->random_numbers,
                                         who.substr(0, who.size() - 1) + ", random_numbers = rqmc)");
    T = candidates[0].n_elem;
    for (size_t n = 1; n < N; ++n)
      if (candidates[n].n_elem != T)
        ilike::stop(who + ": the draws of " + this->variable + " from its distribution differ in size.");
  }
  for (size_t k = 0; (k < K) && (this->random_numbers == 0); ++k)
  {
    RandomNumberGenerator block(*this->rng);
    block.seed(seeds[k]);
    for (size_t n = 0; n < N; ++n)
    {
      Parameters drawn = this->simulate(block, given);
      const arma::mat* value = static_cast<const Parameters&>(drawn).find_vector(this->variable);
      if (value == NULL)
        ilike::stop(who + ": a draw of " + this->variable + " from its distribution has no value.");
      if ((k == 0) && (n == 0))
      {
        T = value->n_elem;
        for (size_t m = 0; m < N; ++m)
          candidates[m].set_size(value->n_rows, value->n_cols);
      }
      if (value->n_elem != T)
        ilike::stop(who + ": the draws of " + this->variable + " from its distribution differ in size.");
      // block k: the elements t with floor(t K / T) = k
      const size_t first = (k*T + K - 1)/K, last = ((k + 1)*T + K - 1)/K;
      for (size_t t = first; t < std::min(last, T); ++t)
        candidates[n](t) = (*value)(t);
    }
  }
  // the data at the first point, and the change at each element and point
  Parameters at = given;
  at[this->variable] = candidates[0];
  Particle particle(at, this->inner_factors.get(), NULL, NULL);
  const double first = particle.evaluate_likelihoods(this->latent.get_latent_index());
  if (!std::isfinite(first))
  {
    if (first == -arma::datum::inf)
      ilike::stop(who + ": the data's density at the first point drawn is zero, which the estimate made element by element cannot "
                 "start from (it needs the data's density positive wherever " + this->variable + "'s distribution puts mass).");
    return first;
  }
  arma::mat full, own;
  this->latent.element_changes(particle, candidates, full, own);
  double total = first;
  const double log_n = std::log(double(N));
  for (arma::uword t = 0; t < full.n_rows; ++t)
    total += LatentCandidates::log_sum_exp(full.row(t)) - log_n;
  return total;
}

}
