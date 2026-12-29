#include "linear_algebra.h"
#include "hooks.h"
#include <algorithm>
#include "factor_needs.h"
#include "mcmc.h"
#include "likelihood_estimator.h"
#include "annealed_likelihood_estimator.h"
#include "abc_likelihood_estimator.h"
#include "density_likelihood_estimator.h"
#include "element_importance_estimator.h"
#include "ensemble_kalman.h"
#include "importance_sampler.h"
#include "kalman_filter.h"
#include "multifidelity_likelihood_estimator.h"
#include "particle_filter.h"
#include "unnormalised_gradient_estimator.h"
#include "unnormalised_normaliser_estimator.h"

namespace ilike
{

static std::string kind_of_factor(const LikelihoodEstimator* f)
{
  if (dynamic_cast<const ParticleFilter*>(f) != NULL)
    return "a particle filter";
  if (dynamic_cast<const ImportanceSampler*>(f) != NULL)
    return "importance sampling or ABC";
  if (dynamic_cast<const SMC*>(f) != NULL)
    return "an SMC sampler";
  if (dynamic_cast<const EnsembleKalman*>(f) != NULL)
    return "an ensemble Kalman filter";
  if (dynamic_cast<const KalmanFilter*>(f) != NULL)
    return "a Kalman filter";
  if (dynamic_cast<const ABCLikelihoodEstimator*>(f) != NULL)
    return "an ABC likelihood";
  if (dynamic_cast<const DensityLikelihoodEstimator*>(f) != NULL)
    return "a likelihood estimated from simulations";
  if (dynamic_cast<const MultifidelityLikelihoodEstimator*>(f) != NULL)
    return "a multifidelity likelihood";
  if (dynamic_cast<const ElementImportanceEstimator*>(f) != NULL)
    return "importance sampling by element";
  if (dynamic_cast<const UnnormalisedNormaliserEstimator*>(f) != NULL)
    return "an estimated normalising constant";
  if (dynamic_cast<const UnnormalisedGradientEstimator*>(f) != NULL)
    return "an estimated gradient";
  return "";
}

FactorProperties describe(const LikelihoodEstimator &factor)
{
  FactorProperties p;
  p.value = !factor.is_estimate() ? FactorProperties::Value::exact
            : (factor.value_is_estimated() ? FactorProperties::Value::estimate : FactorProperties::Value::estimate_known);
  p.gradient = factor.gives_gradient();
  const LikelihoodEstimator* inside = &factor;
  const AnnealedLikelihoodEstimator* annealed = dynamic_cast<const AnnealedLikelihoodEstimator*>(inside);
  if (annealed != NULL)
  {
    inside = annealed->get_estimator();
  }
  if (inside != NULL)
    p.kind = kind_of_factor(inside);
  const ImportanceSampler* sampler = dynamic_cast<const ImportanceSampler*>(inside);
  p.same_again = (p.value != FactorProperties::Value::estimate) || ((sampler != NULL) && sampler->draws_nothing_given_points());
  return p;
}

// what is wrong with this factor for this need ("": nothing)
static std::string obstacle(const FactorNeed &need, const LikelihoodEstimator &factor, const FactorProperties &p)
{
  const std::string kind = p.kind.empty() ? "" : " (" + p.kind + ")";
  const bool random = (p.value == FactorProperties::Value::estimate);
  switch (need.kind)
  {
    case FactorNeed::Kind::exact_value:
      if (p.value == FactorProperties::Value::exact)
        return "";
      return " is an estimate" + kind;
    case FactorNeed::Kind::no_random_value:
      return random ? " is an estimate" + kind : "";
    case FactorNeed::Kind::same_again:
      return p.same_again ? "" : " is an estimate" + kind;
    case FactorNeed::Kind::gradient:
      return p.gradient ? "" : " has no gradient" + kind;
    case FactorNeed::Kind::several_threads:
      // (C5290) the same question as a parallel SMC's (an estimate draws from
      // the one generator and seed counter that all evaluations share)
      if (factor.supports_parallel_chunks())
        return "";
      return random ? " is an estimate, made with random numbers that the threads would share" + kind
                    : " keeps values while it is evaluated, which the threads would share" + kind;
    case FactorNeed::Kind::one_element_terms:
    {
      if (random)
        return ", which reads " + need.variable + ", is an estimate, which reads all of " + need.variable + " (not one element at a time)";
      const int separate = factor.terms_read_one_element(need.variable);
      if (separate == 0)
        return " has a term reading more than one element of " + need.variable + " (or all of it)";
      // (-1, not known, may be known once the model has run: asked there)
      return "";
    }
  }
  return "";
}

void check_factors(const std::vector<MCMC*> &moves, const std::vector<std::vector<size_t>> &own_factors,
                   const std::vector<LikelihoodEstimator*> &factors)
{
  std::vector<FactorProperties> properties;
  for (const LikelihoodEstimator* f : factors)
    properties.push_back((f != NULL) ? describe(*f) : FactorProperties());
  std::vector<std::string> problems, warnings;
  for (size_t m = 0; m < moves.size(); ++m)
  {
    std::vector<FactorNeed> needs;
    if (moves[m] != NULL)
      moves[m]->factor_needs(needs);
    for (const FactorNeed &need : needs)
    {
      std::string found;
      const std::vector<size_t> &list = need.given_factors ? need.factors : own_factors[m];
      for (size_t f : list)
      {
        if ((f >= factors.size()) || (factors[f] == NULL))
          continue;
        const std::string wrong = obstacle(need, *factors[f], properties[f]);
        if (!wrong.empty())
          found += (found.empty() ? "factor " : "; factor ") + std::to_string(f + 1) + wrong;
      }
      if (found.empty())
        continue;
      const std::string problem = need.who + ": " + need.because + ", but " + found + "." +
                                  (need.advice.empty() ? "" : " " + need.advice);
      std::vector<std::string> &list_of = need.only_warn ? warnings : problems;
      if (std::find(list_of.begin(), list_of.end(), problem) == list_of.end())
        list_of.push_back(problem);
    }
  }
  if (problems.empty())
  {
    for (const std::string &warning : warnings)
      ilike::warning(warning);
    return;
  }
  if (problems.size() == 1)
    ilike::stop(problems[0]);
  std::string all = "Some moves do not suit the model's factors:";
  for (const std::string &problem : problems)
    all += "\n- " + problem;
  ilike::stop(all);
}

}
