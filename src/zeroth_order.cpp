#include <map>
#include <utility>
#include "zeroth_order.h"
#include "particle.h"
#include "factor_variables.h"
#include "vector_factors.h"
#include "vector_index.h"
#include "likelihood_estimator.h"
#include "transform.h"

namespace ilike
{

void split_zeroth_order_factors(const Particle &particle, const Index* index, const Transform* transform,
                                const std::string &variable, std::unique_ptr<Index> &estimated, std::unique_ptr<Index> &exact)
{
  estimated.reset();
  exact.reset();
  if ((index == NULL) || (particle.factor_variables == NULL))
    return;
  const VectorFactors* factors = dynamic_cast<const VectorFactors*>(particle.factor_variables->get_factors());
  if (factors == NULL)
    return;
  std::vector<std::string> names = split_stacked_name(variable);
  if (transform != NULL)
    for (std::string &name : names)
      transform->model_variable_of(name, name);
  std::vector<size_t> without, with;
  for (auto i = index->begin(); i != index->end(); ++i)
  {
    const LikelihoodEstimator* estimator = factors->get_likelihood_estimator(*i);
    bool available = (estimator != NULL);
    for (const std::string &name : names)
      available = available && estimator->gradient_available(name);
    (available ? with : without).push_back(*i);
  }
  if (with.empty())
    return;
  if (without.empty())
    Rcpp::stop("zeroth_order/spsa: every factor of the move has an exact gradient of " + variable + ", so there is nothing to estimate: "
               "use the gradient (no gradient = ...), or give factors = all to estimate it from evaluations anyway.");
  estimated.reset(new VectorIndex(without));
  exact.reset(new VectorIndex(with));
}

arma::colvec zeroth_order_gradient(RandomNumberGenerator &rng, const SimultaneousPerturbation &perturbation,
                                   const Particle &particle, const Index* index, const Transform* transform,
                                   const std::string &variable, const arma::colvec &z, double c,
                                   const std::function<double(const arma::colvec&, const Index*)> &objective,
                                   const std::function<arma::colvec(const Index*)> &exact,
                                   arma::mat* per_direction, PerturbationPoints* points, const arma::mat* given)
{
  CommonRandomNumbers common(particle, perturbation.common);
  std::unique_ptr<Index> estimated, known;
  if (perturbation.estimated_only)
    split_zeroth_order_factors(particle, index, transform, variable, estimated, known);
  if ((known != NULL) && (points != NULL))
    Rcpp::stop("newton: hessian = stein() estimates the Hessian of the differenced factors only, but some of the move's factors have an exact "
               "gradient: give the gradient factors = all (zeroth_order(..., factors = all)).");
  const Index* differenced = (estimated != NULL) ? estimated.get() : index;
  auto f = [&](const arma::colvec &point) { return objective(point, differenced); };
  arma::colvec gradient = perturbation_gradient(rng, perturbation, z, c, f, common, per_direction, points, given);
  if (known != NULL)
  {
    const arma::colvec part = exact(known.get());
    if (part.n_elem != gradient.n_elem)
      Rcpp::stop("zeroth_order: the exact gradient does not match the size of " + variable + ".");
    gradient = gradient + part;
    if (per_direction != NULL)
      per_direction->each_col() += part;
  }
  return gradient;
}

void refuse_estimated_factors(const Particle &particle, const Index* index, const std::string &kernel)
{
  if ((index == NULL) || (particle.factor_variables == NULL))
    return;
  const VectorFactors* factors = dynamic_cast<const VectorFactors*>(particle.factor_variables->get_factors());
  if (factors == NULL)
    return;
  for (auto i = index->begin(); i != index->end(); ++i)
  {
    const LikelihoodEstimator* estimator = factors->get_likelihood_estimator(*i);
    if ((estimator != NULL) && estimator->value_is_estimated())
      Rcpp::stop(kernel + ": a zeroth-order gradient under an accept step needs exact factors (with fixed directions it is then a fixed "
                 "gradient-like field, so the move is exact), but a factor of the move is an estimate (a particle filter, ABC, ...): "
                 "use it in unadjusted moves or optimisers.");
  }
}

namespace
{
  typedef std::map<std::pair<const void*, std::string>, ZerothOrderDirections> DirectionsMap;
  DirectionsMap& directions_map()
  {
    thread_local DirectionsMap map;
    return map;
  }
}

ZerothOrderDirections& zeroth_order_directions(const void* kernel, const std::string &variable)
{
  return directions_map()[std::make_pair(kernel, variable)];
}

bool has_zeroth_order_directions(const void* kernel, const std::string &variable)
{
  const DirectionsMap &map = directions_map();
  return map.find(std::make_pair(kernel, variable)) != map.end();
}

}
