#include <map>
#include "hooks.h"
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
    ilike::stop("zeroth_order/spsa: every factor of the move has an exact gradient of " + variable + ", so there is nothing to estimate: "
               "use the gradient (no gradient = ...), or give factors = all to estimate it from evaluations anyway.");
  estimated.reset(new VectorIndex(without));
  exact.reset(new VectorIndex(with));
}

arma::colvec zeroth_order_gradient(RandomNumberGenerator &rng, const SimultaneousPerturbation &perturbation,
                                   const Particle &particle, const Index* index, const Transform* transform,
                                   const std::string &variable, const arma::colvec &z, double c,
                                   const std::function<double(const arma::colvec&, const Index*)> &objective,
                                   const std::function<arma::colvec(const Index*)> &exact,
                                   arma::mat* per_direction, PerturbationPoints* points, const arma::mat* given,
                                   const Parameters* jacobian_at)
{
  CommonRandomNumbers common(particle, perturbation.common);
  std::unique_ptr<Index> estimated, known;
  if (perturbation.estimated_only)
    split_zeroth_order_factors(particle, index, transform, variable, estimated, known);
  if ((known != NULL) && (points != NULL))
    ilike::stop("newton: hessian = stein() estimates the Hessian of the differenced factors only, but some of the move's factors have an exact "
               "gradient: give the gradient factors = all (zeroth_order(..., factors = all)).");
  const Index* differenced = (estimated != NULL) ? estimated.get() : index;
  auto f = [&](const arma::colvec &point) { return objective(point, differenced); };
  arma::colvec gradient = perturbation_gradient(rng, perturbation, z, c, f, common, per_direction, points, given);
  if (known != NULL)
  {
    const arma::colvec part = exact(known.get());
    if (part.n_elem != gradient.n_elem)
      ilike::stop("zeroth_order: the exact gradient does not match the size of " + variable + ".");
    gradient = gradient + part;
    if (per_direction != NULL)
      per_direction->each_col() += part;
  }
  // (TE) a sampler's target on the transformed scale: + grad log|dx/dz|,
  // exact (so the estimate stays unbiased, and under an accept step still a
  // fixed function of z for fixed directions)
  if ((transform != NULL) && (jacobian_at != NULL))
  {
    const arma::colvec part = transform_jacobian_gradient(particle, transform, variable, *jacobian_at, "zeroth_order");
    if (part.n_elem != gradient.n_elem)
      ilike::stop("zeroth_order: the transform's gradient does not match the size of " + variable + ".");
    gradient = gradient + part;
    if (per_direction != NULL)
      per_direction->each_col() += part;
  }
  return gradient;
}

arma::colvec transform_jacobian_gradient(const Particle &particle, const Transform* transform, const std::string &variable,
                                         const Parameters &point, const std::string &kernel)
{
  std::string model_variable = variable;
  transform->model_variable_of(variable, model_variable);
  arma::mat zero = is_stacked_name(model_variable) ? arma::mat(arma::zeros(particle.parameters.get_colvec(model_variable).n_elem, 1))
                                                   : arma::mat(arma::zeros(arma::size(static_cast<const Parameters&>(particle.parameters)[model_variable])));
  if (!transform->gradient_to_transformed(variable, point, zero))
    ilike::stop(kernel + " with an estimated gradient (subsample = m, or gradient = zeroth_order(...) or spsa(...)) and a transform written by "
               "the user is not available: the built-in transforms are (log, logit, lower, upper, simplex, cov, corr).");
  return arma::vectorise(zero);
}

arma::colvec exact_gradient_on_scale(const Particle &particle, const Index* index, const Transform* transform,
                                     const std::string &variable, const Parameters &transformed)
{
  std::string model_variable = variable;
  if (transform != NULL)
    transform->model_variable_of(variable, model_variable);
  arma::mat g = particle.direct_get_gradient_of_log(model_variable, index);
  if (transform != NULL)
  {
    arma::mat zero = arma::zeros(arma::size(g));
    if (transform->gradient_to_transformed(variable, transformed, g))
    {
      // the elementwise transforms add the gradient of log|dx/dz|: the image of a zero gradient
      transform->gradient_to_transformed(variable, transformed, zero);
      g = g - zero;
    }
    else
      g = arma::reshape(arma::vectorise(g)*transform->inverse_jacobian(transformed), g.n_rows, g.n_cols);
  }
  return arma::vectorise(g);
}

void gradient_kernel_needs(std::vector<FactorNeed> &needs, const Index* index, const std::string &who, bool zeroth_order, bool exact_values)
{
  if (zeroth_order && !exact_values)
    return;
  FactorNeed need;
  need.who = who;
  if (index != NULL)
  {
    need.given_factors = true;
    need.factors = std::vector<size_t>(index->begin(), index->end());
  }
  if (zeroth_order)
  {
    need.kind = FactorNeed::Kind::no_random_value;
    need.because = "a zeroth-order gradient under an accept step needs exact factors (with fixed directions it is then a fixed "
                   "gradient-like field, so the move is exact)";
    need.advice = "Use it in unadjusted moves or optimisers.";
  }
  else
  {
    need.kind = FactorNeed::Kind::gradient;
    need.because = "the move uses the gradient of its factors";
    need.advice = "Use a move without gradients, such as metropolis(norm_rw(...)), or, if the move's variable is not read by "
                  "that factor, name the factors it needs (factors = [...]).";
  }
  needs.push_back(need);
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
