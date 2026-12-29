#include <algorithm>
#include "hooks.h"
#include "stochastic_approximation.h"
#include "particle.h"
#include "factor_variables.h"
#include "vector_factors.h"
#include "likelihood_estimator.h"

namespace ilike
{

CommonRandomNumbers::CommonRandomNumbers(const Particle &particle, bool on)
{
  if (!on || (particle.factor_variables == NULL))
    return;
  const VectorFactors* factors = dynamic_cast<const VectorFactors*>(particle.factor_variables->get_factors());
  if (factors == NULL)
    return;
  for (size_t i = 0; i < factors->number_of_likelihood_estimators(); ++i)
  {
    const LikelihoodEstimator* estimator = factors->get_likelihood_estimator(i);
    if (estimator == NULL)
      continue;
    RandomNumberGenerator* generator = estimator->get_rng_pointer();
    size_t* counter = estimator->get_seed_pointer();
    if ((generator != NULL) && (std::find(this->generators.begin(), this->generators.end(), generator) == this->generators.end()))
      this->generators.push_back(generator);
    if ((counter != NULL) && (std::find(this->counters.begin(), this->counters.end(), counter) == this->counters.end()))
      this->counters.push_back(counter);
  }
}

void CommonRandomNumbers::save()
{
  this->saved_generators.clear();
  this->saved_counters.clear();
  for (RandomNumberGenerator* generator : this->generators)
    this->saved_generators.push_back(*generator);
  for (size_t* counter : this->counters)
    this->saved_counters.push_back(*counter);
}

void CommonRandomNumbers::restore() const
{
  for (size_t i = 0; i < this->saved_generators.size(); ++i)
    *this->generators[i] = this->saved_generators[i];
  for (size_t i = 0; i < this->saved_counters.size(); ++i)
    *this->counters[i] = this->saved_counters[i];
}

size_t perturbation_count(const SimultaneousPerturbation &perturbation, arma::uword n)
{
  return (perturbation.directions == SimultaneousPerturbation::Directions::coordinates) ? size_t(n) : perturbation.repeats;
}

// one direction: the r-th of the estimate
static arma::colvec perturbation_direction(RandomNumberGenerator &rng, SimultaneousPerturbation::Directions directions,
                                           arma::uword n, size_t r)
{
  switch (directions)
  {
    case SimultaneousPerturbation::Directions::gaussian:
    {
      arma::colvec u(n);
      for (arma::uword i = 0; i < n; ++i)
        u(i) = rnorm(rng);
      return u;
    }
    case SimultaneousPerturbation::Directions::sphere:
    {
      arma::colvec u(n);
      double length = 0.0;
      while (!(length > 0.0))
      {
        for (arma::uword i = 0; i < n; ++i)
          u(i) = rnorm(rng);
        length = arma::norm(u);
      }
      return u/length;
    }
    case SimultaneousPerturbation::Directions::coordinates:
    {
      arma::colvec u = arma::zeros(n);
      u(r) = 1.0;
      return u;
    }
    default:
      return rademacher(rng, n);
  }
}

arma::colvec perturbation_gradient(RandomNumberGenerator &rng, const SimultaneousPerturbation &perturbation,
                                   const arma::colvec &z, double c, const std::function<double(const arma::colvec&)> &objective,
                                   CommonRandomNumbers &common, arma::mat* per_direction, PerturbationPoints* points,
                                   const arma::mat* given)
{
  const arma::uword n = z.n_elem;
  if ((given != NULL) && (given->n_rows != n))
    ilike::stop("zeroth_order: the directions do not match the size of the variable.");
  const size_t count = (given != NULL) ? size_t(given->n_cols) : perturbation_count(perturbation, n);
  const bool spread = (perturbation.directions == SimultaneousPerturbation::Directions::sphere) ||
                      (perturbation.directions == SimultaneousPerturbation::Directions::coordinates);
  const bool forward = (perturbation.measurements == 2) && perturbation.forward;
  if (per_direction != NULL)
    per_direction->set_size(n, count);
  if (points != NULL)
  {
    points->directions.set_size(n, count);
    points->plus.set_size(count);
    points->minus.set_size(count);
    points->minus.fill(arma::datum::nan);
    points->centre = arma::datum::nan;
  }
  double centre = arma::datum::nan;
  const bool shared = forward || ((points != NULL) && points->centre_wanted && (perturbation.measurements == 2));
  if (shared)
  {
    common.save();
    centre = objective(z);
    if (points != NULL)
      points->centre = centre;
  }
  arma::colvec gradient = arma::zeros(n);
  for (size_t r = 0; r < count; ++r)
  {
    const arma::colvec u = (given != NULL) ? arma::colvec(given->col(r)) : perturbation_direction(rng, perturbation.directions, n, r);
    double plus, minus = arma::datum::nan, difference;
    if (perturbation.measurements == 1)
    {
      plus = objective(z + c*u);
      difference = plus/c;
    }
    else if (forward)
    {
      common.restore();
      plus = objective(z + c*u);
      difference = (plus - centre)/c;
    }
    else
    {
      if (shared)
        common.restore();
      else
        common.save();
      plus = objective(z + c*u);
      common.restore();
      minus = objective(z - c*u);
      difference = (plus - minus)/(2.0*c);
    }
    // (spsa's arithmetic for Rademacher and Gaussian directions: phi = 1)
    const arma::colvec one = spread ? arma::colvec((double(n)*difference)*u) : arma::colvec(difference*u);
    gradient = gradient + one;
    if (per_direction != NULL)
      per_direction->col(r) = one;
    if (points != NULL)
    {
      points->directions.col(r) = u;
      points->plus(r) = plus;
      points->minus(r) = minus;
    }
  }
  return gradient/double(count);
}

arma::mat draw_perturbation_directions(RandomNumberGenerator &rng, const SimultaneousPerturbation &perturbation, arma::uword n)
{
  const size_t count = perturbation_count(perturbation, n);
  arma::mat directions(n, count);
  for (size_t r = 0; r < count; ++r)
    directions.col(r) = perturbation_direction(rng, perturbation.directions, n, r);
  return directions;
}

arma::mat stein_hessian(const PerturbationPoints &points, double c)
{
  const arma::uword n = points.directions.n_rows, count = points.directions.n_cols;
  arma::mat hessian = arma::zeros(n, n);
  for (arma::uword r = 0; r < count; ++r)
  {
    const arma::colvec u = points.directions.col(r);
    const double second = (points.plus(r) + points.minus(r) - 2.0*points.centre)/(2.0*c*c);
    hessian = hessian + second*(u*u.t() - arma::eye(n, n));
  }
  return hessian/double(count);
}

}
