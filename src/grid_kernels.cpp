#include "grid_kernels.h"
#include "hooks.h"
#include "proposal_target.h"
#include "distributions.h"

namespace ilike
{

long grid_position(const arma::colvec &values, double x)
{
  for (arma::uword k = 0; k < values.n_elem; ++k)
    if (std::abs(values[k] - x) <= 1e-10*std::max(1.0, std::abs(x)))
      return long(k);
  return -1;
}

GridDistributionFactor::GridDistributionFactor(const std::string &variable_in, const arma::colvec &values_in,
                                               const arma::colvec &log_weights_in)
  : GammaDistributionFactor(variable_in, 1.0, 1.0), values(values_in), log_weights(log_weights_in)
{
  if (this->values.n_elem != this->log_weights.n_elem)
    ilike::stop("grid: the values and their log weights differ in number.");
  // divided by the sum of the weights, as the simulator does
  if (this->log_weights.n_elem > 0)
  {
    const double largest = this->log_weights.max();
    this->log_weights = this->log_weights - largest - std::log(arma::accu(arma::exp(this->log_weights - largest)));
  }
}

GridDistributionFactor::GridDistributionFactor(const GridDistributionFactor &another)
  : GammaDistributionFactor(another), values(another.values), log_weights(another.log_weights)
{
}

double GridDistributionFactor::distribution_evaluate(const Parameters &input) const
{
  const long k = grid_position(this->values, input[this->variable][0]);
  return (k < 0) ? -arma::datum::inf : this->log_weights[k];
}

arma::mat GridDistributionFactor::distribution_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  ilike::stop("grid: a variable on a grid has no gradient.");
}

GridIndependentProposalKernel::GridIndependentProposalKernel(const std::string &variable_in, const arma::colvec &values_in,
                                                             const arma::colvec &log_weights_in)
  : GammaIndependentProposalKernel(variable_in, 1.0, 1.0), grid_variable(variable_in), values(values_in)
{
  if (values_in.n_elem != log_weights_in.n_elem)
    ilike::stop("grid: the values and their log weights differ in number.");
  this->probabilities = arma::exp(log_weights_in - log_weights_in.max());
  this->probabilities = this->probabilities/arma::accu(this->probabilities);
}

GridIndependentProposalKernel::GridIndependentProposalKernel(const GridIndependentProposalKernel &another)
  : GammaIndependentProposalKernel(another), grid_variable(another.grid_variable), values(another.values),
    probabilities(another.probabilities)
{
}

double GridIndependentProposalKernel::evaluate_independent_kernel(const Parameters &proposed_particle) const
{
  const long k = grid_position(this->values, proposed_particle[this->grid_variable][0]);
  return (k < 0) ? -arma::datum::inf : std::log(this->probabilities[k]);
}

Parameters GridIndependentProposalKernel::independent_simulate(RandomNumberGenerator &rng) const
{
  const double u = runif(rng);
  double total = 0.0;
  arma::uword k = 0;
  for (; k + 1 < this->probabilities.n_elem; ++k)
  {
    total += this->probabilities[k];
    if (u < total)
      break;
  }
  Parameters output;
  output[this->grid_variable] = this->values[k];
  return output;
}

Parameters GridIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng, const std::string &variable_in) const
{
  if (variable_in == this->grid_variable)
    return this->independent_simulate(rng);
  return Parameters();
}

GridRandomWalkProposalKernel::GridRandomWalkProposalKernel(const std::string &variable_in, const arma::colvec &values_in)
  : UniformRandomWalkProposalKernel(variable_in, 0.0), grid_variable(variable_in), values(arma::sort(values_in))
{
  if (this->values.n_elem < 2)
    ilike::stop("grid_rw: the grid has at least two values.");
}

GridRandomWalkProposalKernel::GridRandomWalkProposalKernel(const GridRandomWalkProposalKernel &another)
  : UniformRandomWalkProposalKernel(another), grid_variable(another.grid_variable), values(another.values)
{
}

double GridRandomWalkProposalKernel::step(RandomNumberGenerator &rng, double x) const
{
  const long k = grid_position(this->values, x);
  if (k < 0)
    ilike::stop("grid_rw: " + this->grid_variable + " is not on its grid.");
  const long next = k + ((runif(rng) < 0.5) ? -1 : 1);
  if ((next < 0) || (next >= long(this->values.n_elem)))
    return this->values[k];
  return this->values[next];
}

double GridRandomWalkProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle, const Particle &old_particle) const
{
  const long from = grid_position(this->values, old_particle.parameters[this->grid_variable][0]);
  const long to = grid_position(this->values, proposed_particle.parameters[this->grid_variable][0]);
  if ((from < 0) || (to < 0))
    return -arma::datum::inf;
  const long n = long(this->values.n_elem);
  if (std::abs(to - from) == 1)
    return std::log(0.5);
  if ((to == from) && ((from == 0) || (from == n - 1)))
    return std::log(0.5);
  return -arma::datum::inf;
}

Parameters GridRandomWalkProposalKernel::simulate(RandomNumberGenerator &rng, const Particle &particle) const
{
  Parameters output;
  output[this->grid_variable] = this->step(rng, particle.parameters[this->grid_variable][0]);
  return output;
}

void GridRandomWalkProposalKernel::simulate_into(RandomNumberGenerator &rng, const Particle &particle, ProposalTarget &target) const
{
  target.write(this->grid_variable, arma::colvec(1, arma::fill::value(this->step(rng, particle.parameters[this->grid_variable][0]))),
               particle.parameters);
}

}
