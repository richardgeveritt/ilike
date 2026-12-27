#include <iterator>
#include "gamma_independent_proposal_kernel.h"
#include "smc_adaptor.h"
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "mcmc_adaptor.h"

namespace ilike
{

// the number of elements of a block at a point, or `otherwise` if the point
// does not have it (C205)
static arma::uword block_size(const Parameters &shapes, const std::string &variable, arma::uword otherwise)
{
  if (is_stacked_name(variable) || (shapes.find_vector(variable) != NULL))
    return shapes.get_colvec(variable).n_elem;
  return otherwise;
}
GammaIndependentProposalKernel::GammaIndependentProposalKernel()
  :IndependentProposalKernel()
{
}

GammaIndependentProposalKernel::~GammaIndependentProposalKernel()
{
}

GammaIndependentProposalKernel::GammaIndependentProposalKernel(const std::string &variable_in,
                                                               const double &shape_in,
                                                               const double &rate_in)
:IndependentProposalKernel()
{
  this->variable = variable_in;
  this->shape = shape_in;
  this->rate = rate_in;
}

GammaIndependentProposalKernel::GammaIndependentProposalKernel(const GammaIndependentProposalKernel &another)
  :IndependentProposalKernel(another)
{
  this->make_copy(another);
}

void GammaIndependentProposalKernel::operator=(const GammaIndependentProposalKernel &another)
{
  if(this == &another)
    return;

  IndependentProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* GammaIndependentProposalKernel::duplicate() const
{
  return( new GammaIndependentProposalKernel(*this));
}

ProposalKernel* GammaIndependentProposalKernel::proposal_kernel_duplicate() const
{
  return( new GammaIndependentProposalKernel(*this));
}

IndependentProposalKernel* GammaIndependentProposalKernel::independent_proposal_kernel_duplicate() const
{
  return( new GammaIndependentProposalKernel(*this));
}

void GammaIndependentProposalKernel::make_copy(const GammaIndependentProposalKernel &another)
{
  this->variable = another.variable;
  this->shape = another.shape;
  this->rate = another.rate;
}

double GammaIndependentProposalKernel::evaluate_independent_kernel(const Parameters &proposed_particle) const
{
  // one value, or each element of a block independently (C205)
  arma::colvec x = proposed_particle.get_colvec(this->variable);
  double output = 0.0;
  for (arma::uword k = 0; k < x.n_elem; ++k)
    output = output + dgamma(x[k], this->shape, this->rate);
  return output;
}

double GammaIndependentProposalKernel::subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const
{
  // no difference since size of data set does not impact on proposal
  return this->evaluate_independent_kernel(proposed_particle);
}

Parameters GammaIndependentProposalKernel::independent_simulate(RandomNumberGenerator &rng) const
{
  Parameters output;
  output[this->variable] = rgamma(rng, this->shape, this->rate);
  return output;
}

Parameters GammaIndependentProposalKernel::independent_simulate_like(RandomNumberGenerator &rng,
                                                                     const Parameters &shapes) const
{
  arma::uword n = block_size(shapes, this->variable, 1);
  if (n == 1)
    return this->independent_simulate(rng);
  Parameters output;
  output[this->variable] = rgamma(rng, n, this->shape, this->rate);
  return output;
}

Parameters GammaIndependentProposalKernel::independent_simulate(RandomNumberGenerator &rng,
                                                                const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng);
}

Parameters GammaIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng) const
{
  // no difference since size of data set does not impact on proposal
  return this->independent_simulate(rng);
}

Parameters GammaIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                          const Parameters &conditioned_on_parameters) const
{
  // no difference since size of data set does not impact on proposal
  return this->independent_simulate(rng);
}

Parameters GammaIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                          const std::string &variable_in) const
{
  Parameters output;
  if (this->variable==variable_in)
    output[this->variable] = rgamma(rng, this->shape, this->rate);
  return output;
}

Parameters GammaIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                          const std::string &variable_in,
                                                                          const Parameters &conditioned_on_parameters) const
{
  Parameters output;
  if (this->variable==variable_in)
    output[this->variable] = rgamma(rng, this->shape, this->rate);
  return output;
}

arma::mat GammaIndependentProposalKernel::independent_gradient_of_log(const std::string &variable,
    const Parameters &proposed_particle)
{
  // (each element independently, as evaluate_independent_kernel)
  arma::mat gradient(arma::size(proposed_particle[variable]), arma::fill::zeros);
  if (variable != this->variable)
    return gradient;
  const arma::mat &x = proposed_particle[variable];
  for (arma::uword k = 0; k < x.n_elem; ++k)
    gradient(k) = (x(k) > 0.0) ? (this->shape - 1.0)/x(k) - this->rate : arma::datum::nan;
  return gradient;
}

arma::mat GammaIndependentProposalKernel::subsample_independent_gradient_of_log(const std::string &variable,
    const Parameters &proposed_particle)
{
  return this->independent_gradient_of_log(variable, proposed_particle);
}

void GammaIndependentProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  
}

GradientEstimatorOutput* GammaIndependentProposalKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> GammaIndependentProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void GammaIndependentProposalKernel::set_index(Index* index_in)
{
}

void GammaIndependentProposalKernel::set_index_if_null(Index* index_in)
{
}

bool GammaIndependentProposalKernel::can_be_evaluated() const
{
  return true;
}

void GammaIndependentProposalKernel::set_data(Data* data_in)
{
  
}
}
