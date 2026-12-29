#include "gaussian_parameter_gradient.h"
#include "hooks.h"
#include <iterator>
#include "normal_source.h"
#include "linear_gaussian_noise_function_proposal_kernel.h"
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "distributions.h"

namespace ilike
{
LinearGaussianNoiseFunctionProposalKernel::LinearGaussianNoiseFunctionProposalKernel()
:GaussianNoiseProposalKernel()
{
}

LinearGaussianNoiseFunctionProposalKernel::~LinearGaussianNoiseFunctionProposalKernel()
{
}

LinearGaussianNoiseFunctionProposalKernel::LinearGaussianNoiseFunctionProposalKernel(const std::string &variable_name_in,
                                                                                     const std::string &conditioned_on_variable_name_in,
                                                                                     const GetMatrixPtr &A_in,
                                                                                     const GetMatrixPtr &covariance_in)
:GaussianNoiseProposalKernel()
{
  this->proposal_info[variable_name_in] = GaussianProposalFunctionsInfo();
  this->proposal_info[variable_name_in].set_covariance(covariance_in);
  this->proposal_info[variable_name_in].set_A(A_in);
  this->conditioned_on_variable_names.push_back(conditioned_on_variable_name_in);
}

LinearGaussianNoiseFunctionProposalKernel::LinearGaussianNoiseFunctionProposalKernel(const std::string &variable_name_in,
                                                                                     const std::vector<std::string> &conditioned_on_variable_names_in,
                                                                                     const GetMatrixPtr &A_in,
                                                                                     const GetMatrixPtr &covariance_in)
:GaussianNoiseProposalKernel()
{
  this->proposal_info[variable_name_in] = GaussianProposalFunctionsInfo();
  this->proposal_info[variable_name_in].set_covariance(covariance_in);
  this->proposal_info[variable_name_in].set_A(A_in);
  this->conditioned_on_variable_names = conditioned_on_variable_names_in;
}

LinearGaussianNoiseFunctionProposalKernel::LinearGaussianNoiseFunctionProposalKernel(const LinearGaussianNoiseFunctionProposalKernel &another)
:GaussianNoiseProposalKernel(another)
{
  this->make_copy(another);
}

void LinearGaussianNoiseFunctionProposalKernel::operator=(const LinearGaussianNoiseFunctionProposalKernel &another)
{
  if(this == &another)
    return;
  
  GaussianNoiseProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* LinearGaussianNoiseFunctionProposalKernel::duplicate() const
{
  return( new LinearGaussianNoiseFunctionProposalKernel(*this));
}

ProposalKernel* LinearGaussianNoiseFunctionProposalKernel::proposal_kernel_duplicate() const
{
  return( new LinearGaussianNoiseFunctionProposalKernel(*this));
}

GaussianNoiseProposalKernel* LinearGaussianNoiseFunctionProposalKernel::gaussian_noise_proposal_kernel_duplicate() const
{
  return( new LinearGaussianNoiseFunctionProposalKernel(*this));
}

void LinearGaussianNoiseFunctionProposalKernel::make_copy(const LinearGaussianNoiseFunctionProposalKernel &another)
{
  this->proposal_info = another.proposal_info;
  this->conditioned_on_variable_names = another.conditioned_on_variable_names;
}

double LinearGaussianNoiseFunctionProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                                           const Particle &old_particle) const
{
  return this->specific_evaluate_kernel_from_parameters(proposed_particle.get_transformed_parameters(this),
                                                        old_particle.get_transformed_parameters(this));
}

double LinearGaussianNoiseFunctionProposalKernel::specific_evaluate_kernel_from_parameters(const Parameters &proposed_parameters,
                                                                                           const Parameters &old_parameters) const
{
  double output = 0.0;

  const Parameters &current_parameters = old_parameters;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    arma::colvec mean = i->second.get_A(current_parameters)*current_parameters.get_colvec(this->conditioned_on_variable_names);
    output = output + dmvnorm_scaled_precomp(proposed_parameters.get_colvec(i->first),
                                             mean,
                                             i->second.get_inv(current_parameters),
                                             i->second.get_double_scale(),
                                             i->second.get_logdet(current_parameters));
  }
  return output;
}

double LinearGaussianNoiseFunctionProposalKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                                                     const Particle &old_particle) const
{
  // no difference since size of data set does not impact on proposal
  return this->specific_evaluate_kernel(proposed_particle, old_particle);
}

// (dev/plan.md, PMMH P2) simulate, written into the target: the same random
// numbers and values (an n x 1 matrix per variable, as simulate stores),
// without a new Parameters per particle and without copying the particle's
void LinearGaussianNoiseFunctionProposalKernel::simulate_into(RandomNumberGenerator &rng,
                                                              const Particle &particle,
                                                              ProposalTarget &target) const
{
  const Parameters &current_parameters = particle.get_transformed_parameters(this);
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    double scale = i->second.get_double_scale();
    target.matrix(i->first) = source_rmvnorm_using_chol(rng,
                                                 i->second.get_A(current_parameters)*current_parameters.get_colvec(this->conditioned_on_variable_names),
                                                 sqrt(scale)*i->second.get_chol(current_parameters));
  }
}

Parameters LinearGaussianNoiseFunctionProposalKernel::simulate(RandomNumberGenerator &rng,
                                                               const Particle &particle) const
{
  Parameters output;
  const Parameters &current_parameters = particle.get_transformed_parameters(this); // (a reference: P2)
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    double scale = i->second.get_double_scale();
    output[i->first] = source_rmvnorm_using_chol(rng,
                                          i->second.get_A(current_parameters)*current_parameters.get_colvec(this->conditioned_on_variable_names),
                                          sqrt(scale)*i->second.get_chol(current_parameters));
  }
  return output;
}

Parameters LinearGaussianNoiseFunctionProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                                         const Particle &particle) const
{
  // no difference since size of data set does not impact on proposal
  return this->simulate(rng, particle);
}

Parameters LinearGaussianNoiseFunctionProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                                         const std::string &variable,
                                                                         const Particle &particle) const
{
  // no difference since size of data set does not impact on proposal
  auto found = this->proposal_info.find(variable);
  
  Parameters output;
  const Parameters &current_parameters = particle.get_transformed_parameters(this); // (a reference: P2)
  output[variable] = source_rmvnorm_using_chol(rng,
                                        found->second.get_A(current_parameters)*current_parameters.get_colvec(this->conditioned_on_variable_names),
                                        sqrt(found->second.get_double_scale())*found->second.get_chol(current_parameters));
  return output;
}

arma::mat LinearGaussianNoiseFunctionProposalKernel::specific_gradient_of_log(const std::string &variable,
                                                                              const Particle &proposed_particle,
                                                                              const Particle &old_particle)
{
  ilike::stop("LinearGaussianNoiseFunctionProposalKernel::specific_gradient_of_log - not written yet.");
}

arma::mat LinearGaussianNoiseFunctionProposalKernel::specific_subsample_gradient_of_log(const std::string &variable,
                                                                                        const Particle &proposed_particle,
                                                                                        const Particle &old_particle)
{
  ilike::stop("LinearGaussianNoiseFunctionProposalKernel::specific_gradient_of_log - not written yet.");
}

void LinearGaussianNoiseFunctionProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  
}

std::vector<std::string> LinearGaussianNoiseFunctionProposalKernel::get_variables() const
{
  std::vector<std::string> variables;
  variables.reserve(this->proposal_info.size());
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    variables.push_back(i->first);
  }
  return variables;
}

GradientEstimatorOutput* LinearGaussianNoiseFunctionProposalKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> LinearGaussianNoiseFunctionProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void LinearGaussianNoiseFunctionProposalKernel::set_index(Index* index_in)
{
}

void LinearGaussianNoiseFunctionProposalKernel::set_index_if_null(Index* index_in)
{
}

// (C269, PMMH P1)
void LinearGaussianNoiseFunctionProposalKernel::set_covariance_constant()
{
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
    i->second.set_covariance_constant();
}

// (C269)
void LinearGaussianNoiseFunctionProposalKernel::set_vjps(MatrixVJPPtr A_vjp, MatrixVJPPtr covariance_vjp)
{
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
  {
    i->second.set_A_vjp(A_vjp);
    i->second.set_covariance_vjp(covariance_vjp);
  }
}

void LinearGaussianNoiseFunctionProposalKernel::set_numeric(bool A_numeric, bool covariance_numeric)
{
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
    i->second.set_numeric(A_numeric, covariance_numeric);
}

void LinearGaussianNoiseFunctionProposalKernel::set_declared_reads(const std::vector<std::string> &reads)
{
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
    i->second.set_declared_reads(reads);
}

void LinearGaussianNoiseFunctionProposalKernel::prepare_for_parameters(const Parameters &parameters)
{
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
    i->second.prepare(parameters);
}

// (C375) mean A(theta) z, covariance s Sigma(theta): the gradient in v is
// A' d/dm (v among the states A multiplies) + <d/dm z', dA/dv> +
// <d/dSigma, dSigma/dv>. A function's part is zero when its declared reads
// leave v out (or the covariance is a constant), else needs its
// vector-Jacobian product (a function written as a template, C375)
static bool function_part_known(const GaussianProposalFunctionsInfo &info, const std::string &variable, bool covariance)
{
  const std::vector<std::string> &reads = info.get_declared_reads();
  if (!reads.empty() && !among(reads, variable))
    return true;
  if (covariance)
    return info.is_covariance_constant() || info.is_covariance_numeric() || (info.get_covariance_vjp() != NULL);
  return info.is_A_numeric() || (info.get_A_vjp() != NULL);
}

bool LinearGaussianNoiseFunctionProposalKernel::has_parameter_gradient(const std::string &variable) const
{
  if ((ProposalKernel::transform != NULL) || (this->proposal_info.find(variable) != this->proposal_info.end()))
    return false;
  for (auto i = this->proposal_info.begin(); i != this->proposal_info.end(); ++i)
    if (!function_part_known(i->second, variable, false) || !function_part_known(i->second, variable, true))
      return false;
  return true;
}

arma::mat LinearGaussianNoiseFunctionProposalKernel::parameter_gradient_of_log(const std::string &variable,
                                                                               const Parameters &proposed_parameters,
                                                                               const Parameters &old_parameters) const
{
  const arma::mat &value = old_parameters[variable];
  arma::mat gradient(value.n_rows, value.n_cols, arma::fill::zeros);
  const arma::colvec z = old_parameters.get_colvec(this->conditioned_on_variable_names);
  for (auto i = this->proposal_info.begin(); i != this->proposal_info.end(); ++i)
  {
    const GaussianProposalFunctionsInfo &info = i->second;
    const arma::mat A = info.get_A(old_parameters);
    arma::colvec adjoint_mean;
    arma::mat adjoint_covariance;
    gaussian_log_density_adjoints(proposed_parameters.get_colvec(i->first), A*z, info.get_inv(old_parameters),
                                  info.get_double_scale(), adjoint_mean, adjoint_covariance);
    add_stacked_part(gradient, A.t()*adjoint_mean, this->conditioned_on_variable_names, variable, old_parameters);
    const std::vector<std::string> &reads = info.get_declared_reads();
    const bool unread = !reads.empty() && !among(reads, variable);
    if (!unread && (info.get_A_vjp() != NULL))
      gradient = gradient + info.get_A_vjp()(variable, adjoint_mean*z.t(), old_parameters);
    if (!unread && !info.is_covariance_constant() && (info.get_covariance_vjp() != NULL))
      gradient = gradient + info.get_covariance_vjp()(variable, adjoint_covariance, old_parameters);
  }
  return gradient;
}


// (TW2) x' ~ N(A(theta) x_conditioned, scale C(theta)) for each variable, independently
bool LinearGaussianNoiseFunctionProposalKernel::gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                                                 arma::colvec &mean, arma::mat &covariance) const
{
  if (this->get_transform() != NULL)
    return false;
  const Parameters &at = from.get_transformed_parameters(this);
  std::vector<arma::colvec> means;
  std::vector<arma::mat> covariances;
  variables = sorted_keys(this->proposal_info);
  for (const std::string &v : variables)
  {
    const GaussianProposalFunctionsInfo &info = this->proposal_info.at(v);
    means.push_back(info.get_A(at)*at.get_colvec(this->conditioned_on_variable_names));
    covariances.push_back(info.get_double_scale()*info.get_covariance(at));
  }
  stack_gaussian_blocks(means, covariances, mean, covariance);
  return true;
}

}
