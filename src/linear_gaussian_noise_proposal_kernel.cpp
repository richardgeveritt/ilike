#include "gaussian_parameter_gradient.h"
#include "hooks.h"
#include <iterator>
#include "normal_source.h"
#include "linear_gaussian_noise_proposal_kernel.h"
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "distributions.h"

namespace ilike
{
LinearGaussianNoiseProposalKernel::LinearGaussianNoiseProposalKernel()
:GaussianNoiseProposalKernel()
{
}

LinearGaussianNoiseProposalKernel::~LinearGaussianNoiseProposalKernel()
{
}

LinearGaussianNoiseProposalKernel::LinearGaussianNoiseProposalKernel(const std::vector<std::string> &variable_names_in,
                                                                     const std::vector<std::string> &conditioned_on_variable_names_in,
                                                                     const std::vector<arma::mat> &As_in)
:GaussianNoiseProposalKernel()
{
  for (size_t i=0;
       i<variable_names_in.size();
       ++i)
  {
    this->proposal_info[variable_names_in[i]] = GaussianProposalInfo();
    this->proposal_info[variable_names_in[i]].set_A(As_in[i]);
  }
  this->conditioned_on_variable_names = conditioned_on_variable_names_in;
}

LinearGaussianNoiseProposalKernel::LinearGaussianNoiseProposalKernel(const std::vector<std::string> &variable_names_in,
                                                                     const std::vector<std::string> &conditioned_on_variable_names_in,
                                                                     const std::vector<arma::mat> &As_in,
                                                                     const std::vector<arma::mat> &covariances_in)
:GaussianNoiseProposalKernel()
{
  for (size_t i=0;
       i<variable_names_in.size();
       ++i)
  {
    this->proposal_info[variable_names_in[i]] = GaussianProposalInfo(covariances_in[i]);
    this->proposal_info[variable_names_in[i]].set_A(As_in[i]);
  }
  this->conditioned_on_variable_names = conditioned_on_variable_names_in;
}

LinearGaussianNoiseProposalKernel::LinearGaussianNoiseProposalKernel(const std::string &variable_name_in,
                                                                     const std::vector<std::string> &conditioned_on_variable_names_in,
                                                                     const double &sd_in)
:GaussianNoiseProposalKernel()
{
  this->proposal_info[variable_name_in] = GaussianProposalInfo(sd_in);
  this->conditioned_on_variable_names = conditioned_on_variable_names_in;
}

LinearGaussianNoiseProposalKernel::LinearGaussianNoiseProposalKernel(const std::string &variable_name_in,
                                                                     const std::string &conditioned_on_variable_name_in,
                                                                     const arma::mat &A_in,
                                                                     const arma::mat &covariance_in)
:GaussianNoiseProposalKernel()
{
  this->proposal_info[variable_name_in] = GaussianProposalInfo(covariance_in);
  this->proposal_info[variable_name_in].set_A(A_in);
  this->conditioned_on_variable_names.push_back(conditioned_on_variable_name_in);
}

LinearGaussianNoiseProposalKernel::LinearGaussianNoiseProposalKernel(const std::string &variable_name_in,
                                                                     const std::vector<std::string> &conditioned_on_variable_names_in,
                                                                     const arma::mat &A_in,
                                                                     const arma::mat &covariance_in)
:GaussianNoiseProposalKernel()
{
  this->proposal_info[variable_name_in] = GaussianProposalInfo(covariance_in);
  this->proposal_info[variable_name_in].set_A(A_in);
  this->conditioned_on_variable_names = conditioned_on_variable_names_in;
}

LinearGaussianNoiseProposalKernel::LinearGaussianNoiseProposalKernel(const LinearGaussianNoiseProposalKernel &another)
:GaussianNoiseProposalKernel(another)
{
  this->make_copy(another);
}

void LinearGaussianNoiseProposalKernel::operator=(const LinearGaussianNoiseProposalKernel &another)
{
  if(this == &another)
    return;
  
  GaussianNoiseProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* LinearGaussianNoiseProposalKernel::duplicate() const
{
  return( new LinearGaussianNoiseProposalKernel(*this));
}

ProposalKernel* LinearGaussianNoiseProposalKernel::proposal_kernel_duplicate() const
{
  return( new LinearGaussianNoiseProposalKernel(*this));
}

GaussianNoiseProposalKernel* LinearGaussianNoiseProposalKernel::gaussian_noise_proposal_kernel_duplicate() const
{
  return( new LinearGaussianNoiseProposalKernel(*this));
}

void LinearGaussianNoiseProposalKernel::make_copy(const LinearGaussianNoiseProposalKernel &another)
{
  this->proposal_info = another.proposal_info;
  this->conditioned_on_variable_names = another.conditioned_on_variable_names;
}

double LinearGaussianNoiseProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                                   const Particle &old_particle) const
{
  return this->specific_evaluate_kernel_from_parameters(proposed_particle.get_transformed_parameters(this),
                                                        old_particle.get_transformed_parameters(this));
}

double LinearGaussianNoiseProposalKernel::specific_evaluate_kernel_from_parameters(const Parameters &proposed_parameters,
                                                                                   const Parameters &old_parameters) const
{
  double output = 0.0;

  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    arma::colvec mean = i->second.get_A()*old_parameters.get_colvec(conditioned_on_variable_names);
    output = output + dmvnorm_scaled_precomp(proposed_parameters.get_colvec(i->first),
                                             mean,
                                             i->second.get_inv(),
                                             i->second.get_double_scale(),
                                             i->second.get_logdet());
  }
  return output;
}

double LinearGaussianNoiseProposalKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                                             const Particle &old_particle) const
{
  // no difference since size of data set does not impact on proposal
  return this->specific_evaluate_kernel(proposed_particle, old_particle);
}

void LinearGaussianNoiseProposalKernel::set_covariance(const std::string &variable,
                                                       const arma::mat &covariance_in)
{
  this->proposal_info[variable].set_covariance(covariance_in);
}

arma::mat LinearGaussianNoiseProposalKernel::get_inverse_covariance(const std::string &variable)
{
  return this->proposal_info[variable].get_inv();
}

arma::mat LinearGaussianNoiseProposalKernel::get_covariance(const std::string &variable)
{
  return this->proposal_info[variable].get_covariance();
}

// simulate, written into the target (same random numbers and values)
void LinearGaussianNoiseProposalKernel::simulate_into(RandomNumberGenerator &rng,
                                                      const Particle &particle,
                                                      ProposalTarget &target) const
{
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    double scale = i->second.get_double_scale();
    target.matrix(i->first) = source_rmvnorm_using_lower_chol(rng,
                                                       i->second.get_A()*particle.get_transformed_parameters(this).get_colvec(this->conditioned_on_variable_names),
                                                       i->second.get_chol_lower(), sqrt(scale));
  }
}

Parameters LinearGaussianNoiseProposalKernel::simulate(RandomNumberGenerator &rng,
                                                       const Particle &particle) const
{
  Parameters output;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    double scale = i->second.get_double_scale();
    output[i->first] = source_rmvnorm_using_lower_chol(rng,
                                          i->second.get_A()*particle.get_transformed_parameters(this).get_colvec(this->conditioned_on_variable_names),
                                          i->second.get_chol_lower(), sqrt(scale));
  }
  return output;
}

Parameters LinearGaussianNoiseProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                                 const Particle &particle) const
{
  // no difference since size of data set does not impact on proposal
  return this->simulate(rng, particle);
}

Parameters LinearGaussianNoiseProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                                 const std::string &variable,
                                                                 const Particle &particle) const
{
  // no difference since size of data set does not impact on proposal
  auto found = this->proposal_info.find(variable);
  
  Parameters output;
  output[variable] = source_rmvnorm_using_lower_chol(rng,
                                        found->second.get_A()*particle.get_transformed_parameters(this).get_colvec(this->conditioned_on_variable_names),
                                        found->second.get_chol_lower(), sqrt(found->second.get_double_scale()));
  return output;
}

arma::mat LinearGaussianNoiseProposalKernel::specific_gradient_of_log(const std::string &variable,
                                                                      const Particle &proposed_particle,
                                                                      const Particle &old_particle)
{
  ilike::stop("LinearGaussianNoiseProposalKernel::specific_gradient_of_log - not written yet.");
}

arma::mat LinearGaussianNoiseProposalKernel::specific_subsample_gradient_of_log(const std::string &variable,
                                                                                const Particle &proposed_particle,
                                                                                const Particle &old_particle)
{
  ilike::stop("LinearGaussianNoiseProposalKernel::specific_gradient_of_log - not written yet.");
}

void LinearGaussianNoiseProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  
}

std::vector<std::string> LinearGaussianNoiseProposalKernel::get_variables() const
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

GradientEstimatorOutput* LinearGaussianNoiseProposalKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> LinearGaussianNoiseProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void LinearGaussianNoiseProposalKernel::set_index(Index* index_in)
{
}

void LinearGaussianNoiseProposalKernel::set_index_if_null(Index* index_in)
{
}

// (dev/plan.md 3.21) a Gaussian density is largest at its mean, whatever the
// mean (here a function of the state): the density at the mean, for each
// variable, with the covariances fixed
double LinearGaussianNoiseProposalKernel::log_density_maximum(const Parameters &parameters) const
{
  double output = 0.0;
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
  {
    arma::colvec at_mean(i->second.get_inv().n_rows, arma::fill::zeros);
    output = output + dmvnorm_scaled_precomp(at_mean, at_mean, i->second.get_inv(),
                                             i->second.get_double_scale(), i->second.get_logdet());
  }
  return output;
}

// (C375) A and Sigma are numbers: the density reads the conditioned side only
// through the state A multiplies, d/dz = A' Sigma^{-1} (x - A z)/s; any other
// variable is not read (gradient zero)
bool LinearGaussianNoiseProposalKernel::has_parameter_gradient(const std::string &variable) const
{
  return (ProposalKernel::transform == NULL) && (this->proposal_info.find(variable) == this->proposal_info.end());
}

arma::mat LinearGaussianNoiseProposalKernel::parameter_gradient_of_log(const std::string &variable,
                                                                       const Parameters &proposed_parameters,
                                                                       const Parameters &old_parameters) const
{
  const arma::mat &value = old_parameters[variable];
  arma::mat gradient(value.n_rows, value.n_cols, arma::fill::zeros);
  if (!among(this->conditioned_on_variable_names, variable))
    return gradient;
  const arma::colvec z = old_parameters.get_colvec(this->conditioned_on_variable_names);
  for (auto i = this->proposal_info.begin(); i != this->proposal_info.end(); ++i)
  {
    arma::colvec adjoint_mean;
    arma::mat adjoint_covariance;
    gaussian_log_density_adjoints(proposed_parameters.get_colvec(i->first), i->second.get_A()*z, i->second.get_inv(),
                                  i->second.get_double_scale(), adjoint_mean, adjoint_covariance);
    add_stacked_part(gradient, i->second.get_A().t()*adjoint_mean, this->conditioned_on_variable_names, variable, old_parameters);
  }
  return gradient;
}


// (TW2) x' ~ N(A x_conditioned, scale C) for each variable, independently
bool LinearGaussianNoiseProposalKernel::gaussian_moments(const Particle &from, std::vector<std::string> &variables,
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
    const GaussianProposalInfo &info = this->proposal_info.at(v);
    means.push_back(info.get_A()*at.get_colvec(this->conditioned_on_variable_names));
    covariances.push_back(info.get_double_scale()*info.get_covariance());
  }
  stack_gaussian_blocks(means, covariances, mean, covariance);
  return true;
}

}
