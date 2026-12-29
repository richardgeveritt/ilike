#include <iterator>
#include "hooks.h"
#include "normal_source.h"
#include "nonlinear_gaussian_noise_function_proposal_kernel.h"
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "distributions.h"

namespace ilike
{
NonLinearGaussianNoiseFunctionProposalKernel::NonLinearGaussianNoiseFunctionProposalKernel()
:GaussianNoiseProposalKernel()
{
}

NonLinearGaussianNoiseFunctionProposalKernel::~NonLinearGaussianNoiseFunctionProposalKernel()
{
}

NonLinearGaussianNoiseFunctionProposalKernel::NonLinearGaussianNoiseFunctionProposalKernel(const std::string &variable_name_in,
                                                                                           std::shared_ptr<Transform> transform_in,
                                                                                           const GetMatrixPtr &covariance_in)
:GaussianNoiseProposalKernel()
{
  this->proposal_info[variable_name_in] = GaussianProposalFunctionsInfo();
  this->proposal_info[variable_name_in].set_covariance(covariance_in);
  this->transform = transform_in;
}

NonLinearGaussianNoiseFunctionProposalKernel::NonLinearGaussianNoiseFunctionProposalKernel(const NonLinearGaussianNoiseFunctionProposalKernel &another)
:GaussianNoiseProposalKernel(another)
{
  this->make_copy(another);
}

void NonLinearGaussianNoiseFunctionProposalKernel::operator=(const NonLinearGaussianNoiseFunctionProposalKernel &another)
{
  if(this == &another)
    return;
  
  GaussianNoiseProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* NonLinearGaussianNoiseFunctionProposalKernel::duplicate() const
{
  return( new NonLinearGaussianNoiseFunctionProposalKernel(*this));
}

ProposalKernel* NonLinearGaussianNoiseFunctionProposalKernel::proposal_kernel_duplicate() const
{
  return( new NonLinearGaussianNoiseFunctionProposalKernel(*this));
}

GaussianNoiseProposalKernel* NonLinearGaussianNoiseFunctionProposalKernel::gaussian_noise_proposal_kernel_duplicate() const
{
  return( new NonLinearGaussianNoiseFunctionProposalKernel(*this));
}

void NonLinearGaussianNoiseFunctionProposalKernel::make_copy(const NonLinearGaussianNoiseFunctionProposalKernel &another)
{
  this->proposal_info = another.proposal_info;
  this->transform = another.transform;
  this->function_vjp = another.function_vjp;
}

double NonLinearGaussianNoiseFunctionProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                                              const Particle &old_particle) const
{
  return this->specific_evaluate_kernel_from_parameters(proposed_particle.get_transformed_parameters(this),
                                                        old_particle.get_transformed_parameters(this));
}

double NonLinearGaussianNoiseFunctionProposalKernel::specific_evaluate_kernel_from_parameters(const Parameters &proposed_parameters,
                                                                                              const Parameters &old_parameters) const
{
  double output = 0.0;
  // (C376) the mean is the function's output; the covariance a function of
  // the parameters (as in the gradient below), not of the mean
  Parameters transformed = this->transform->transform(old_parameters);
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    output = output + dmvnorm_scaled_precomp(proposed_parameters.get_colvec(i->first),
                                             transformed.get_colvec(i->first),
                                             i->second.get_inv(old_parameters),
                                             i->second.get_double_scale(),
                                             i->second.get_logdet(old_parameters));
  }
  return output;
}

double NonLinearGaussianNoiseFunctionProposalKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                                                        const Particle &old_particle) const
{
  // no difference since size of data set does not impact on proposal
  return this->specific_evaluate_kernel(proposed_particle, old_particle);
}

// (dev/plan.md, PMMH P2) simulate, written into the target: the same random
// numbers and values, without a new Parameters for the output
void NonLinearGaussianNoiseFunctionProposalKernel::simulate_into(RandomNumberGenerator &rng,
                                                                 const Particle &particle,
                                                                 ProposalTarget &target) const
{
  const Parameters &given = particle.get_transformed_parameters(this);
  Parameters transformed = this->transform->transform(given);
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    double scale = i->second.get_double_scale();
    target.matrix(i->first) = source_rmvnorm_using_chol(rng,
                                                 transformed.get_colvec(i->first),
                                                 sqrt(scale)*i->second.get_chol(given));
  }
}

Parameters NonLinearGaussianNoiseFunctionProposalKernel::simulate(RandomNumberGenerator &rng,
                                                                  const Particle &particle) const
{
  Parameters output;
  
  const Parameters &given = particle.get_transformed_parameters(this);
  Parameters transformed = this->transform->transform(given);
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    double scale = i->second.get_double_scale();
    output[i->first] = source_rmvnorm_using_chol(rng,
                                          transformed.get_colvec(i->first),
                                          sqrt(scale)*i->second.get_chol(given));
  }
  return output;
}

Parameters NonLinearGaussianNoiseFunctionProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                                            const Particle &particle) const
{
  // no difference since size of data set does not impact on proposal
  return this->simulate(rng, particle);
}

Parameters NonLinearGaussianNoiseFunctionProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                                            const std::string &variable,
                                                                            const Particle &particle) const
{
  // no difference since size of data set does not impact on proposal
  auto found = this->proposal_info.find(variable);
  
  const Parameters &given = particle.get_transformed_parameters(this);
  Parameters transformed = this->transform->transform(given);
  
  Parameters output;
  output[variable] = source_rmvnorm_using_chol(rng,
                                        transformed.get_colvec(variable),
                                        sqrt(found->second.get_double_scale())*found->second.get_chol(given));
  return output;
}

arma::mat NonLinearGaussianNoiseFunctionProposalKernel::specific_gradient_of_log(const std::string &variable,
                                                                                 const Particle &proposed_particle,
                                                                                 const Particle &old_particle)
{
  ilike::stop("NonLinearGaussianNoiseFunctionProposalKernel::specific_gradient_of_log - not written yet.");
}

arma::mat NonLinearGaussianNoiseFunctionProposalKernel::specific_subsample_gradient_of_log(const std::string &variable,
                                                                                           const Particle &proposed_particle,
                                                                                           const Particle &old_particle)
{
  ilike::stop("NonLinearGaussianNoiseFunctionProposalKernel::specific_gradient_of_log - not written yet.");
}

void NonLinearGaussianNoiseFunctionProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  
}

std::vector<std::string> NonLinearGaussianNoiseFunctionProposalKernel::get_variables() const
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

GradientEstimatorOutput* NonLinearGaussianNoiseFunctionProposalKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> NonLinearGaussianNoiseFunctionProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void NonLinearGaussianNoiseFunctionProposalKernel::set_index(Index* index_in)
{
}

void NonLinearGaussianNoiseFunctionProposalKernel::set_index_if_null(Index* index_in)
{
}

// (C269, PMMH P1)
void NonLinearGaussianNoiseFunctionProposalKernel::set_covariance_constant()
{
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
    i->second.set_covariance_constant();
}

// (C269)
void NonLinearGaussianNoiseFunctionProposalKernel::set_covariance_vjp(MatrixVJPPtr covariance_vjp)
{
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
    i->second.set_covariance_vjp(covariance_vjp);
}

void NonLinearGaussianNoiseFunctionProposalKernel::set_covariance_numeric(bool covariance_numeric)
{
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
    i->second.set_numeric(false, covariance_numeric);
}

void NonLinearGaussianNoiseFunctionProposalKernel::set_declared_reads(const std::vector<std::string> &reads)
{
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
    i->second.set_declared_reads(reads);
}

void NonLinearGaussianNoiseFunctionProposalKernel::prepare_for_parameters(const Parameters &parameters)
{
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
    i->second.prepare(parameters);
}

// (C375) mean h(theta, z), covariance s Sigma(theta) (functions): the gradient
// in v is the mean function's vector-Jacobian product with d/dm plus the
// covariance's with d/dSigma (zero for a constant covariance or when the
// declared reads leave v out)
bool NonLinearGaussianNoiseFunctionProposalKernel::has_parameter_gradient(const std::string &variable) const
{
  if ((ProposalKernel::transform != NULL) || (this->proposal_info.find(variable) != this->proposal_info.end()) ||
      (this->function_vjp == NULL))
    return false;
  for (auto i = this->proposal_info.begin(); i != this->proposal_info.end(); ++i)
  {
    const std::vector<std::string> &reads = i->second.get_declared_reads();
    const bool unread = !reads.empty() && !among(reads, variable);
    if (!unread && !i->second.is_covariance_constant() && !i->second.is_covariance_numeric() && (i->second.get_covariance_vjp() == NULL))
      return false;
  }
  return true;
}

arma::mat NonLinearGaussianNoiseFunctionProposalKernel::parameter_gradient_of_log(const std::string &variable,
                                        const Parameters &proposed_parameters,
                                        const Parameters &old_parameters) const
{
  const arma::mat &value = old_parameters[variable];
  arma::mat gradient(value.n_rows, value.n_cols, arma::fill::zeros);
  Parameters mean = this->transform->transform(old_parameters);
  Parameters adjoints;
  for (auto i = this->proposal_info.begin(); i != this->proposal_info.end(); ++i)
  {
    const GaussianProposalFunctionsInfo &info = i->second;
    arma::colvec adjoint_mean;
    arma::mat adjoint_covariance;
    gaussian_log_density_adjoints(proposed_parameters.get_colvec(i->first), mean.get_colvec(i->first), info.get_inv(old_parameters),
                                  info.get_double_scale(), adjoint_mean, adjoint_covariance);
    const arma::mat &shape = static_cast<const Parameters&>(mean)[i->first];
    adjoints[i->first] = arma::reshape(adjoint_mean, shape.n_rows, shape.n_cols);
    const std::vector<std::string> &reads = info.get_declared_reads();
    const bool unread = !reads.empty() && !among(reads, variable);
    if (!unread && !info.is_covariance_constant() && (info.get_covariance_vjp() != NULL))
      gradient = gradient + info.get_covariance_vjp()(variable, adjoint_covariance, old_parameters);
  }
  return gradient + this->function_vjp(variable, adjoints, old_parameters);
}


// (TW2) x' ~ N(f(x), scale C(theta)) for each variable, independently
bool NonLinearGaussianNoiseFunctionProposalKernel::gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                                                    arma::colvec &mean, arma::mat &covariance) const
{
  if (this->get_transform() != NULL)
    return false;
  const Parameters &given = from.get_transformed_parameters(this);
  Parameters transformed = this->transform->transform(given);
  std::vector<arma::colvec> means;
  std::vector<arma::mat> covariances;
  variables = sorted_keys(this->proposal_info);
  for (const std::string &v : variables)
  {
    const GaussianProposalFunctionsInfo &info = this->proposal_info.at(v);
    means.push_back(transformed.get_colvec(v));
    covariances.push_back(info.get_double_scale()*info.get_covariance(given));
  }
  stack_gaussian_blocks(means, covariances, mean, covariance);
  return true;
}

}
