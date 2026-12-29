#include "gaussian_noise_proposal_kernel.h" // (TW-S3: stack_gaussian_blocks, sorted_keys)
#include "hooks.h"
#include <iterator>
#include "gaussian_random_walk_proposal_kernel.h"
#include "coupled_draws.h" // (C1810) coupled_proposal_unmasked
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "distributions.h"

namespace ilike
{

// A step N(x, s Sigma) on a block of n elements (a variable or a stack). A
// 1 x 1 Sigma on a block of several elements applies to each element
// independently (norm_rw on a vector or a list, C205); otherwise Sigma must
// match the block. For a block whose size matches, the same random numbers
// and values as before.
static arma::colvec random_walk_step(RandomNumberGenerator &rng,
                                     const std::string &variable,
                                     const arma::colvec &x,
                                     const GaussianProposalInfo &info,
                                     const double* tuning = NULL)
{
  const arma::mat &lower = info.get_chol_lower();
  double sd = sqrt(info.get_double_scale());
  // a particle's own multiplier of the step (esjd in SMC, C211)
  if (tuning != NULL)
    sd = sd*tuning[0];
  if (lower.n_rows == x.n_elem)
    return rmvnorm_using_lower_chol(rng, x, lower, sd);
  if (lower.n_rows == 1)
    return x + (sd*lower(0, 0))*arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(x.n_elem, 1)));
  check_proposal_size(variable, x.n_elem, lower.n_rows, "covariance");
  return x;
}

static double random_walk_log_density(const std::string &variable,
                                      const arma::colvec &proposed,
                                      const arma::colvec &x,
                                      const GaussianProposalInfo &info)
{
  if (info.get_inv().n_rows == x.n_elem)
    return dmvnorm_scaled_precomp(proposed, x, info.get_inv(), info.get_double_scale(), info.get_logdet());
  if (info.get_inv().n_rows != 1)
    check_proposal_size(variable, x.n_elem, info.get_inv().n_rows, "covariance");
  double output = 0.0;
  for (arma::uword k = 0; k < x.n_elem; ++k)
    output = output + dmvnorm_scaled_precomp(arma::colvec(1, arma::fill::value(proposed[k])),
                                             arma::colvec(1, arma::fill::value(x[k])),
                                             info.get_inv(), info.get_double_scale(), info.get_logdet());
  return output;
}
GaussianRandomWalkProposalKernel::GaussianRandomWalkProposalKernel()
:SymmetricProposalKernel()
{
}

GaussianRandomWalkProposalKernel::~GaussianRandomWalkProposalKernel()
{
}

GaussianRandomWalkProposalKernel::GaussianRandomWalkProposalKernel(const std::vector<std::string> &variable_names_in)
:SymmetricProposalKernel()
{
  for (auto i=variable_names_in.begin();
       i!=variable_names_in.end();
       ++i)
  {
    this->proposal_info[*i] = GaussianProposalInfo();
  }
}

GaussianRandomWalkProposalKernel::GaussianRandomWalkProposalKernel(const std::vector<std::string> &variable_names_in,
                                                                   const std::vector<arma::mat> &covariances_in)
:SymmetricProposalKernel()
{
  for (size_t i=0;
       i<variable_names_in.size();
       ++i)
  {
    this->proposal_info[variable_names_in[i]] = GaussianProposalInfo(covariances_in[i]);
  }
}

GaussianRandomWalkProposalKernel::GaussianRandomWalkProposalKernel(const std::string &variable_name_in,
                                                                   const double &sd_in)
:SymmetricProposalKernel()
{
  this->proposal_info[variable_name_in] = GaussianProposalInfo(sd_in);
}

GaussianRandomWalkProposalKernel::GaussianRandomWalkProposalKernel(const std::string &variable_name_in,
                                                                   const arma::mat &covariance_in)
:SymmetricProposalKernel()
{
  this->proposal_info[variable_name_in] = GaussianProposalInfo(covariance_in);
}

GaussianRandomWalkProposalKernel::GaussianRandomWalkProposalKernel(const std::string &variable_name_in,
                                                                   const arma::mat &covariance_in,
                                                                   double scale_in)
:SymmetricProposalKernel()
{
  this->proposal_info[variable_name_in] = GaussianProposalInfo(covariance_in,
                                                               scale_in);
}

GaussianRandomWalkProposalKernel::GaussianRandomWalkProposalKernel(const GaussianRandomWalkProposalKernel &another)
:SymmetricProposalKernel(another)
{
  this->make_copy(another);
}

void GaussianRandomWalkProposalKernel::operator=(const GaussianRandomWalkProposalKernel &another)
{
  if(this == &another)
    return;
  
  SymmetricProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* GaussianRandomWalkProposalKernel::duplicate() const
{
  return( new GaussianRandomWalkProposalKernel(*this));
}

ProposalKernel* GaussianRandomWalkProposalKernel::proposal_kernel_duplicate() const
{
  return( new GaussianRandomWalkProposalKernel(*this));
}

SymmetricProposalKernel* GaussianRandomWalkProposalKernel::symmetric_proposal_kernel_duplicate() const
{
  return( new GaussianRandomWalkProposalKernel(*this));
}

void GaussianRandomWalkProposalKernel::make_copy(const GaussianRandomWalkProposalKernel &another)
{
  this->proposal_info = another.proposal_info;
}

bool GaussianRandomWalkProposalKernel::set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension)
{
  // (by exact class: the componentwise and principal-components subclasses
  // simulate otherwise)
  if ((typeid(*this) != typeid(GaussianRandomWalkProposalKernel)) || (this->proposal_info.find(variable) == this->proposal_info.end()))
    return false;
  this->enable_active_indicator(variable, indicator, dimension);
  return true;
}

// ((C1765, C1810) keep_inactive and mask_coupled: ProposalKernel's, C1766)

double GaussianRandomWalkProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                                  const Particle &old_particle) const
{
  return this->specific_evaluate_kernel_from_parameters(proposed_particle.get_transformed_parameters(this),
                                                        old_particle.get_transformed_parameters(this));
}

double GaussianRandomWalkProposalKernel::specific_evaluate_kernel_from_parameters(const Parameters &proposed_parameters,
                                                                                  const Parameters &old_parameters) const
{
  double output = 0.0;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    output = output + random_walk_log_density(i->first,
                                              proposed_parameters.get_colvec(i->first),
                                              old_parameters.get_colvec(i->first),
                                              i->second);
  }
  return output;
}

bool GaussianRandomWalkProposalKernel::gaussian_whitening(const Parameters &example,
                                                          std::vector<std::string> &variables,
                                                          std::vector<arma::mat> &whitening,
                                                          double &log_constant) const
{
  variables.clear();
  whitening.clear();
  log_constant = 0.0;
  if ((typeid(*this) != typeid(GaussianRandomWalkProposalKernel)) || (this->get_transform() != NULL) ||
      this->has_fresh_inactive() || this->has_active_indicator() || this->proposal_info.empty())
    return false;
  for (auto i = this->proposal_info.begin(); i != this->proposal_info.end(); ++i)
  {
    const GaussianProposalInfo &info = i->second;
    const arma::uword d = example.get_colvec(i->first).n_elem;
    const arma::mat &inv_chol = info.get_inv_chol();
    const double scale = info.get_double_scale();
    if ((d == 0) || (inv_chol.n_rows == 0))
      return false;
    arma::mat W;
    double constant;
    if (inv_chol.n_rows == d)
    {
      // Sigma = chol^T chol, so Sigma^{-1} = inv_chol inv_chol^T
      W = inv_chol.t()/std::sqrt(scale);
      constant = -(double(d)/2.0)*std::log(2.0*M_PI) - 0.5*(double(d)*std::log(scale) + info.get_logdet());
    }
    else if (inv_chol.n_rows == 1)
    {
      W = arma::eye(d, d)*(inv_chol(0, 0)/std::sqrt(scale));
      constant = double(d)*(-0.5*std::log(2.0*M_PI) - 0.5*(std::log(scale) + info.get_logdet()));
    }
    else
      return false; // a size mismatch: the per-pair evaluation reports it
    variables.push_back(i->first);
    whitening.push_back(W);
    log_constant = log_constant + constant;
  }
  return true;
}

double GaussianRandomWalkProposalKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                                            const Particle &old_particle) const
{
  // no difference since size of data set does not impact on proposal
  return this->specific_evaluate_kernel(proposed_particle, old_particle);
}

void GaussianRandomWalkProposalKernel::set_covariance(const std::string &variable,
                                                      const arma::mat &covariance_in)
{
  this->proposal_info[variable].set_covariance(covariance_in);
}

arma::mat GaussianRandomWalkProposalKernel::get_inverse_covariance(const std::string &variable)
{
  return this->proposal_info[variable].get_inv();
}

arma::mat GaussianRandomWalkProposalKernel::get_covariance(const std::string &variable)
{
  return this->proposal_info[variable].get_covariance();
}

// simulate, written into the target (same random numbers and values)
void GaussianRandomWalkProposalKernel::simulate_into(RandomNumberGenerator &rng,
                                                     const Particle &particle,
                                                     ProposalTarget &target) const
{
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    const Parameters &current = particle.get_transformed_parameters(this);
    const arma::colvec from = current.get_colvec(i->first);
    arma::colvec step = random_walk_step(rng, i->first, from, i->second, this->tuning_values(particle));
    this->keep_inactive(particle, i->first, step, from); // (C1765)
    target.write(i->first, step, current);
  }
}

Parameters GaussianRandomWalkProposalKernel::simulate(RandomNumberGenerator &rng,
                                                      const Particle &particle) const
{
  Parameters output;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    const Parameters &current = particle.get_transformed_parameters(this);
    const arma::colvec from = current.get_colvec(i->first);
    arma::colvec step = random_walk_step(rng, i->first, from, i->second, this->tuning_values(particle));
    this->keep_inactive(particle, i->first, step, from); // (C1765)
    output.set_stacked(i->first, step, current);
  }
  return output;
}

Parameters GaussianRandomWalkProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                                const Particle &particle) const
{
  // no difference since size of data set does not impact on proposal
  return this->simulate(rng, particle);
}

Parameters GaussianRandomWalkProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                                const std::string &variable,
                                                                const Particle &particle) const
{
  // no difference since size of data set does not impact on proposal
  auto found = this->proposal_info.find(variable);
  
  Parameters output;
  const Parameters &current = particle.get_transformed_parameters(this);
  output.set_stacked(variable, random_walk_step(rng, variable, current.get_colvec(variable), found->second, this->tuning_values(particle)), current);
  return output;
}

arma::mat GaussianRandomWalkProposalKernel::specific_gradient_of_log(const std::string &variable,
                                                                     const Particle &proposed_particle,
                                                                     const Particle &old_particle)
{
  ilike::stop("GaussianRandomWalkProposalKernel::specific_gradient_of_log - not written yet.");
}

arma::mat GaussianRandomWalkProposalKernel::specific_subsample_gradient_of_log(const std::string &variable,
                                                                               const Particle &proposed_particle,
                                                                               const Particle &old_particle)
{
  ilike::stop("GaussianRandomWalkProposalKernel::specific_gradient_of_log - not written yet.");
}

void GaussianRandomWalkProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  
}

std::vector<std::string> GaussianRandomWalkProposalKernel::get_variables() const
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

GradientEstimatorOutput* GaussianRandomWalkProposalKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> GaussianRandomWalkProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void GaussianRandomWalkProposalKernel::set_index(Index* index_in)
{
}

void GaussianRandomWalkProposalKernel::set_index_if_null(Index* index_in)
{
}

bool GaussianRandomWalkProposalKernel::can_be_evaluated() const
{
  return true;
}

void GaussianRandomWalkProposalKernel::set_data(Data* data_in)
{
  
}

GaussianProposalInfo* GaussianRandomWalkProposalKernel::get_gaussian_proposal_info(const std::string &variable)
{
  auto found = this->proposal_info.find(variable);
  if (found==this->proposal_info.end())
    return NULL;
  return &found->second;
}

// (C375) a random walk with a fixed scale reads only its own variable: the
// gradient in any other is zero
bool GaussianRandomWalkProposalKernel::has_parameter_gradient(const std::string &variable) const
{
  return (ProposalKernel::transform == NULL) && (this->proposal_info.find(variable) == this->proposal_info.end());
}

arma::mat GaussianRandomWalkProposalKernel::parameter_gradient_of_log(const std::string &variable,
                                        const Parameters &proposed_parameters,
                                        const Parameters &old_parameters) const
{
  const arma::mat &value = old_parameters[variable];
  return arma::mat(value.n_rows, value.n_cols, arma::fill::zeros);
}


// (TW-S3) N(x, s^2 C) for each variable (a particle's own multiplier of the
// step included), independently
bool GaussianRandomWalkProposalKernel::gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                                        arma::colvec &mean, arma::mat &covariance) const
{
  if (this->get_transform() != NULL)
    return false;
  return this->proposal_scale_gaussian_moments(from, variables, mean, covariance);
}

// (UM-19) on the kernel's own scale (the transformed one with a transform:
// the walk is Gaussian there, centred at the transformed point)
bool GaussianRandomWalkProposalKernel::proposal_scale_gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                                                       arma::colvec &mean, arma::mat &covariance) const
{
  const Parameters &at = from.get_transformed_parameters(this);
  std::vector<arma::colvec> means;
  std::vector<arma::mat> covariances;
  variables = sorted_keys(this->proposal_info);
  const double* tuning = this->tuning_values(from);
  for (const std::string &v : variables)
  {
    if (v.find(';') != std::string::npos)
      return false; // (a stacked block: not written)
    const GaussianProposalInfo &info = this->proposal_info.at(v);
    arma::colvec x = at.get_colvec(v);
    double sd = sqrt(info.get_double_scale());
    if (tuning != NULL)
      sd = sd*tuning[0];
    const arma::mat &lower = info.get_chol_lower();
    arma::mat L;
    if (lower.n_rows == x.n_elem)
      L = lower;
    else if (lower.n_rows == 1)
      L = lower(0, 0)*arma::eye(x.n_elem, x.n_elem);
    else
      return false;
    means.push_back(x);
    covariances.push_back(sd*sd*L*L.t());
  }
  stack_gaussian_blocks(means, covariances, mean, covariance);
  return true;
}
}
