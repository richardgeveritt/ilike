#include <iterator>
#include "loggaussian_independent_proposal_kernel.h"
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
LogGaussianIndependentProposalKernel::LogGaussianIndependentProposalKernel()
:IndependentProposalKernel()
{
}

LogGaussianIndependentProposalKernel::~LogGaussianIndependentProposalKernel()
{
}

// find mean and cov adaptively
LogGaussianIndependentProposalKernel::LogGaussianIndependentProposalKernel(const std::vector<std::string> &variable_names_in)
:IndependentProposalKernel()
{
  for (auto i=variable_names_in.begin();
       i!=variable_names_in.end();
       ++i)
  {
    this->proposal_info[*i] = GaussianProposalInfo();
  }
}

// find cov adaptively
LogGaussianIndependentProposalKernel::LogGaussianIndependentProposalKernel(const std::vector<std::string> &variable_names_in,
                                                                           const std::vector<arma::colvec> &means_in)
:IndependentProposalKernel()
{
  for (size_t i=0;
       i<variable_names_in.size();
       ++i)
  {
    this->proposal_info[variable_names_in[i]] = GaussianProposalInfo(means_in[i]);
  }
}

// find mean adaptively
LogGaussianIndependentProposalKernel::LogGaussianIndependentProposalKernel(const std::vector<std::string> &variable_names_in,
                                                                           const std::vector<arma::mat> &covariances_in)
:IndependentProposalKernel()
{
  for (size_t i=0;
       i<variable_names_in.size();
       ++i)
  {
    this->proposal_info[variable_names_in[i]] = GaussianProposalInfo(covariances_in[i]);
  }
}

LogGaussianIndependentProposalKernel::LogGaussianIndependentProposalKernel(const std::string &variable_name_in,
                                                                           const double &mean_in,
                                                                           const double &sd_in)
:IndependentProposalKernel()
{
  this->proposal_info[variable_name_in] = GaussianProposalInfo(mean_in,sd_in);
}

LogGaussianIndependentProposalKernel::LogGaussianIndependentProposalKernel(const std::string &variable_name_in,
                                                                           const arma::colvec &mean_in,
                                                                           const arma::mat &sd_in)
:IndependentProposalKernel()
{
  this->proposal_info[variable_name_in] = GaussianProposalInfo(mean_in,sd_in);
}

LogGaussianIndependentProposalKernel::LogGaussianIndependentProposalKernel(const std::vector<std::string> &variable_names_in,
                                                                           const std::vector<arma::colvec> &means_in,
                                                                           const std::vector<arma::mat> &covariances_in)
:IndependentProposalKernel()
{
  for (size_t i=0;
       i<variable_names_in.size();
       ++i)
  {
    this->proposal_info[variable_names_in[i]] = GaussianProposalInfo(means_in[i],covariances_in[i]);
  }
}

LogGaussianIndependentProposalKernel::LogGaussianIndependentProposalKernel(const LogGaussianIndependentProposalKernel &another)
:IndependentProposalKernel(another)
{
  this->make_copy(another);
}

void LogGaussianIndependentProposalKernel::operator=(const LogGaussianIndependentProposalKernel &another)
{
  if(this == &another)
    return;
  
  IndependentProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* LogGaussianIndependentProposalKernel::duplicate() const
{
  return( new LogGaussianIndependentProposalKernel(*this));
}

ProposalKernel* LogGaussianIndependentProposalKernel::proposal_kernel_duplicate() const
{
  return( new LogGaussianIndependentProposalKernel(*this));
}

IndependentProposalKernel* LogGaussianIndependentProposalKernel::independent_proposal_kernel_duplicate() const
{
  return( new LogGaussianIndependentProposalKernel(*this));
}

void LogGaussianIndependentProposalKernel::make_copy(const LogGaussianIndependentProposalKernel &another)
{
  this->proposal_info = another.proposal_info;
}

void LogGaussianIndependentProposalKernel::set_mean(const std::string &variable,
                                                    const arma::colvec &mean_in)
{
  this->proposal_info[variable].set_mean(mean_in);
}

void LogGaussianIndependentProposalKernel::set_covariance(const std::string &variable,
                                                          const arma::mat &covariance_in)
{
  this->proposal_info[variable].set_covariance(covariance_in);
}

arma::mat LogGaussianIndependentProposalKernel::get_inverse_covariance(const std::string &variable)
{
  return this->proposal_info[variable].get_inv();
}

arma::mat LogGaussianIndependentProposalKernel::get_covariance(const std::string &variable)
{
  return this->proposal_info[variable].get_covariance();
}

arma::mat LogGaussianIndependentProposalKernel::get_covariance(const std::vector<std::string> &variables)
{
  size_t total_dimension = 0;
  std::vector<arma::mat> covariances;
  covariances.reserve(variables.size());
  for (auto i=variables.begin();
       i!=variables.end();
       ++i)
  {
    covariances.push_back(this->get_covariance(*i));
    total_dimension = total_dimension + covariances.back().n_rows;
  }
  
  arma::mat covariance(total_dimension,total_dimension);
  size_t current_dimension = 0;
  for (auto i=covariances.begin();
       i!=covariances.end();
       ++i)
  {
    covariance( arma::span(current_dimension,current_dimension+(*i).n_rows-1), arma::span(current_dimension,current_dimension+(*i).n_rows-1) ) = *i;
  }
  
  return covariance;
}

double LogGaussianIndependentProposalKernel::evaluate_independent_kernel(const Parameters &proposed_particle) const
{
  double output = 0.0;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    arma::colvec mean = i->second.get_mean();
    double scale = i->second.get_double_scale();
    double dim = double(mean.n_rows);
    arma::colvec x = proposed_particle.get_colvec(i->first);
    if (x.n_elem == mean.n_elem)
    {
      output = output + dmvlnorm_using_precomp(x,
                           mean,
                           (1.0/scale)*i->second.get_inv(),
                           dim*log(scale)+i->second.get_logdet());
    }
    else
    {
      // a scalar proposal on a block: each element independently (C205)
      if (mean.n_elem != 1)
        check_proposal_size(i->first, x.n_elem, mean.n_elem, "mean value(s)", false);
      for (arma::uword k = 0; k < x.n_elem; ++k)
        output = output + dmvlnorm_using_precomp(arma::colvec(1, arma::fill::value(x[k])),
                             mean,
                             (1.0/scale)*i->second.get_inv(),
                             dim*log(scale)+i->second.get_logdet());
    }
  }
  return output;
}

double LogGaussianIndependentProposalKernel::subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const
{
  // no difference since size of data set does not impact on proposal
  return this->evaluate_independent_kernel(proposed_particle);
}

Parameters LogGaussianIndependentProposalKernel::independent_simulate(RandomNumberGenerator &rng) const
{
  Parameters output;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    output[i->first] = rmvlnorm_using_lower_chol(rng,
                                           i->second.get_mean(),
                                           i->second.get_chol_lower(), sqrt(i->second.get_double_scale()));
  }
  return output;
}

Parameters LogGaussianIndependentProposalKernel::independent_simulate_like(RandomNumberGenerator &rng,
                                                    const Parameters &shapes) const
{
  Parameters output;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    const arma::colvec &mean = i->second.get_mean();
    arma::uword n = block_size(shapes, i->first, mean.n_elem);
    double sd = sqrt(i->second.get_double_scale());
    if (n == mean.n_elem)
    {
      output[i->first] = rmvlnorm_using_lower_chol(rng, mean, i->second.get_chol_lower(), sd);
    }
    else
    {
      // a scalar proposal on a block: each element independently (C205)
      if (mean.n_elem != 1)
        check_proposal_size(i->first, n, mean.n_elem, "mean value(s)", false);
      arma::colvec z = mean[0] + (sd*i->second.get_chol_lower()(0, 0))*arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(n, 1)));
      output[i->first] = arma::exp(z);
    }
  }
  return output;
}

Parameters LogGaussianIndependentProposalKernel::independent_simulate(RandomNumberGenerator &rng,
                                                                      const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng);
}

Parameters LogGaussianIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng) const
{
  // no difference since size of data set does not impact on proposal
  return this->independent_simulate(rng);
}

Parameters LogGaussianIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                                const Parameters &conditioned_on_parameters) const
{
  // no difference since size of data set does not impact on proposal
  return this->independent_simulate(rng);
}

Parameters LogGaussianIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                                const std::string &variable) const
{
  // no difference since size of data set does not impact on proposal
  auto found = this->proposal_info.find(variable);
  
  Parameters output;
  output[variable] = rmvlnorm_using_lower_chol(rng,
                                         found->second.get_mean(),
                                         found->second.get_chol_lower(), sqrt(found->second.get_double_scale()));
  return output;
}

Parameters LogGaussianIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                                const std::string &variable,
                                                                                const Parameters &conditioned_on_parameters) const
{
  // no difference since size of data set does not impact on proposal
  auto found = this->proposal_info.find(variable);
  
  Parameters output;
  output[variable] = rmvlnorm_using_lower_chol(rng,
                                         found->second.get_mean(),
                                         found->second.get_chol_lower(), sqrt(found->second.get_double_scale()));
  return output;
}

arma::mat LogGaussianIndependentProposalKernel::independent_gradient_of_log(const std::string &variable,
    const Parameters &proposed_particle)
{
  // -(1 + r_i)/x_i with r = P (log x - m), P the inverse covariance; one mean
  // for several elements: each independently, as evaluate_independent_kernel
  const arma::mat &value = proposed_particle[variable];
  arma::mat gradient(arma::size(value), arma::fill::zeros);
  auto found = this->proposal_info.find(variable);
  if (found == this->proposal_info.end())
    return gradient;
  const arma::colvec x = arma::vectorise(value);
  if (arma::any(x <= 0.0))
    return gradient.fill(arma::datum::nan); // (the density is 0)
  const GaussianProposalInfo &info = found->second;
  const arma::colvec mean = info.get_mean();
  const double scale = info.get_double_scale();
  arma::colvec r;
  if (x.n_elem == mean.n_elem)
    r = (1.0/scale)*(info.get_inv()*(arma::log(x) - mean));
  else
    r = (1.0/scale)*info.get_inv()(0, 0)*(arma::log(x) - mean(0));
  return arma::reshape(arma::mat(-(1.0 + r)/x), value.n_rows, value.n_cols);
}

arma::mat LogGaussianIndependentProposalKernel::subsample_independent_gradient_of_log(const std::string &variable,
    const Parameters &proposed_particle)
{
  return this->independent_gradient_of_log(variable, proposed_particle);
}

void LogGaussianIndependentProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  
}

GradientEstimatorOutput* LogGaussianIndependentProposalKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> LogGaussianIndependentProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void LogGaussianIndependentProposalKernel::set_index(Index* index_in)
{
}

void LogGaussianIndependentProposalKernel::set_index_if_null(Index* index_in)
{
}

bool LogGaussianIndependentProposalKernel::can_be_evaluated() const
{
  return true;
}

void LogGaussianIndependentProposalKernel::set_data(Data* data_in)
{
  
}
}
