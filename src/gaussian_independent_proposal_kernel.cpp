#include <iterator>
#include "normal_source.h"
#include "gaussian_independent_proposal_kernel.h"
#include "smc_adaptor.h"
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "mcmc_adaptor.h"
#include "gaussian_noise_proposal_kernel.h" // (TW3: stack_gaussian_blocks, sorted_keys)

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
GaussianIndependentProposalKernel::GaussianIndependentProposalKernel()
:IndependentProposalKernel()
{
}

GaussianIndependentProposalKernel::~GaussianIndependentProposalKernel()
{
}

// find mean and cov adaptively
GaussianIndependentProposalKernel::GaussianIndependentProposalKernel(const std::vector<std::string> &variable_names_in)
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
GaussianIndependentProposalKernel::GaussianIndependentProposalKernel(const std::vector<std::string> &variable_names_in,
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
GaussianIndependentProposalKernel::GaussianIndependentProposalKernel(const std::vector<std::string> &variable_names_in,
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

GaussianIndependentProposalKernel::GaussianIndependentProposalKernel(const std::string &variable_name_in,
                                                                     const double &mean_in,
                                                                     const double &sd_in)
:IndependentProposalKernel()
{
  this->proposal_info[variable_name_in] = GaussianProposalInfo(mean_in,sd_in);
}

GaussianIndependentProposalKernel::GaussianIndependentProposalKernel(const std::string &variable_name_in,
                                                                     const arma::colvec &mean_in,
                                                                     const arma::mat &covariance_in)
{
  this->proposal_info[variable_name_in] = GaussianProposalInfo(mean_in,covariance_in);
}

GaussianIndependentProposalKernel::GaussianIndependentProposalKernel(const std::vector<std::string> &variable_names_in,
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

GaussianIndependentProposalKernel::GaussianIndependentProposalKernel(const GaussianIndependentProposalKernel &another)
:IndependentProposalKernel(another)
{
  this->make_copy(another);
}

void GaussianIndependentProposalKernel::operator=(const GaussianIndependentProposalKernel &another)
{
  if(this == &another)
    return;
  
  IndependentProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* GaussianIndependentProposalKernel::duplicate() const
{
  return( new GaussianIndependentProposalKernel(*this));
}

ProposalKernel* GaussianIndependentProposalKernel::proposal_kernel_duplicate() const
{
  return( new GaussianIndependentProposalKernel(*this));
}

IndependentProposalKernel* GaussianIndependentProposalKernel::independent_proposal_kernel_duplicate() const
{
  return( new GaussianIndependentProposalKernel(*this));
}

void GaussianIndependentProposalKernel::make_copy(const GaussianIndependentProposalKernel &another)
{
  this->proposal_info = another.proposal_info;
}

void GaussianIndependentProposalKernel::set_mean(const std::string &variable,
                                                 const arma::colvec &mean_in)
{
  this->proposal_info[variable].set_mean(mean_in);
}

void GaussianIndependentProposalKernel::set_covariance(const std::string &variable,
                                                       const arma::mat &covariance_in)
{
  this->proposal_info[variable].set_covariance(covariance_in);
}

arma::mat GaussianIndependentProposalKernel::get_inverse_covariance(const std::string &variable) const
{
  auto found = this->proposal_info.find(variable);
  return found->second.get_inv();
}

arma::mat GaussianIndependentProposalKernel::get_covariance(const std::string &variable) const
{
  auto found = this->proposal_info.find(variable);
  return found->second.get_covariance();
}

arma::mat GaussianIndependentProposalKernel::get_covariance(const std::vector<std::string> &variables) const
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
    current_dimension = current_dimension + (*i).n_rows;
  }
  
  return covariance;
}

double GaussianIndependentProposalKernel::evaluate_independent_kernel(const Parameters &proposed_particle) const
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
      output = output + dmvnorm_using_precomp(x,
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
        output = output + dmvnorm_using_precomp(arma::colvec(1, arma::fill::value(x[k])),
                             mean,
                             (1.0/scale)*i->second.get_inv(),
                             dim*log(scale)+i->second.get_logdet());
    }
  }
  return output;
}

double GaussianIndependentProposalKernel::subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const
{
  // no difference since size of data set does not impact on proposal
  return this->evaluate_independent_kernel(proposed_particle);
}

Parameters GaussianIndependentProposalKernel::independent_simulate(RandomNumberGenerator &rng) const
{
  Parameters output;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    output[i->first] = source_rmvnorm_using_lower_chol(rng,
                                          i->second.get_mean(),
                                          i->second.get_chol_lower(), sqrt(i->second.get_double_scale()));
  }
  return output;
}

Parameters GaussianIndependentProposalKernel::independent_simulate_like(RandomNumberGenerator &rng,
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
      output[i->first] = source_rmvnorm_using_lower_chol(rng, mean, i->second.get_chol_lower(), sd);
    }
    else
    {
      // a scalar proposal on a block: each element independently (C205)
      if (mean.n_elem != 1)
        check_proposal_size(i->first, n, mean.n_elem, "mean value(s)", false);
      arma::colvec z = mean[0] + (sd*i->second.get_chol_lower()(0, 0))*arma::vectorise(source_rnorm(rng, std::pair<size_t, size_t>(n, 1)));
      output[i->first] = (z);
    }
  }
  return output;
}

Parameters GaussianIndependentProposalKernel::independent_simulate(RandomNumberGenerator &rng,
                                                                   const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng);
}

Parameters GaussianIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng) const
{
  // no difference since size of data set does not impact on proposal
  return this->independent_simulate(rng);
}

Parameters GaussianIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                             const Parameters &conditioned_on_parameters) const
{
  // no difference since size of data set does not impact on proposal
  return this->independent_simulate(rng);
}

Parameters GaussianIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                             const std::string &variable) const
{
  // no difference since size of data set does not impact on proposal
  auto found = this->proposal_info.find(variable);
  
  Parameters output;
  output[variable] = source_rmvnorm_using_lower_chol(rng,
                                        found->second.get_mean(),
                                        found->second.get_chol_lower(), sqrt(found->second.get_double_scale()));
  return output;
}

Parameters GaussianIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                             const std::string &variable,
                                                                             const Parameters &conditioned_on_parameters) const
{
  // no difference since size of data set does not impact on proposal
  auto found = this->proposal_info.find(variable);
  
  Parameters output;
  output[variable] = source_rmvnorm_using_lower_chol(rng,
                                        found->second.get_mean(),
                                        found->second.get_chol_lower(), sqrt(found->second.get_double_scale()));
  return output;
}

// (MIS-3 extras) the gradient of the log density in a variable: for its
// block, -(Sigma/scale)^(-1) (x - mean) (elementwise for a scalar proposal on
// a block, C205); zero for a variable the proposal does not draw. In the
// variable's own shape.
arma::mat GaussianIndependentProposalKernel::independent_gradient_of_log(const std::string &variable,
                                                                         const Parameters &proposed_particle)
{
  const arma::mat &value = proposed_particle[variable];
  arma::mat gradient(arma::size(value), arma::fill::zeros);
  auto found = this->proposal_info.find(variable);
  if (found == this->proposal_info.end())
    return gradient;
  const GaussianProposalInfo &info = found->second;
  const arma::colvec &mean = info.get_mean();
  const double scale = info.get_double_scale();
  arma::colvec x = arma::vectorise(value);
  arma::colvec g;
  if (x.n_elem == mean.n_elem)
    g = -(1.0/scale)*(info.get_inv()*(x - mean));
  else
  {
    g.set_size(x.n_elem);
    for (arma::uword k = 0; k < x.n_elem; ++k)
      g[k] = -(1.0/scale)*info.get_inv()(0, 0)*(x[k] - mean[0]);
  }
  gradient = arma::reshape(arma::mat(g), value.n_rows, value.n_cols);
  return gradient;
}

arma::mat GaussianIndependentProposalKernel::subsample_independent_gradient_of_log(const std::string &variable,
                                                                                   const Parameters &proposed_particle)
{
  return this->independent_gradient_of_log(variable, proposed_particle);
}

bool GaussianIndependentProposalKernel::independent_gradient_available(const std::string &variable) const
{
  return this->get_transform() == NULL;
}

void GaussianIndependentProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  
}

std::vector<std::string> GaussianIndependentProposalKernel::get_variables() const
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

GradientEstimatorOutput* GaussianIndependentProposalKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> GaussianIndependentProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void GaussianIndependentProposalKernel::set_index(Index* index_in)
{
}

void GaussianIndependentProposalKernel::set_index_if_null(Index* index_in)
{
}

bool GaussianIndependentProposalKernel::can_be_evaluated() const
{
  return true;
}

void GaussianIndependentProposalKernel::set_data(Data* data_in)
{
  
}

GaussianProposalInfo* GaussianIndependentProposalKernel::get_gaussian_proposal_info(const std::string &variable)
{
  auto found = this->proposal_info.find(variable);
  if (found==this->proposal_info.end())
    return NULL;
  return &found->second;
}

bool GaussianIndependentProposalKernel::proposal_uses_gaussian_mean() const
{
  return true;
}


// (TW2/TW3) the law it draws from, whatever the point: N(mean, scale C) for
// each variable, independently
bool GaussianIndependentProposalKernel::gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                                         arma::colvec &mean, arma::mat &covariance) const
{
  if (this->get_transform() != NULL)
    return false;
  std::vector<arma::colvec> means;
  std::vector<arma::mat> covariances;
  variables = sorted_keys(this->proposal_info);
  for (const std::string &v : variables)
  {
    const GaussianProposalInfo &info = this->proposal_info.at(v);
    means.push_back(info.get_mean());
    covariances.push_back(info.get_double_scale()*info.get_covariance());
  }
  stack_gaussian_blocks(means, covariances, mean, covariance);
  return true;
}
}
