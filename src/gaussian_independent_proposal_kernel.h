#ifndef GAUSSIANINDEPENDENTPROPOSALKERNEL_H
#define GAUSSIANINDEPENDENTPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>

#include "independent_proposal_kernel.h"
#include "particle.h"
#include "distributions.h"
#include "ilike_header.h"
#include "gaussian_proposal_info.h"

namespace ilike
{

class GaussianIndependentProposalKernel : public IndependentProposalKernel
{
  
public:
  
  GaussianIndependentProposalKernel();
  virtual ~GaussianIndependentProposalKernel();
  
  // find mean and cov adaptively
  GaussianIndependentProposalKernel(const std::vector<std::string> &variable_names_in);
  
  // find cov adaptively
  GaussianIndependentProposalKernel(const std::vector<std::string> &variable_names_in,
                                    const std::vector<arma::colvec> &means_in);
  
  // find mean adaptively
  GaussianIndependentProposalKernel(const std::vector<std::string> &variable_names_in,
                                    const std::vector<arma::mat> &covariances_in);
  
  GaussianIndependentProposalKernel(const std::string &variable_name_in,
                                    const double &mean_in,
                                    const double &sd_in);
  
  GaussianIndependentProposalKernel(const std::string &variable_name_in,
                                    const arma::colvec &mean_in,
                                    const arma::mat &covariance_in);
  
  GaussianIndependentProposalKernel(const std::vector<std::string> &variable_names_in,
                                    const std::vector<arma::colvec> &means_in,
                                    const std::vector<arma::mat> &covariances_in);
  
  GaussianIndependentProposalKernel(const GaussianIndependentProposalKernel &another);
  
  void operator=(const GaussianIndependentProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const;
  
  void set_mean(const std::string &variable,
                const arma::colvec &mean_in);
  
  void set_covariance(const std::string &variable,
                      const arma::mat &covariance_in);
  
  arma::mat get_inverse_covariance(const std::string &variable) const;
  arma::mat get_covariance(const std::string &variable) const;
  arma::mat get_covariance(const std::vector<std::string> &variables) const;
  // (TW2/TW3) N(mean, covariance) over its variables (sorted, stacked)
  bool gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                        arma::colvec &mean, arma::mat &covariance) const;
  
  double evaluate_independent_kernel(const Parameters &proposed_particle) const;
  bool independent_gradient_available(const std::string &variable) const;
  double subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const;
  
  Parameters independent_simulate(RandomNumberGenerator &rng) const;
  Parameters independent_simulate_like(RandomNumberGenerator &rng,
                                       const Parameters &shapes) const;
  
  Parameters independent_simulate(RandomNumberGenerator &rng,
                                  const Parameters &conditioned_on_parameters) const;
  
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng) const;
  
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng,
                                            const Parameters &conditioned_on_parameters) const;
  
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng,
                                            const std::string &variable) const;
  
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng,
                                            const std::string &variable,
                                            const Parameters &conditioned_on_parameters) const;
  
  arma::mat independent_gradient_of_log(const std::string &variable,
                                        const Parameters &proposed_particle);
  arma::mat subsample_independent_gradient_of_log(const std::string &variable,
                                                  const Parameters &proposed_particle);
  
  void set_proposal_parameters(Parameters* proposal_parameters_in);
  
  std::vector<std::string> get_variables() const;
  
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;
  
  std::vector<const ProposalKernel*> get_proposals() const;
  
  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  
  bool can_be_evaluated() const;
  
  void set_data(Data* data_in);
  
  // Mh has its own parameters.
  // Stochastic has some weights.
  // MH has sim prop and eval prop, t**ake in params. Use current value in acceptance, Set current value if accepted.
  // Proposal needs to call simulate in all llhdoutputs

  GaussianProposalInfo* get_gaussian_proposal_info(const std::string &variable);
  bool proposal_uses_gaussian_mean() const;

protected:
  
  void make_copy(const GaussianIndependentProposalKernel &another);
  
  boost::unordered_map< std::string, GaussianProposalInfo> proposal_info;
  
};
}

#endif
