#ifndef GAUSSIANRANDOMWALKPROPOSALKERNEL_H
#define GAUSSIANRANDOMWALKPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <boost/unordered_map.hpp>

#include "symmetric_proposal_kernel.h"
#include "particle.h"
#include "distributions.h"
#include "ilike_header.h"
#include "gaussian_proposal_info.h"

namespace ilike
{

class GaussianRandomWalkProposalKernel : public SymmetricProposalKernel
{
  
public:
  
  GaussianRandomWalkProposalKernel();
  virtual ~GaussianRandomWalkProposalKernel();
  
  // make cov_names from var_names and find cov adaptively
  GaussianRandomWalkProposalKernel(const std::vector<std::string> &variable_names_in);
  
  // make cov_names from var_names
  GaussianRandomWalkProposalKernel(const std::vector<std::string> &variable_names_in,
                                   const std::vector<arma::mat> &covariances_in);
  
  // make cov_names from var_names
  GaussianRandomWalkProposalKernel(const std::string &variable_name_in,
                                   const arma::mat &covariance_in);
  
  GaussianRandomWalkProposalKernel(const std::string &variable_name_in,
                                   const arma::mat &covariance_in,
                                   double scale_in);
  
  GaussianRandomWalkProposalKernel(const std::string &variable_name_in,
                                   const double &sd_in);
  
  GaussianRandomWalkProposalKernel(const GaussianRandomWalkProposalKernel &another);
  
  void operator=(const GaussianRandomWalkProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  SymmetricProposalKernel* symmetric_proposal_kernel_duplicate() const;
  
  void set_covariance(const std::string &variable,
                      const arma::mat &covariance_in);
  
  arma::mat get_inverse_covariance(const std::string &variable);
  arma::mat get_covariance(const std::string &variable);
  
  void set_proposal_parameters(Parameters* proposal_parameters_in);
  
  std::vector<std::string> get_variables() const;
  bool gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                        arma::colvec &mean, arma::mat &covariance) const;
  // (UM-19) the moments above on the kernel's scale, with a transform too
  bool proposal_scale_gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                       arma::colvec &mean, arma::mat &covariance) const; // (TW-S3)
  
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;
  
  std::vector<const ProposalKernel*> get_proposals() const;
  
  void set_index(Index* index_in);
  // (C375) the gradient of the log density in a variable on the conditioned side
  bool has_parameter_gradient(const std::string &variable) const;
  arma::mat parameter_gradient_of_log(const std::string &variable,
                                      const Parameters &proposed_parameters,
                                      const Parameters &old_parameters) const;
  void set_index_if_null(Index* index_in);
  
  bool can_be_evaluated() const;
  
  // (unbiased MCMC, unbiased-mcmc.md UM-2) by exact class: a subclass does not inherit it
  
  CouplingKind natural_coupling() const { return (typeid(*this) == typeid(GaussianRandomWalkProposalKernel)) ? CouplingKind::reflection : CouplingKind::none; }
  // (UM-27.2) gcrn and gcrefl (Papp & Sherlock 2024), by exact class too
  bool couples_by_gradient() const { return typeid(*this) == typeid(GaussianRandomWalkProposalKernel); }
  
  void set_data(Data* data_in);
  
  // Mh has its own parameters.
  // Stochastic has some weights.
  // MH has sim prop and eval prop, take in params. Use current value in acceptance, Set current value if accepted.
  // Proposal needs to call simulate in all llhdoutputs

  GaussianProposalInfo* get_gaussian_proposal_info(const std::string &variable);

  // (C2120) marginal SMC's mixture as one computation. When the kernel's log
  // density at x given y is exactly sum_v log N(x_v; y_v, s_v Sigma_v) (this
  // class itself, no transform, no fresh inactive parts, no active
  // indicator), gives the variables, for each a whitening matrix W_v with
  // W_v^T W_v = (s_v Sigma_v)^{-1} (for a 1 x 1 covariance applied to each
  // entry of the variable, as norm_rw, the diagonal matrix of the variable's
  // size in example), and the sum of the log normalising constants, so that
  // log K(x | y) = log_constant - ||W (x - y)||^2 / 2; else returns false.
  bool gaussian_whitening(const Parameters &example,
                          std::vector<std::string> &variables,
                          std::vector<arma::mat> &whitening,
                          double &log_constant) const;

  // (C1765) the entries of variable beyond the indicator's value are left
  // unchanged: the step's other entries are a draw from the marginal of the
  // random walk, still symmetric, so the move stays exact
  // ((C1766) the mask, and its coupled form, are ProposalKernel's)
  bool set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension);

protected:

  double specific_evaluate_kernel(const Particle &proposed_particle,
                                  const Particle &old_particle) const;

  double specific_evaluate_kernel_from_parameters(const Parameters &proposed_parameters,
                                                  const Parameters &old_parameters) const;

  double specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                            const Particle &old_particle) const;

  Parameters simulate(RandomNumberGenerator &rng,
                      const Particle &particle) const;
  
  void simulate_into(RandomNumberGenerator &rng,
                     const Particle &particle,
                     ProposalTarget &target) const;

  Parameters subsample_simulate(RandomNumberGenerator &rng,
                                const Particle &particle) const;

  Parameters subsample_simulate(RandomNumberGenerator &rng,
                                const std::string &variable,
                                const Particle &particle) const;

  arma::mat specific_gradient_of_log(const std::string &variable,
                                     const Particle &proposed_particle,
                                     const Particle &old_particle);
  
  arma::mat specific_subsample_gradient_of_log(const std::string &variable,
                                               const Particle &proposed_particle,
                                               const Particle &old_particle);

  void make_copy(const GaussianRandomWalkProposalKernel &another);
  
  boost::unordered_map< std::string, GaussianProposalInfo> proposal_info;
  
};
}

#endif
