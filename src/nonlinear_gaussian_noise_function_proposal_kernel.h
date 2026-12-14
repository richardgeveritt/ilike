#ifndef NONLINEARGAUSSIANNOISEFUNCTIONPROPOSALKERNEL_H
#define NONLINEARGAUSSIANNOISEFUNCTIONPROPOSALKERNEL_H

#include "gaussian_parameter_gradient.h"
#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <boost/unordered_map.hpp>

#include "gaussian_noise_proposal_kernel.h"
#include "particle.h"
#include "distributions.h"
#include "ilike_header.h"
#include "gaussian_proposal_functions_info.h"
#include "transform.h"

namespace ilike
{

class NonLinearGaussianNoiseFunctionProposalKernel : public GaussianNoiseProposalKernel
{
  
public:
  
  NonLinearGaussianNoiseFunctionProposalKernel();
  virtual ~NonLinearGaussianNoiseFunctionProposalKernel();
  
  NonLinearGaussianNoiseFunctionProposalKernel(const std::string &variable_name_in,
                                               std::shared_ptr<Transform> transform_in,
                                               const GetMatrixPtr &covariance_in);
  
  NonLinearGaussianNoiseFunctionProposalKernel(const NonLinearGaussianNoiseFunctionProposalKernel &another);
  
  void operator=(const NonLinearGaussianNoiseFunctionProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  GaussianNoiseProposalKernel* gaussian_noise_proposal_kernel_duplicate() const;

  void set_proposal_parameters(Parameters* proposal_parameters_in);
  
  std::vector<std::string> get_variables() const;
  bool gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                        arma::colvec &mean, arma::mat &covariance) const; // (TW2)
  
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;
  
  std::vector<const ProposalKernel*> get_proposals() const;
  
  void set_index(Index* index_in);
  // (C375) the vector-Jacobian product of the mean function (a template, C375)
  void set_function_vjp(FunctionVJPPtr function_vjp_in) { this->function_vjp = function_vjp_in; }
  // (C375) the gradient of the log density in a variable on the conditioned side
  bool has_parameter_gradient(const std::string &variable) const;
  arma::mat parameter_gradient_of_log(const std::string &variable,
                                      const Parameters &proposed_parameters,
                                      const Parameters &old_parameters) const;
  void set_index_if_null(Index* index_in);
  
  // Mh has its own parameters.
  // Stochastic has some weights.
  // MH has sim prop and eval prop, take in params. Use current value in acceptance, Set current value if accepted.
  // Proposal needs to call simulate in all llhdoutputs
  
protected:

  double specific_evaluate_kernel(const Particle &proposed_particle,
                                  const Particle &old_particle) const;

  double specific_evaluate_kernel_from_parameters(const Parameters &proposed_parameters,
                                                  const Parameters &old_parameters) const;

  double specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                            const Particle &old_particle) const;

public:
  // (C269, PMMH P1) the covariance is a constant: factorised once
  void set_covariance_constant();
  // (C269) the functions read only these variables (reads = [...]): their
  // values are kept for a filter run (prepare_for_parameters)
  void set_declared_reads(const std::vector<std::string> &reads);
  // (C375) the vector-Jacobian product of the covariance function
  void set_covariance_vjp(MatrixVJPPtr covariance_vjp);
  void set_covariance_numeric(bool covariance_numeric);
  void prepare_for_parameters(const Parameters &parameters);
protected:
  Parameters simulate(RandomNumberGenerator &rng,
                      const Particle &particle) const;
  // (dev/plan.md, PMMH P2) simulate, written into the proposal's own storage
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

  void make_copy(const NonLinearGaussianNoiseFunctionProposalKernel &another);
  
  boost::unordered_map< std::string, GaussianProposalFunctionsInfo> proposal_info;
  std::shared_ptr<Transform> transform;
  FunctionVJPPtr function_vjp = NULL;
  
};
}

#endif
