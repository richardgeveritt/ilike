#ifndef CUSTOMNOPARAMSPROPOSALKERNEL_H
#define CUSTOMNOPARAMSPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>

#include "proposal_kernel.h"
#include "particle.h"
#include "distributions.h"
#include "ilike_header.h"

namespace ilike
{

// (C375, dev/algorithms/conditional-smc.md E (b)) the gradient of a
// transition's log density log f(proposed | parameters) in a variable of
// `parameters` (a parameter it reads): the role
// evaluate_gradient_log_transition_model, as evaluate_gradient_log_prior is
// to evaluate_log_prior
typedef arma::mat (*EvaluateGradientLogNoParamsMCMCProposalPtr)(const std::string &variable,
                                                                const Parameters &proposed_parameters,
                                                                const Parameters &parameters);

// (FS15) its second derivatives in two variables of `parameters` (the
// conditioned side): d^2 log f(proposed | parameters) / d variable1 d variable2
typedef arma::mat (*EvaluateHessianLogNoParamsMCMCProposalPtr)(const std::string &variable1, const std::string &variable2,
                                                               const Parameters &proposed_parameters,
                                                               const Parameters &parameters);

class CustomNoParamsProposalKernel : public ProposalKernel
{
  
public:
  
  CustomNoParamsProposalKernel();
  virtual ~CustomNoParamsProposalKernel();
  
  CustomNoParamsProposalKernel(SimulateNoParamsMCMCProposalPtr proposal_simulate_in);
  
  CustomNoParamsProposalKernel(SimulateNoParamsMCMCProposalPtr proposal_simulate_in,
                               EvaluateLogNoParamsMCMCProposalPtr proposal_evaluate_in);
  
  CustomNoParamsProposalKernel(const CustomNoParamsProposalKernel &another);
  
  void operator=(const CustomNoParamsProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  
  void set_proposal_parameters(Parameters* proposal_parameters_in);
  
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;
  
  std::vector<const ProposalKernel*> get_proposals() const;
  
  void set_index(Index* index_in);
  // (C375) the user's gradient of the log density in a variable of the
  // conditioned side (evaluate_gradient_log_transition_model)
  void set_parameter_gradient(EvaluateGradientLogNoParamsMCMCProposalPtr gradient_in) { this->parameter_gradient = gradient_in; }
  // (FS15) its second derivatives, when generated (a transition written as model statements)
  void set_parameter_hessian(EvaluateHessianLogNoParamsMCMCProposalPtr hessian_in) { this->parameter_hessian = hessian_in; }
  bool has_parameter_hessian() const { return (ProposalKernel::transform == NULL) && (this->parameter_hessian != NULL); }
  arma::mat parameter_hessian_of_log(const std::string &variable1, const std::string &variable2,
                                     const Parameters &proposed_parameters, const Parameters &old_parameters) const
  { return this->parameter_hessian(variable1, variable2, proposed_parameters, old_parameters); }
  // (C375) the gradient of the log density in a variable on the conditioned side
  bool has_parameter_gradient(const std::string &variable) const;
  arma::mat parameter_gradient_of_log(const std::string &variable,
                                      const Parameters &proposed_parameters,
                                      const Parameters &old_parameters) const;
  void set_index_if_null(Index* index_in);
  
  bool can_be_evaluated() const;
  
  // (unbiased MCMC, unbiased-mcmc.md UM-2) by exact class: a subclass does not inherit it
  
  CouplingKind natural_coupling() const { return (typeid(*this) == typeid(CustomNoParamsProposalKernel)) ? (this->can_be_evaluated() ? CouplingKind::maximal : CouplingKind::none) : CouplingKind::none; }
  
  void set_data(Data* data_in);
  
  // Mh has its own parameters.
  // Stochastic has some weights.
  // MH has sim prop and eval prop, take in params. Use current value in acceptance, Set current value if accepted.
  // Proposal needs to call simulate in all llhdoutputs
  
protected:
  
  double specific_evaluate_kernel(const Particle &proposed_particle,
                                  const Particle &old_particle) const;

  double specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                            const Particle &old_particle) const;

  Parameters simulate(RandomNumberGenerator &rng,
                      const Particle &particle) const;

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

  void make_copy(const CustomNoParamsProposalKernel &another);
  
  EvaluateLogNoParamsMCMCProposalPtr proposal_evaluate;
  
  SimulateNoParamsMCMCProposalPtr proposal_simulate;
  EvaluateGradientLogNoParamsMCMCProposalPtr parameter_gradient = NULL;
  EvaluateHessianLogNoParamsMCMCProposalPtr parameter_hessian = NULL; // (FS15)
  
};
}

#endif
