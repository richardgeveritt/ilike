#ifndef COMPOSITEPROPOSALKERNEL_H
#define COMPOSITEPROPOSALKERNEL_H

#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include <vector>

#include "proposal_kernel.h"
#include "particle.h"
#include "distributions.h"

namespace ilike
{

class CompositeProposalKernel : public ProposalKernel
{
  
public:
  
  CompositeProposalKernel();
  virtual ~CompositeProposalKernel();
  
  CompositeProposalKernel(const std::vector<ProposalKernel*> &all_kernels_in);
  // (dev/algorithms/state-space.md ST1) the transition of a state-space model
  // written as several statements: kernel j draws variables_in[j] from the
  // previous state with the new values of given_in[j] put in (drawn by kernels
  // before it, an order respecting given); its density is evaluated at the same
  // state, so log K(new | old) = sum_j log K_j(new_j | old, new_given(j))
  CompositeProposalKernel(const std::vector<ProposalKernel*> &all_kernels_in,
                          const std::vector<std::string> &variables_in,
                          const std::vector<std::vector<std::string>> &given_in);
  const std::vector<std::string>& get_variables() const { return this->variables; }
  // (FS11) the kernel of statement k (in the order of get_variables())
  size_t number_of_kernels() const { return this->all_kernels.size(); }
  const ProposalKernel* get_kernel(size_t k) const { return this->all_kernels[k].get(); }
  
  CompositeProposalKernel(const CompositeProposalKernel &another);
  
  void operator=(const CompositeProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  
  void set_proposal_parameters(Parameters* proposal_parameters_in);
  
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
  
  void make_copy(const CompositeProposalKernel &another);
  
  // stored here
  std::vector<std::unique_ptr<ProposalKernel>> all_kernels;
  // (ST1) empty for a composite made without them (each kernel then reads
  // what the kernels before it drew, and is evaluated at the old particle)
  std::vector<std::string> variables;
  std::vector<std::vector<std::string>> given;
  mutable bool outputs_checked = false;
  bool is_transition() const { return !this->variables.empty(); }
  // (ST1) what kernel j reads: the old particle's parameters with the given
  // variables' new values (from new_values)
  Particle reads_of(size_t j, const Particle &old_particle, const Parameters &new_values) const;
  void check_output(size_t j, const Parameters &output) const;
  
};
}

#endif
