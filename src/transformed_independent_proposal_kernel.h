#ifndef TRANSFORMEDINDEPENDENTPROPOSALKERNEL_H
#define TRANSFORMEDINDEPENDENTPROPOSALKERNEL_H

#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include <vector>

#include "independent_proposal_kernel.h"
#include "particle.h"
#include "transform.h"

namespace ilike
{

class TransformedIndependentProposalKernel : public IndependentProposalKernel
{
  
public:
  
  TransformedIndependentProposalKernel();
  virtual ~TransformedIndependentProposalKernel();
  
  TransformedIndependentProposalKernel(IndependentProposalKernel* proposal_in,
                                       std::shared_ptr<Transform> transform_in,
                                       bool distribution_on_transformed_space_in=true);
  
  TransformedIndependentProposalKernel(const TransformedIndependentProposalKernel &another);
  
  void operator=(const TransformedIndependentProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const;
  
  double evaluate_independent_kernel(const Parameters &proposed_particle) const;
  double subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const;
  
  Parameters independent_simulate(RandomNumberGenerator &rng) const;
  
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
  
  bool gives_independent_gradient() const { return false; }
  arma::mat independent_gradient_of_log(const std::string &variable,
                                        const Parameters &proposed_particle);
  arma::mat subsample_independent_gradient_of_log(const std::string &variable,
                                                  const Parameters &proposed_particle);
  
  void set_proposal_parameters(Parameters* proposal_parameters_in);
  // (C368) the wrapped proposal's: a copy's repoint_proposal_parameters reads it
  Parameters* get_proposal_parameters() const;
  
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
  
  // (generalised-bayes.md GB-19 S2) the transform of a simulation, keeping a
  // generator's noise (ilike_noise), from which the simulation can be made
  // again for its gradient
  Parameters keeping_noise(const Parameters &simulated) const
  {
    Parameters output = this->transform->transform(simulated);
    const arma::mat* noise = simulated.find_vector("ilike_noise");
    if (noise != NULL)
      output["ilike_noise"] = *noise;
    return output;
  }
protected:
  
  void make_copy(const TransformedIndependentProposalKernel &another);
  
  // stored here
  std::unique_ptr<IndependentProposalKernel> proposal;
  
  std::shared_ptr<Transform> transform;
  
  bool distribution_on_transformed_space;
  
};
}

#endif
