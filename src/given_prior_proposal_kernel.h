#ifndef GIVENPRIORPROPOSALKERNEL_H
#define GIVENPRIORPROPOSALKERNEL_H

#include <RcppArmadillo.h>
#include "custom_independent_proposal_kernel.h"
#include "ilike_header.h"

namespace ilike
{

// (L4, dev/algorithms/unnormalised.md) a prior drawn given the other
// parameters (a latent field's independence model: x given theta), as a
// proposal whose density is the prior factor's own, read at the full point
// (x and theta): the conditional density of x given theta, which is the
// proposal's. MCMC's prior as proposal needs the density; the simulate-only
// one (IS, SMC) uses CustomIndependentProposalKernel.
class GivenPriorProposalKernel : public CustomIndependentProposalKernel
{
public:
  GivenPriorProposalKernel(SimulateIndependentProposalPtr simulate_in, EvaluateLogDistributionPtr density_in)
    : CustomIndependentProposalKernel(simulate_in), density(density_in) {}
  GivenPriorProposalKernel(const GivenPriorProposalKernel &another)
    : CustomIndependentProposalKernel(another), density(another.density) {}

  Kernel* duplicate() const { return new GivenPriorProposalKernel(*this); }
  ProposalKernel* proposal_kernel_duplicate() const { return new GivenPriorProposalKernel(*this); }
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const { return new GivenPriorProposalKernel(*this); }

  double evaluate_independent_kernel(const Parameters &proposed_particle) const { return this->density(proposed_particle); }
  double subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const { return this->density(proposed_particle); }
  bool can_be_evaluated() const { return true; }

private:
  EvaluateLogDistributionPtr density;
};

}

#endif
