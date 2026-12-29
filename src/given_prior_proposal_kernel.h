#ifndef GIVENPRIORPROPOSALKERNEL_H
#define GIVENPRIORPROPOSALKERNEL_H

#include "linear_algebra.h"
#include "custom_independent_proposal_kernel.h"
#include "ilike_header.h"
#include <memory>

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

// (path-sampling.md PS-7) the model's prior when it reads the variable s of
// sequence = parameter(s, …): drawn given the sequence's values (the particle
// simulator passes them, seeing reads_sequence), with its density read at the
// full point (which carries s)
class SequenceGivenPriorProposalKernel : public GivenPriorProposalKernel
{
public:
  SequenceGivenPriorProposalKernel(SimulateIndependentProposalPtr simulate_in, EvaluateLogDistributionPtr density_in)
    : GivenPriorProposalKernel(simulate_in, density_in) {}
  SequenceGivenPriorProposalKernel(const SequenceGivenPriorProposalKernel &another)
    : GivenPriorProposalKernel(another) {}

  Kernel* duplicate() const { return new SequenceGivenPriorProposalKernel(*this); }
  ProposalKernel* proposal_kernel_duplicate() const { return new SequenceGivenPriorProposalKernel(*this); }
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const { return new SequenceGivenPriorProposalKernel(*this); }

  bool reads_sequence() const { return true; }
};

// (ML4b, dev/algorithms/optimisation.md) the first proposal of an SMC whose
// parameters theta are held (pgd(…, weights = ratio)): the prior drawn with
// theta given (its start, kept here), and the density of the proposal it
// replaces (the model's prior, read at the full point), so that the weights
// are formed as before, now with x drawn from p(x | theta_0)
class HeldStartProposalKernel : public CustomIndependentProposalKernel
{
public:
  HeldStartProposalKernel(SimulateIndependentProposalPtr simulate_in, const IndependentProposalKernel* density_in,
                          const Parameters &given_in)
    : CustomIndependentProposalKernel(simulate_in), density(density_in->independent_proposal_kernel_duplicate()),
      given(given_in.deep_copy())
  {
    this->set_proposal_parameters(&this->given);
  }
  HeldStartProposalKernel(const HeldStartProposalKernel &another)
    : CustomIndependentProposalKernel(another), density(another.density->independent_proposal_kernel_duplicate()),
      given(another.given.deep_copy())
  {
    this->set_proposal_parameters(&this->given);
  }
  HeldStartProposalKernel& operator=(const HeldStartProposalKernel &another) = delete;

  Kernel* duplicate() const { return new HeldStartProposalKernel(*this); }
  ProposalKernel* proposal_kernel_duplicate() const { return new HeldStartProposalKernel(*this); }
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const { return new HeldStartProposalKernel(*this); }

  double evaluate_independent_kernel(const Parameters &proposed_particle) const { return this->density->evaluate_independent_kernel(proposed_particle); }
  double subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const { return this->density->subsample_evaluate_independent_kernel(proposed_particle); }
  bool can_be_evaluated() const { return true; }

private:
  std::unique_ptr<IndependentProposalKernel> density;
  Parameters given;
};

}

#endif
