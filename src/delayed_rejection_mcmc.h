#ifndef DELAYEDREJECTIONMCMC_H
#define DELAYEDREJECTIONMCMC_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include "metropolis_hastings_mcmc.h"

namespace ilike
{

// move m = delayed_rejection(q1, q2) (dev/algorithms/mcmc-kernels.md E3, C517;
// Tierney & Mira 1999, two stages). Stage 1 is the Metropolis-Hastings move
// with q1: y1 ~ q1(x, .), accepted with
//   alpha1(x, y1) = min(1, pi(y1) q1(y1, x) / (pi(x) q1(x, y1))).
// If it is rejected, stage 2 draws y2 ~ q2(x, .) and accepts it with
//   alpha2 = min(1, pi(y2) q1(y2, y1) q2(y2, x) (1 - alpha1(y2, y1))
//                   / (pi(x) q1(x, y1) q2(x, y2) (1 - alpha1(x, y1)))),
// q(a, b) the density of b from a. The reverse path (y2 -> y1 rejected -> x)
// gives the numerator, so each stage satisfies detailed balance and the move
// leaves pi invariant (in 2012.14881's view, its section 6.1, y1 is an
// auxiliary variable and the involution swaps the paths). pi is the move's
// target (its factors). q1 and q2 need densities; they depend only on the
// point they start from.
class DelayedRejectionMCMC : public MetropolisHastingsMCMC
{
public:


  // (mcmc-kernels.md BA-1) Metropolis only
  bool takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
  {
    why = "delayed rejection's later stages are derived for the Metropolis rule at the earlier ones";
    return false;
  }
  DelayedRejectionMCMC();
  // (C542, mcmc-kernels.md L3) later_in: the proposals of stages 2, …, k (owned)
  DelayedRejectionMCMC(size_t number_of_iterations_in, ProposalKernel* first_in, const std::vector<ProposalKernel*> &later_in);
  DelayedRejectionMCMC(MCMCTermination* termination_in, ProposalKernel* first_in, const std::vector<ProposalKernel*> &later_in);
  virtual ~DelayedRejectionMCMC();

  DelayedRejectionMCMC(const DelayedRejectionMCMC &another);
  void operator=(const DelayedRejectionMCMC &another);
  Kernel* duplicate() const;
  MCMC* mcmc_duplicate() const;
  MetropolisHastingsMCMC* metropolis_hastings_mcmc_duplicate() const;

  Particle move(RandomNumberGenerator &rng, const Particle &particle) const;
  void move_in_place(RandomNumberGenerator &rng, Particle &particle) const;
  void move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch) const;
  void adaptive_move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch);
  Particle subsample_move(RandomNumberGenerator &rng, const Particle &particle) const;
  void diagnostic_names(std::vector<std::string> &names) const {}

  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  void set_proposal_parameters(Parameters* proposal_parameters_in);
  std::vector<const ProposalKernel*> get_proposals() const;

protected:

  void make_copy(const DelayedRejectionMCMC &another);
  std::vector<std::unique_ptr<ProposalKernel>> later; // (C542) stages 2, …, k
  // (C545, mcmc-kernels.md F3) DRAM (Haario, Laine, Mira & Saksman 2006): q1
  // adapted from its stage's acceptance; each later stage's covariance a fixed
  // multiple gamma_j of q1's (from their values at the first adaptation)
  std::string adapted_variable;
  mutable std::vector<double> gammas;
  Particle run_stages(RandomNumberGenerator &rng, const Particle &particle, double* first_acceptance, Particle* first_proposed) const;
public:
  void set_adapted_variable(const std::string &variable_in) { this->adapted_variable = variable_in; }
};

}

#endif
