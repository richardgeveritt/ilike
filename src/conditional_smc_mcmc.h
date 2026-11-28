#ifndef CONDITIONALSMCMCMC_H
#define CONDITIONALSMCMCMC_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include "metropolis_hastings_mcmc.h"

namespace ilike
{

class ParticleFilter;
class CompleteDataSSMFactor;

// move m = conditional_smc(x, particles = N, path = ancestral | backward)
// (dev/algorithms/conditional-smc.md CS2): the conditional SMC update of a
// state-space model's latent path x given the other parameters theta, the
// x-step of particle Gibbs (Andrieu, Doucet & Holenstein 2010; the owner's
// ST923 lecture 9). The PMCMC target, with the filter's whole system and an
// index k, has the other particles given the path x^k (and its ancestry)
// distributed as a conditional SMC, and k given the system as the final
// weights. The move is the Gibbs update of both: run the filter of the
// factor ssm(inner, path = x) at theta with particle 0 fixed to the current
// path (SMC::set_reference: conditional resampling), then draw the new path
// through the run, either by the final weights and the ancestors
// (ancestral) or by backward sampling (Godsill, Doucet & West 2004: at each
// time back from the last, a particle drawn by its filtering weight times the
// transition density to the state chosen after it), which mixes far better
// at early times because the ancestral lines of a conditional run collapse
// onto the reference. No acceptance step; it leaves p(x | theta, y)
// invariant, so with any moves on theta it is particle Gibbs.
//
// (CS5) On a factor pf(inner, particles = N, path = x) (PMMH's), the move is
// the Gibbs update of the PMCMC extended target as a whole: the index k drawn
// from the factor's current run (so the reference is the run's path, not x
// as an earlier move left it), the factor's own filter run conditionally on
// that path at the current theta, its run made the factor's current one
// (whose estimate a later PMMH move compares against), and x drawn from it.
// So PMMH moves on theta and conditional moves on x can be mixed in a sweep.
// path = ancestor_sampling (PGAS, Lindsten, Jordan & Schön 2014): at each
// resampling particle 0's ancestor drawn by weight times the transition
// density to the reference's next state; refused on a pf factor (a partially
// collapsed step, whose order with PMMH moves is not settled).
//
// Lowered as a Metropolis-Hastings move whose proposal changes nothing
// (InvolutionProposalKernel), as involution(…) is. Its filter is a copy of
// the factor's, made at the first move, with N particles and all its
// generations kept.
class ConditionalSMCMCMC : public MetropolisHastingsMCMC
{
public:

  ConditionalSMCMCMC();
  // factor_in: the (0-based) factor ssm(inner, path = x)
  // particles_in 0: the factor's own number (a pf factor); ancestor_sampling_in:
  // PGAS's forward ancestor sampling, the path then traced by the ancestors
  ConditionalSMCMCMC(size_t number_of_iterations_in, ProposalKernel* proposal_in,
                     const std::string &variable_in, size_t factor_in, size_t particles_in, bool backward_in,
                     bool ancestor_sampling_in);
  ConditionalSMCMCMC(MCMCTermination* termination_in, ProposalKernel* proposal_in,
                     const std::string &variable_in, size_t factor_in, size_t particles_in, bool backward_in,
                     bool ancestor_sampling_in);
  virtual ~ConditionalSMCMCMC();

  ConditionalSMCMCMC(const ConditionalSMCMCMC &another);
  void operator=(const ConditionalSMCMCMC &another);
  Kernel* duplicate() const;
  MCMC* mcmc_duplicate() const;
  MetropolisHastingsMCMC* metropolis_hastings_mcmc_duplicate() const;

  Particle move(RandomNumberGenerator &rng,
                const Particle &particle) const;
  void move_in_place(RandomNumberGenerator &rng,
                     Particle &particle) const;
  void move_in_place(RandomNumberGenerator &rng,
                     Particle &particle,
                     Particle &scratch) const;
  void adaptive_move_in_place(RandomNumberGenerator &rng,
                              Particle &particle,
                              Particle &scratch);
  Particle subsample_move(RandomNumberGenerator &rng,
                          const Particle &particle) const;
  // (U8) as the kernel of an annealed path (AIS-cSMC): conditional SMC with
  // or without backward sampling is reversible (Chopin & Singh 2015); with
  // ancestor sampling it is not claimed here
  bool reversible_parts(std::string &why) const
  {
    if (this->ancestor_sampling)
    {
      why = "conditional_smc with path = ancestor_sampling is not known to be reversible; use path = backward or ancestral";
      return false;
    }
    return true;
  }

protected:

  const CompleteDataSSMFactor* find_factor(const Particle &particle) const;
  void make_copy(const ConditionalSMCMCMC &another);
  // (CS5) on a pf(…, path = x) factor: the factor's own filter run
  // conditionally, its run becoming the factor's current one
  Particle move_on_estimated_factor(RandomNumberGenerator &rng, const Particle &particle) const;

  std::string variable;
  size_t factor = 0;
  size_t particles = 10;
  bool backward = false;
  bool ancestor_sampling = false;
  // (made at the first move from the factor's filter; a run changes it)
  mutable std::unique_ptr<ParticleFilter> filter;
};

}

#endif
