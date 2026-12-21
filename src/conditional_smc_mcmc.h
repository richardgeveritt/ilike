#ifndef CONDITIONALSMCMCMC_H
#define CONDITIONALSMCMCMC_H

#include "resampling_scheme.h"
#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include "metropolis_hastings_mcmc.h"
#include "latent_candidates.h"
#include "annealed_path_kernel.h"
#include "subspace_basis.h"

namespace ilike
{
struct CoupledCategoricalDraws;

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
// (CS2b-4) On a variable u in the model (neither integrated out nor a
// path of ssm(…)): conditional_smc(u, particles = N, bridges = K, kernel = g,
// sweeps = 1), the Gibbs update of u given theta by a conditional SMC
// sampler from u's statement p(u | theta) to u's full conditional, through
// the targets p(u | theta) f(u, theta)^{k/(K+1)} (f the move's factors, those
// reading u less its statement), its kernel at each the moves named g run
// as annealed(…) runs them (forward, then in reverse order: reversible).
// There is no current run, so the reference is made backwards from the
// current u (SMCMCMCMove::reference_backwards): the last generation's point
// is u, each earlier one the kernel run from the point after it. The first
// generation is the reference's first point and N - 1 draws from u's
// statements (LatentCandidates::draw, as conditional_is); the run is the
// package's SMC on the model (an SMCPath, as annealed(…)'s), its kernel the
// cycle's own moves; u is set to the last generation's point drawn by the
// final weights. With K = 0 it is conditional_is.
//
// Lowered as a Metropolis-Hastings move whose proposal changes nothing
// (InvolutionProposalKernel), as involution(…) is. Its filter is a copy of
// the factor's, made at the first move, with N particles and all its
// generations kept.
class ConditionalSMCMCMC : public MetropolisHastingsMCMC
{
public:

  // (mcmc-kernels.md BA-1) Metropolis only
  bool takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
  {
    why = "a conditional SMC move has no accept step";
    return false;
  }
  // (C366) the conditional runs' resampling scheme, when the move gives one
  void set_resampling_scheme(ResamplingScheme scheme_in)
  {
    this->resampling_scheme = scheme_in;
    this->resampling_scheme_given = true;
    if (this->on_model_variable)
      this->sampler.set_resampling_scheme(scheme_in);
  }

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
  // (CS2b-4) u in the model: its candidates (u's statements, the move's
  // factors) and the sampler (bridges, the engine, the index of every factor,
  // the kernel's cycle positions)
  ConditionalSMCMCMC(size_t number_of_iterations_in, ProposalKernel* proposal_in,
                     const LatentCandidates &candidates_in, size_t particles_in, const AnnealedPathKernel &sampler_in);
  ConditionalSMCMCMC(MCMCTermination* termination_in, ProposalKernel* proposal_in,
                     const LatentCandidates &candidates_in, size_t particles_in, const AnnealedPathKernel &sampler_in);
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
  // (unbiased MCMC, unbiased-mcmc.md UM-8.6) the coupled conditional particle
  // filter (Jacob, Lindsten & Schon; with backward sampling, Lee, Singh &
  // Vihola): common random numbers, and maximal couplings of the ancestor,
  // final and backward draws, by X's run recording and Y's following
  bool can_couple(std::string &why) const;
  bool can_meet() const { return true; }
  void check_coupled_start(const Particle &x) const;
  void coupled_move_in_place(RandomNumberGenerator &rng,
                             Particle &x,
                             Particle &y,
                             Particle &scratch_x,
                             Particle &scratch_y) const;
  bool reversible_parts(std::string &why) const
  {
    if (this->ancestor_sampling)
    {
      why = "conditional_smc with path = ancestor_sampling is not known to be reversible; use path = backward or ancestral";
      return false;
    }
    return true;
  }

  // (AS13 step 3) conditional_smc(theta, subspace = s.active, …): the first
  // generation's N - 1 draws keep theta's inactive coordinates and draw its
  // active ones from the prior given them (AS-MwPG), not from theta's statements
  void set_subspace(std::shared_ptr<SubspaceBasis> subspace_in)
  {
    this->subspace = subspace_in;
    this->subspace->need_active_conditional();
  }
  // (CS2b-4) the sampler's kernel: the cycle's own moves
  void link_kernel(const std::vector<const MCMC*> &cycle) { this->sampler.link_kernel(cycle, "conditional_smc"); }

protected:

  const CompleteDataSSMFactor* find_factor(const Particle &particle) const;
  // (CS2b-4) on a variable in the model: the conditional sampler
  Particle move_on_model_variable(RandomNumberGenerator &rng, const Particle &particle) const;
  void make_copy(const ConditionalSMCMCMC &another);
  // (CS5) on a pf(…, path = x) factor: the factor's own filter run
  // conditionally, its run becoming the factor's current one
  Particle move_on_estimated_factor(RandomNumberGenerator &rng, const Particle &particle) const;

  std::string variable;
  size_t factor = 0;
  size_t particles = 10;
  bool backward = false;
  bool ancestor_sampling = false;
  // (C366) resampling_scheme given to the move (else the filter's own)
  ResamplingScheme resampling_scheme = ResamplingScheme::stratified;
  bool resampling_scheme_given = false;
  // (made at the first move from the factor's filter; a run changes it)
  mutable std::unique_ptr<ParticleFilter> filter;
  // (UM-8.6) during a coupled step: its draws (not owned; NULL otherwise);
  // (UM-17) on a kept run, the reference's draw from the current run has a
  // record of its own (its keys are those of the new path's draw)
  mutable CoupledCategoricalDraws* coupled_draws = NULL;
  mutable CoupledCategoricalDraws* coupled_reference_draws = NULL;
  // (CS2b-4)
  bool on_model_variable = false;
  LatentCandidates candidates;
  AnnealedPathKernel sampler;
  // (AS13 step 3; shared with the algorithm's other moves, NULL otherwise)
  std::shared_ptr<SubspaceBasis> subspace;
};

}

#endif
