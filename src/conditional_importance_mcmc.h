#ifndef CONDITIONALIMPORTANCEMCMC_H
#define CONDITIONALIMPORTANCEMCMC_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "metropolis_hastings_mcmc.h"
#include "latent_candidates.h"
#include "coupled_draws.h"

namespace ilike
{

// move m = conditional_is(u, points = N, by = block | element)
// (dev/algorithms/conditional-smc.md, CS1): conditional importance sampling,
// the x-step of Gibbs GIMH (the owner's ST923 lecture 9). The extended
// target of GIMH, with an index k,
//   pi(theta, u^{1:N}, k | y) = pi(theta, u^k | y) prod_{j != k} q(u^j | theta) / N,
// has (property 5) the other points i.i.d. from the proposal given
// (theta, u^k), and (property 3) k given all the points distributed as the
// normalised weights. The move is the Gibbs update of both: keep the current
// u as point 1, draw points 2..N from q = u's own distribution given the
// other parameters (its statements), weight each by pi(theta, u^j) /
// q(u^j | theta) -- the move's factors, that is the factors reading u, less
// u's own statement -- and set u to point k drawn by the weights. It leaves
// pi(u | theta, y) invariant with no acceptance step, for any target written
// as the particle's factors (annealed or tempered ones included).
// Alternated with any move on theta, which then sees u = u^k with the other
// points already discarded, it is Gibbs GIMH; that theta-move is the
// lecture's collapsed step (the discarded points integrated out).
//
// by = element: when every term reading u reads at most one element, the
// target given theta is a product over the elements, and the same update is
// made for each element independently (N candidates per element, the
// in-place element changes of MHAAR-RB's step, U5b).
//
// Lowered as a Metropolis-Hastings move whose proposal changes nothing
// (InvolutionProposalKernel), as involution(…) is.
class ConditionalImportanceMCMC : public MetropolisHastingsMCMC
{
public:
  void factor_needs(std::vector<FactorNeed> &needs) const; // (C2990)


  // (mcmc-kernels.md BA-1) Metropolis only
  bool takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
  {
    why = "a conditional importance sampling move has no accept step";
    return false;
  }
  ConditionalImportanceMCMC();
  ConditionalImportanceMCMC(size_t number_of_iterations_in, ProposalKernel* proposal_in,
                            const LatentCandidates &candidates_in, bool by_element_in);
  ConditionalImportanceMCMC(MCMCTermination* termination_in, ProposalKernel* proposal_in,
                            const LatentCandidates &candidates_in, bool by_element_in);
  virtual ~ConditionalImportanceMCMC();

  ConditionalImportanceMCMC(const ConditionalImportanceMCMC &another);
  void operator=(const ConditionalImportanceMCMC &another);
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
  // (iterated conditional importance sampling is reversible: Andrieu, Lee & Vihola 2018)
  bool reversible_parts(std::string &why) const { return true; }

  // (unbiased MCMC, unbiased-mcmc.md UM-15) the coupled step: the candidates
  // drawn with common random numbers, and the chosen index (one per element
  // with by = element) coupled maximally, X's run recording and Y's following
  // (the coupled conditional particle filter of Jacob, Lindsten & Schon with
  // one step). When the chains' other variables are equal their candidates
  // are, so choosing the same new one makes them meet. (UM-16) Estimated
  // factors reading u: each candidate's estimate from the same sources in
  // both chains.
  bool can_couple(std::string &why) const;
  bool can_meet() const { return true; }
  void check_coupled_start(const Particle &x) const;
  void coupled_move_in_place(RandomNumberGenerator &rng,
                             Particle &x,
                             Particle &y,
                             Particle &scratch_x,
                             Particle &scratch_y) const;

protected:

  // the move; with coupled, each index drawn is recorded (X) or replaced by
  // the maximal coupling's second half (Y)
  Particle move_coupled(RandomNumberGenerator &rng, const Particle &particle, CoupledCategoricalDraws* coupled) const;

  LatentCandidates candidates;
  bool by_element = false;
};

}

#endif
