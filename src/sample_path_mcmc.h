#ifndef SAMPLEPATHMCMC_H
#define SAMPLEPATHMCMC_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "metropolis_hastings_mcmc.h"

namespace ilike
{

// move m = sample_path(x, path = ancestral | backward)
// (dev/algorithms/conditional-smc.md CS4): x drawn from the current run of
// the factor that keeps it — pf(inner, …, path = x), whose run gives a path
// (one row of x per time), or integrate x with is(…, keep = true), whose
// points give x itself. On the extended target of PMMH or GIMH (the owner's
// ST923 lecture 9), the index k given the whole run is distributed as the
// final weights (property 3) and (theta, x^k) has the joint posterior
// (property 4): this move is the Gibbs draw of k, so a pseudo-marginal run
// gives draws of the latent variables too. With path = backward the path is
// drawn by backward sampling through the run (Godsill, Doucet & West 2004),
// as Gill et al. (arXiv 2311.09838) do after each PMMH run, against path
// degeneracy. Nothing it changes is read by the factor it draws from, whose
// estimate it never draws again. Always accepted.
class SamplePathMCMC : public MetropolisHastingsMCMC
{
public:


  // (mcmc-kernels.md BA-1) Metropolis only
  bool takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
  {
    why = "sample_path draws from the inner sampler and has no accept step of its own";
    return false;
  }
  SamplePathMCMC();
  // factor_in: the (0-based) factor whose run x is drawn from
  SamplePathMCMC(size_t number_of_iterations_in, ProposalKernel* proposal_in,
                 const std::string &variable_in, size_t factor_in, bool backward_in);
  SamplePathMCMC(MCMCTermination* termination_in, ProposalKernel* proposal_in,
                 const std::string &variable_in, size_t factor_in, bool backward_in);
  virtual ~SamplePathMCMC();

  SamplePathMCMC(const SamplePathMCMC &another);
  void operator=(const SamplePathMCMC &another);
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
  // (its draw comes from a factor's run, not from the target given the other variables)
  bool reversible_parts(std::string &why) const
  {
    why = "sample_path draws from an inner algorithm's run, so it is not a kernel for an annealed path";
    return false;
  }

protected:

  std::string variable;
  size_t factor = 0;
  bool backward = false;
};

}

#endif
