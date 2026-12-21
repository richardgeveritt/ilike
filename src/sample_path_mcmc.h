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

  // (unbiased MCMC, UM-27.6) both chains draw their paths from one stream
  // (common random numbers): from equal runs, equal paths. It cannot make
  // two different chains meet by itself.
  bool can_couple(std::string &why) const;
  void coupled_move_in_place(RandomNumberGenerator &rng, Particle &x, Particle &y,
                             Particle &scratch_x, Particle &scratch_y) const;

protected:

  std::string variable;
  size_t factor = 0;
  bool backward = false;
};

// (UM-27.6) move m = pimh(x, path = ancestral | backward): particle
// independent Metropolis-Hastings (Andrieu, Doucet & Holenstein 2010). On the
// extended target of PMMH with the parameters held, the state is the factor's
// run and the index of the path taken from it; a whole new run, at the
// current parameters, is proposed from the inner sampler itself and accepted
// with probability min(1, Z*/Z), its estimate over the current run's; the
// index is then drawn from the new run's final weights (sample_path's draw),
// which, as x enters no other factor, is the same as proposing it with the
// run. Coupled (Middleton, Deligiannidis, Doucet & Jacob 2019): both chains'
// new runs draw the same random numbers, they share the accept uniform and
// the path's stream, so they meet when both accept the same run.
class ParticleIndependentMCMC : public SamplePathMCMC
{
public:
  ParticleIndependentMCMC();
  ParticleIndependentMCMC(size_t number_of_iterations_in, ProposalKernel* proposal_in,
                          const std::string &variable_in, size_t factor_in, bool backward_in);
  ParticleIndependentMCMC(MCMCTermination* termination_in, ProposalKernel* proposal_in,
                          const std::string &variable_in, size_t factor_in, bool backward_in);
  virtual ~ParticleIndependentMCMC();
  ParticleIndependentMCMC(const ParticleIndependentMCMC &another);
  void operator=(const ParticleIndependentMCMC &another);
  Kernel* duplicate() const;
  MCMC* mcmc_duplicate() const;
  MetropolisHastingsMCMC* metropolis_hastings_mcmc_duplicate() const;

  bool takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
  {
    why = "pimh accepts a new run by the ratio of its estimate to the current one's (Metropolis)";
    return false;
  }

  Particle move(RandomNumberGenerator &rng, const Particle &particle) const;
  void move_in_place(RandomNumberGenerator &rng, Particle &particle) const;
  void move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch) const;
  void adaptive_move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch);

  bool can_couple(std::string &why) const;
  bool can_meet() const { return true; }
  void coupled_move_in_place(RandomNumberGenerator &rng, Particle &x, Particle &y,
                             Particle &scratch_x, Particle &scratch_y) const;

  // (UM-38; Deligiannidis, Jacob, Khribch and Wang 2024, Alg. 4) the
  // proposal is a run of the factor with a path drawn from it: each chain's
  // start is its own first run, with its path drawn from that run, and X's
  // first step proposes Y_0's run and path
  bool tau_one_starts(RandomNumberGenerator &rng, Particle &x, Particle &y, Particle &scratch_x, Particle &scratch_y,
                      Parameters &drawn_y) const;
  void tau_one_first_step(RandomNumberGenerator &rng, Particle &x, const Particle &y, const Parameters &drawn_y,
                          Particle &scratch_x) const;

private:
  // one step: a new run of the factor proposed and accepted when log_u <=
  // log Z* - log Z; on acceptance x drawn from it with path_rng
  void step(Particle &particle, double log_u, RandomNumberGenerator &path_rng) const;
};

}

#endif
