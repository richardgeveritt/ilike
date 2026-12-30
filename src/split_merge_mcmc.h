#ifndef SPLITMERGEMCMC_H
#define SPLITMERGEMCMC_H

#include "linear_algebra.h"

#include <memory>
#include "metropolis_hastings_mcmc.h"
#include "resampling_scheme.h"
#include "sampler_pool.h"

namespace ilike
{

class SMCGeneric;

// move m = conditional_smc(z, particles = N, sequence = split_merge()) (T1
// stage b, dev/algorithms/conditional-smc.md): particle Gibbs split–merge
// (Bouchard-Côté, Doucet & Roth 2017; stage c: A anchors, annealing) on allocations z whose components'
// parameters and weights are integrated out in closed form (integrate … with
// conjugate). Each move draws an ordered pair of anchors a₁, a₂, lets s̄ be
// the points sharing a label with either, and redraws the partition of s̄
// into blocks each holding an anchor: one conditional run of an SMCGeneric
// sampler entering the points of s̄ one at a time (a₁, a₂, then the rest in a
// random order), the current allocations the reference, each step proposing
// the entering point's label by restricted Gibbs (RestrictedGibbsProposalKernel).
// The sampler's targets are the closed forms with the points not yet entered
// absent, and the Dirichlet's with log K!/(K − J)! added (the partition's
// labellings: its targets are on partitions). The drawn blocks are then given
// labels drawn uniformly among those no point outside s̄ uses (T1b-Q4), so
// labels given the partition are posterior draws too. Always accepted.
// Lowered as a Metropolis-Hastings move whose proposal changes nothing, as
// conditional_smc(…) is.
class SplitMergeMCMC : public MetropolisHastingsMCMC
{
public:


  // (mcmc-kernels.md BA-1) Metropolis only
  bool takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
  {
    why = "a split-merge move's accept step is its own, written for the Metropolis rule";
    return false;
  }
  SplitMergeMCMC();
  // sampler_in (owned): built on the sampler's own copies of the factors
  // reading z; labels_in: K
  SplitMergeMCMC(size_t number_of_iterations_in, ProposalKernel* proposal_in, const std::string &variable_in,
                 size_t labels_in, size_t anchors_in, bool anneal_in, SMCGeneric* sampler_in);
  SplitMergeMCMC(MCMCTermination* termination_in, ProposalKernel* proposal_in, const std::string &variable_in,
                 size_t labels_in, size_t anchors_in, bool anneal_in, SMCGeneric* sampler_in);
  virtual ~SplitMergeMCMC();

  SplitMergeMCMC(const SplitMergeMCMC &another);
  void operator=(const SplitMergeMCMC &another);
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
  bool reversible_parts(std::string &why) const
  {
    why = "conditional_smc(…, sequence = split_merge()) is not claimed reversible";
    return false;
  }

  void set_resampling_scheme(ResamplingScheme scheme_in);

  // the sampler's parameters: the order of the points entering, the step,
  // and the two labels
  static std::string order_variable(const std::string &z) { return "ilike_split_merge_order_" + z; }
  static std::string count_variable(const std::string &z) { return "ilike_split_merge_count_" + z; }
  static std::string labels_variable(const std::string &z) { return "ilike_split_merge_labels_" + z; }
  // (T1 stage c, anneal) the anchors' step min(t, A), and the power of the
  // anchors' copy of the closed forms
  static std::string anchor_count_variable(const std::string &z) { return "ilike_split_merge_anchor_count_" + z; }
  static std::string power_variable(const std::string &z) { return "ilike_split_merge_power_" + z; }

protected:

  void make_copy(const SplitMergeMCMC &another);

  std::string variable;
  size_t labels = 0;
  size_t anchors = 2;  // (T1 stage c) A
  bool anneal = false; // (T1 stage c) the paper's §3.4 sequence
  // (C5330) with a copy for each thread that runs the move at once
  SamplerPool<SMCGeneric> sampler;
};

}

#endif
