#ifndef SMCMARGINAL_H
#define SMCMARGINAL_H

#include <set>
#include <string>
#include "smc_generic.h"
#include "proposal_kernel.h"

namespace ilike
{

class SMCOutput;
class MoveOutput;
class Index;
class SMCTermination;
class IndependentProposalKernel;

// (M1, dev/algorithms/unnormalised.md) marginal SMC (population Monte Carlo
// with an annealed sequence of targets). Its steps go move → reweight →
// resample, like SMCGeneric's and unlike SMC with MCMC moves': each new
// particle is drawn from K(· | θ_{a_i}), a_i chosen by the previous step's
// resampling, and weighted by the target over the mixture
// q = Σ_j w_j K(· | θ_j) of the previous generation's own weights and
// positions, the approximation to the optimal L-kernel. The kernel is any
// ProposalKernel that can simulate and evaluate its density (as SMCGeneric's
// forward kernel), with no L-kernel.
//
// The weight is made in two parts, so that the shared sequencer chooses the
// next target as for SMC with MCMC moves:
//  1. after the move, the correction to the previous target π_{t−1}:
//     c_i = v_i + log π_{t−1}(θ′_i) − log q(θ′_i), with v the new
//     generation's previous weights (1/P after resampling, else the old
//     weights). Normalised, c becomes the generation's previous weights;
//     log Σ_i exp(c_i) estimates log Z_{t−1};
//  2. the usual reweighting from π_{t−1} to π_t on the corrected particles.
// So each step's evidence, log Σ exp(c) plus the reweighting's ratio, is an
// estimate of Z_t made afresh, not a running product over steps.
//
// (TW-S0) The loop is SMCGeneric's (moved there from this class): this class
// changes only step 1, the correction (the mixture instead of the backward
// kernel).
class SMCMarginal : public SMCGeneric
{
public:

  SMCMarginal();

  // the factors of the targets (owned), without_cancelled_index (the ones the
  // weights' sequence reads, owned) and full_index (all of them, not kept):
  // the factors left out of without_cancelled_index (the prior, when it is the
  // first generation's proposal) are added in the correction, where they do
  // not cancel. kernel_in (owned): K.
  SMCMarginal(RandomNumberGenerator* rng_in,
              size_t* seed_in,
              Data* data_in,
              const Parameters &algorithm_parameters,
              size_t number_of_particles_in,
              size_t lag_in,
              ProposalKernel* kernel_in,
              SMCCriterion* adaptive_resampling_in,
              SMCCriterion* adaptive_target_in,
              size_t number_of_bisections_in,
              SMCTermination* termination_in,
              const std::vector<std::string> &sequence_variables_in,
              const std::vector<std::vector<double>> &schedules_in,
              const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
              IndependentProposalKernel* proposal_in,
              Index* without_cancelled_index,
              const Index* full_index,
              bool proposal_is_evaluated_in,
              const std::string &results_name_in);

  SMCMarginal(const SMCMarginal &another);
  virtual ~SMCMarginal();
  void operator=(const SMCMarginal &another);
  SMC* smc_duplicate() const;
  LikelihoodEstimator* duplicate() const;

  // the variables the kernel moves, when they are known: the first correction
  // stops if it leaves one whose values differ between the particles. (An inner
  // sampler's prior cannot be drawn before the run, to check it when built)
  void set_moved_variables(const std::set<std::string> &moved_in) { this->moved_variables = moved_in; this->check_moved = true; }
  static std::string unmoved_message(const std::string &who, const std::string &left);

protected:

  std::set<std::string> moved_variables;
  bool check_moved = false;

  std::string who() const { return "SMC_marginal"; }

  // (the mixture reads the kernel's gradients at the previous generation, not
  // the target there)
  bool weight_reads_ancestor() const { return false; }

  // step 1 above, on the newest generation (whose previous generation is
  // the one before it); returns log Σ_i exp(c_i). With parallel = TRUE the
  // mixture is computed in parallel threads
  double correct_to_previous_target(SMCOutput* current_state);
};
}

#endif
