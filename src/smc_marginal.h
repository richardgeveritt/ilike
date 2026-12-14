#ifndef SMCMARGINAL_H
#define SMCMARGINAL_H

#include "smc.h"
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
class SMCMarginal : public SMC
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

  MoveOutput* move(RandomNumberGenerator &rng,
                   const Particle &particle) const;

  void weight_for_adapting_sequence(const Index* index,
                                    Particles &current_particles);

  MoveOutput* subsample_move(RandomNumberGenerator &rng,
                             const Particle &particle) const;

  void subsample_weight_for_adapting_sequence(const Index* index,
                                              Particles &current_particles);

protected:

  SMCOutput* specific_run();

  SMCOutput* specific_initialise_smc();
  void simulate_smc(SMCOutput* simulation);

  void evaluate_smc(SMCOutput* simulation);
  void evaluate_smcfixed_part_smc(SMCOutput* simulation);
  void evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation);

  SMCOutput* specific_run(const Parameters &parameters);
  SMCOutput* specific_initialise_smc(const Parameters &parameters);
  void simulate_smc(SMCOutput* simulation,
                    const Parameters &conditioned_on_parameters);

  void evaluate_smc(SMCOutput* simulation,
                    const Parameters &conditioned_on_parameters);
  void evaluate_smcfixed_part_smc(SMCOutput* simulation,
                                  const Parameters &conditioned_on_parameters);
  void evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation,
                                                    const Parameters &conditioned_on_parameters);

  void subsample_simulate_smc(SMCOutput* simulation);
  void subsample_evaluate_smc(SMCOutput* simulation);
  void subsample_evaluate_smcfixed_part_smc(SMCOutput* simulation);
  void subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation);

  void subsample_simulate_smc(SMCOutput* simulation,
                              const Parameters &conditioned_on_parameters);
  void subsample_evaluate_smc(SMCOutput* simulation,
                              const Parameters &conditioned_on_parameters);
  void subsample_evaluate_smcfixed_part_smc(SMCOutput* simulation,
                                            const Parameters &conditioned_on_parameters);
  void subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation,
                                                              const Parameters &conditioned_on_parameters);

  // step 1 above, on the newest generation (whose previous generation is
  // the one before it); returns log Σ_i exp(c_i)
  double correct_to_previous_target(SMCOutput* current_state);

  void make_copy(const SMCMarginal &another);

  // K (stored here)
  std::unique_ptr<ProposalKernel> kernel;

  // the factors the sequence's weights read (stored here)
  std::unique_ptr<Index> index;
  // the factors left out of them, added in the correction (stored here; NULL if none)
  std::unique_ptr<Index> cancelled_index;
  // all the factors: the move makes each new particle's outputs deferred
  // (simulated at their first evaluation), as a Metropolis-Hastings move's
  std::unique_ptr<Index> all_index;

  // (M1) the newest generation: the cancelled factors' value at each particle
  // (the prior), evaluated first; where it is -inf the particle's weight is 0
  // and its other factors are never evaluated (e.g. a field's estimate at a
  // parameter outside the prior's support, where draws may not exist)
  arma::colvec cancelled_values;
  // (M1) evaluates the newest generation's prior, then its other factors' fixed parts where the prior is not zero
  void evaluate_new_generation(Particles &generation);

};
}

#endif
