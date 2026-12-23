#ifndef SMCGENERIC_H
#define SMCGENERIC_H

#include "smc.h"
#include "proposal_kernel.h"
#include "controlled_runs.h"
#include <functional>

namespace ilike
{

class SMCOutput;
class MoveOutput;
class Index;
class SMCCriterion;
class SMCTermination;
class IndependentProposalKernel;
class MCMC;
class QuadraticPolicy;

// (TW-S0, dev/algorithms/smc.md) The SMC sampler whose steps go move →
// reweight → resample (Del Moral, Doucet & Jasra): each new particle is
// drawn from a forward kernel K(· | x_{a_i}) around a particle of the
// previous generation chosen by resampling, and weighted. The weight is made
// in two parts, so that the shared sequencer chooses the next target as for
// SMC with MCMC moves:
//  1. after the move, the correction to the current target π (the one the
//     kernel moved under): c_i = v_i + log π(x′_i) − log(proposal density),
//     with v the new generation's previous weights (1/P after resampling,
//     else the old weights); normalised, c becomes the generation's previous
//     weights (correct_to_previous_target, virtual);
//  2. the usual reweighting from π to the next target on the corrected
//     particles.
// Here the proposal density is the backward-kernel one,
//   log K(x′ | x) + log π(x) − log L(x | x′),   x the particle's ancestor,
// so c_i is the weight of Del Moral, Doucet & Jasra with the move at a
// fixed target, and the evidence is the running product of the steps'
// estimates. L = reverse: L(x | x′) = K(x | x′); for a symmetric K (no
// transform) the kernel terms cancel and are not evaluated. SMCMarginal
// derives from this class and changes only step 1 (the mixture over the
// previous generation).
//
// The class also keeps its older uses: the sampler run_given runs for
// split–merge moves (T1), and a constructor from function pointers.
class SMCGeneric : public SMC, public ControlledTarget
{
public:

  SMCGeneric();

  SMCGeneric(RandomNumberGenerator* rng_in,
             size_t* seed_in,
             Data* data_in,
             size_t number_of_particles_in,
             size_t lag_in,
             size_t lag_proposed_in,
             double resampling_desired_ess_in,
             const std::vector<double> &temperatures_in,
             ProposalKernel* proposal_kernel_in,
             ProposalKernel* L_kernel_in,
             EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
             EvaluateLogDistributionPtr evaluate_log_prior_in,
             SimulateDistributionPtr simulate_proposal_in,
             EvaluateLogDistributionPtr evaluate_log_proposal_in,
             bool transform_proposed_particles,
             bool parallel_in,
             size_t grain_size_in,
             const std::string &results_name_in);

  // (T1 stage b, dev/algorithms/conditional-smc.md) Del Moral, Doucet &
  // Jasra's sampler on given factors, run by run_given (split–merge).
  SMCGeneric(RandomNumberGenerator* rng_in,
             size_t* seed_in,
             Data* data_in,
             size_t number_of_particles_in,
             double resampling_desired_ess_in,
             Factors* factors_in,
             Index* index_in,
             const std::string &schedule_variable_in,
             ProposalKernel* proposal_kernel_in,
             ProposalKernel* L_kernel_in);

  // (TW-S0) the full algorithm on the model's factors (as SMC_marginal's):
  // the factors of the targets (owned), without_cancelled_index (the ones the
  // weights' sequence reads, owned) and full_index (all of them, not kept):
  // the factors left out of without_cancelled_index (the prior, when it is
  // the first generation's proposal) are added in the correction, where they
  // do not cancel. kernel_in (owned): K; L_kernel_in (owned): L, or NULL for
  // L = reverse (and for SMCMarginal, which has none).
  SMCGeneric(RandomNumberGenerator* rng_in,
             size_t* seed_in,
             Data* data_in,
             const Parameters &algorithm_parameters,
             size_t number_of_particles_in,
             size_t lag_in,
             ProposalKernel* kernel_in,
             ProposalKernel* L_kernel_in,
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

  // (TW-S2) MCMC moves that rejuvenate the particles after resampling, at
  // the current target, before the forward kernel moves them (owned). The
  // moves must leave that target invariant (Metropolis–Hastings moves); the
  // backward weight then uses the rejuvenated particle as the ancestor. Not
  // for marginal weighting (its mixture is over the previous generation).
  void set_rejuvenation(MCMC* mcmc_in);

  // parallel = TRUE: the work at each particle that draws no random numbers
  // (the target at the new particles and at their ancestors, the kernel's
  // gradients and densities; in SMCMarginal, the mixture too) is shared
  // between threads, when the factors may be evaluated by several threads at
  // once. The kernel's draws keep their one stream, so the results are those
  // of a sequential run, whatever the threads.
  // (The rejuvenation moves draw as they evaluate: they run in chunks of
  // chunk_size particles, each with its own stream.)
  void set_parallel(bool parallel_in) { this->parallel = parallel_in; }

  // an inner SMC of a factor: an outer algorithm may give each group of its
  // chunks a copy of it (not when twisted: copies share the policy)
  bool supports_parallel_copies() const;

  // (C2240, C2260) the kernel is known to be able to draw points where the
  // prior, or the likelihood, is zero: the backward kernel is then cut to
  // where they are not (divide_by_backward_mass). Not known: from the step
  // at which a run first meets such a zero.
  void set_kernel_leaves(bool prior_in, bool likelihood_in)
  {
    this->kernel_leaves_prior = prior_in;
    this->kernel_leaves_likelihood = likelihood_in;
  }

  // (TW-S3, dev/algorithms/smc.md) controlled SMC for static targets
  // (Heng, Bishop, Deligiannidis & Doucet): the forward kernel (langevin or
  // a Gaussian random walk) twisted by a log-quadratic policy, one psi per
  // move (a fixed schedule: `moves` of them); the untwisted kernel reversed
  // is the backward kernel. The look-ahead H(x) = K(psi)(x) is added to the
  // weights after the next target is chosen and before resampling, and
  // divided out at the ancestor in the correction, so the weight is the
  // twisted potential. Pilot runs fit the policy (ControlledRuns, shared with
  // the particle filter) before each run's first draw.
  void set_controlled(const ControlledSettings &settings, size_t moves);
  const std::vector<double>& get_pilot_log_estimates() const { return this->controlled_runs.get_pilot_log_estimates(); }
  size_t get_rejected_fits() const { return this->controlled_runs.get_rejected_fits(); }
  // what the shared iterations need
  SMCOutput* controlled_pilot_run(const Parameters* conditioned_on_parameters);
  std::vector<ControlledStep> controlled_records(const SMCOutput &run, bool direct);
  size_t controlled_number_of_particles() const { return this->number_of_particles; }
  void controlled_set_number_of_particles(size_t n);
  void controlled_after_iterations();

  // (T1 stage b) a run from given points through the schedule's values (see
  // smc_generic.cpp); returns a particle of the last generation drawn by the
  // final weights.
  Particle run_given(RandomNumberGenerator &rng, const std::vector<Parameters> &points,
                     const std::vector<Parameters> &schedule, const std::vector<Parameters> &reference);

  SMCGeneric(const SMCGeneric &another);
  virtual ~SMCGeneric();
  void operator=(const SMCGeneric &another);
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

  // (MIS-5, P2) see step_log_estimates
  void set_average_steps(bool average_steps_in) { this->average_steps = average_steps_in; }
  bool averages_steps() const { return this->average_steps; }
  const std::vector<double> &get_step_log_estimates() const { return this->step_log_estimates; }
  // (dev/algorithms/smc.md DC-d) a node of divide-and-conquer SMC: the index
  // its given first particles are weighted with, and (at the root) the log
  // evidence its run starts from (its children's)
  const Index* get_weighting_index() const { return this->index.get(); }
  void set_starting_log_evidence(double value) { this->starting_log_evidence = value; }

protected:

  double starting_log_evidence = 0.0;

  // the name used in messages
  virtual std::string who() const { return "SMC (backward kernel)"; }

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
  void subsample_simulate_smc(SMCOutput* simulation,
                              const Parameters &conditioned_on_parameters);
  void subsample_evaluate_smc(SMCOutput* simulation);
  void subsample_evaluate_smc(SMCOutput* simulation,
                              const Parameters &conditioned_on_parameters);
  void subsample_evaluate_smcfixed_part_smc(SMCOutput* simulation);
  void subsample_evaluate_smcfixed_part_smc(SMCOutput* simulation,
                                            const Parameters &conditioned_on_parameters);
  void subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation);
  void subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation,
                                                              const Parameters &conditioned_on_parameters);

  // step 1 above, on the newest generation (whose previous generation is
  // the one before it); returns the log of the estimate of the current
  // target's normalising constant
  virtual double correct_to_previous_target(SMCOutput* current_state);

  // (M1) evaluates the newest generation's prior, then its other factors'
  // fixed parts where the prior is not zero
  void evaluate_new_generation(Particles &generation);

  // body(i) for i = 0, ..., n - 1, by several threads when in_parallel: body
  // must draw nothing and write only what is particle i's
  void for_each_particle(size_t n, bool in_parallel, const std::function<void(size_t)> &body) const;
  // whether the factors may be evaluated at several particles at once (they
  // draw nothing and share nothing that changes)
  bool factors_are_exact() const;
  // whether the weight reads the target at each particle's ancestor (the
  // backward kernel's does; SMCMarginal's mixture does not)
  virtual bool weight_reads_ancestor() const { return true; }
  // everything the kernel and the moves learnt in earlier runs forgotten
  void start_afresh();
  // the work at the ancestors of the next generation, done once at each (one
  // particle may have several children) before the kernel moves from them
  void prepare_ancestors(Particles &generation);
  double target_at_ancestor(Particle &ancestor) const;
  // (C2240) c_i + log N_i, E[N_i] = 1/L(support of the target | x'_i)
  void divide_by_backward_mass(Particles &generation, arma::colvec &c, bool in_parallel);
  bool kernel_leaves_prior = false;
  bool kernel_leaves_likelihood = false;
  // (C2260) whether this run has met a particle of zero prior, or likelihood
  bool met_zero_prior = false;
  bool met_zero_likelihood = false;
  // L = K reversed and K symmetric: the two kernel densities cancel
  bool kernel_terms_cancel() const;
  // the target at each of those ancestors, by its position in its generation
  // (empty: evaluated at each child's weight instead)
  arma::colvec ancestor_targets;

  void make_copy(const SMCGeneric &another);

  // K (stored here)
  std::unique_ptr<ProposalKernel> proposal_kernel;
  // L (stored here); NULL: L = reverse (K evaluated backwards)
  std::unique_ptr<ProposalKernel> L_kernel;

  // (dev/algorithms/smc.md MIS-5, P2) each step's estimate of its target's
  // normalising constant (log); with a constant target (population Monte
  // Carlo) every one estimates Z, and the run's estimate is their average
  std::vector<double> step_log_estimates;
  bool average_steps = false;

  // the factors the sequence's weights read (stored here)
  std::unique_ptr<Index> index;
  // the factors left out of them, added in the correction (stored here; NULL if none)
  std::unique_ptr<Index> cancelled_index;
  // all the factors: the move makes each new particle's outputs deferred
  // (simulated at their first evaluation), as a Metropolis-Hastings move's
  std::unique_ptr<Index> all_index;
  // (M1) the newest generation: the cancelled factors' value at each
  // particle (the prior), evaluated first; where it is -inf the particle's
  // weight is 0 and its other factors are never evaluated
  arma::colvec cancelled_values;

  // (TW-S2) the rejuvenation moves (NULL: none), and whether move() is
  // running them (set around the worker's move of the rejuvenation)
  std::unique_ptr<MCMC> rejuvenation;
  bool rejuvenating = false;

  // (TW-S3) twisting: the policy (null unless twisting), the iterations,
  // the moves made in this run, H at the newest generation (before the
  // move), and this run's records for the fit
  std::shared_ptr<QuadraticPolicy> policy;
  ControlledRuns controlled_runs;
  bool controlled = false;
  bool in_pilot = false;
  size_t twist_step = 0;
  arma::colvec lookahead_values;
  std::vector<ControlledStep> twist_records;
  void add_twisting_lookahead(SMCOutput* current_state);
  // (TW-S4) a step and the loop of steps, given the caller's parameters (NULL: none)
  void simulate_step(SMCOutput* current_state, const Parameters* conditioned_on_parameters);
  void run_steps(SMCOutput* current_state, const Parameters* conditioned_on_parameters);
  void start_twisted_run();

  // (T1 stage b) built from factors (run by run_given), and the schedule's variable
  bool on_factors = false;
  std::string schedule_variable;
};
}

#endif
