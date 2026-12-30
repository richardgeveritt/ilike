#ifndef SMCMCMCMOVE_H
#define SMCMCMCMOVE_H

#include "smc_estimator_record.h"
#include "particle_tuning.h"
#include "smc.h"
#include "subspace_basis.h"
#include "smc_transformation.h"
#include <map>
#include <memory>
#include "ilike_header.h"
#include "independent_proposal_kernel.h"
#include "held_parameter_update.h"
#include "particles.h"

namespace ilike
{

class InvolutionFunctions;

class ImportanceSampler;

class AdaptiveIterationsMCMCTermination;

class ESJDAdaptor;

class SMCOutput;
class MoveOutput;
class Index;

// The factors in full_index that are not in used_index (those cancelled
// from an SMC's weights, typically the prior when it is the first
// generation's proposal); NULL if none. The caller owns the result. (Also
// used by SMCMarginal, M1.)
Index* make_cancelled_index(const Index* full_index, const Index* used_index);

// (dev/algorithms/smc.md OA1) the run's schedule, one value per target of
// the (last) sequence variable, starting with the start of the schedule, and
// each step's conditional ESS and number of particles: the per-step
// discrepancy is log N - log CESS (Syed et al., arXiv-2408.12057), whose
// square roots add up to the path's global barrier
struct ScheduleHistory
{
  std::vector<double> schedule;
  std::vector<double> cess;
  std::vector<double> particles;
};

// (dev/algorithms/smc.md OA2a) the populations the SMC adaptors were given:
// at each step, after the weighting and before resampling, a flat copy of the
// generation (its points and unnormalised log weights, all a population
// adaptor reads) and the step's value of the sequence variable. A round of
// round-based SMC records its own, and the next round gives them to its
// adaptors in place of its own population, so that its moves' scales are
// fixed before it starts and its evidence estimate is exactly unbiased.
struct AdaptationRecord
{
  std::vector<Particles> populations;
  std::vector<double> schedule;
};

class SMCMCMCMove : public SMC
{
public:
  
  SMCMCMCMove();
  
  // Multiple MCMC chains.
  SMCMCMCMove(RandomNumberGenerator* rng_in,
              size_t* seed_in,
              Data* data_in,
              const Parameters &algorithm_parameters,
              size_t lag_in,
              size_t lag_proposed_in,
              MCMC* mcmc_in,
              EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
              EvaluateLogDistributionPtr evaluate_log_prior_in,
              const std::vector<Parameters> &initial_points_in,
              const arma::colvec &log_probabilities_of_initial_values_in,
              bool transform_proposed_particles,
              bool parallel_in,
              size_t grain_size_in,
              const std::string &results_name_in);
  
  // Multiple MCMC chains.
  SMCMCMCMove(RandomNumberGenerator* rng_in,
              size_t* seed_in,
              Data* data_in,
              const Parameters &algorithm_parameters,
              size_t number_of_particles_in,
              size_t lag_in,
              size_t lag_proposed_in,
              MCMC* mcmc_in,
              const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
              IndependentProposalKernel* proposal_in,
              Index* without_cancelled_index,
              Index* full_index,
              bool transform_proposed_particles,
              bool parallel_in,
              size_t grain_size_in,
              const std::string &results_name_in);
  
  // Multiple MCMC chains.
  SMCMCMCMove(RandomNumberGenerator* rng_in,
              size_t* seed_in,
              Data* data_in,
              const Parameters &algorithm_parameters,
              size_t lag_in,
              size_t lag_proposed_in,
              MCMC* mcmc_in,
              const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
              const std::vector<Parameters> &initial_points_in,
              const arma::colvec &log_probabilities_of_initial_values_in,
              Index* without_cancelled_index,
              Index* full_index,
              bool transform_proposed_particles,
              bool parallel_in,
              size_t grain_size_in,
              const std::string &results_name_in);
  
  SMCMCMCMove(RandomNumberGenerator* rng_in,
              size_t* seed_in,
              Data* data_in,
              const Parameters &algorithm_parameters,
              size_t number_of_particles_in,
              size_t lag_in,
              size_t lag_proposed_in,
              MCMC* mcmc_in,
              EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
              EvaluateLogDistributionPtr evaluate_log_prior_in,
              SimulateDistributionPtr simulate_proposal_in,
              EvaluateLogDistributionPtr evaluate_log_proposal_in,
              bool mcmc_at_last_step_in,
              bool transform_proposed_particles,
              bool parallel_in,
              size_t grain_size_in,
              const std::string &results_name_in);
  
  // SMC with annealing.
  SMCMCMCMove(RandomNumberGenerator* rng_in,
              size_t* seed_in,
              Data* data_in,
              const Parameters &algorithm_parameters,
              size_t number_of_particles_in,
              size_t lag_in,
              size_t lag_proposed_in,
              MCMC* mcmc_in,
              double resampling_desired_ess_in,
              double annealing_desired_cess_in,
              size_t number_of_bisections_in,
              EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
              EvaluateLogDistributionPtr evaluate_log_prior_in,
              SimulateDistributionPtr simulate_proposal_in,
              EvaluateLogDistributionPtr evaluate_log_proposal_in,
              bool mcmc_at_last_step_in,
              bool transform_proposed_particles,
              bool parallel_in,
              size_t grain_size_in,
              const std::string &results_name_in);
  
  // SMC with annealing.
  SMCMCMCMove(RandomNumberGenerator* rng_in,
              size_t* seed_in,
              Data* data_in,
              const Parameters &algorithm_parameters,
              size_t number_of_particles_in,
              size_t lag_in,
              size_t lag_proposed_in,
              MCMC* mcmc_in,
              double resampling_desired_ess_in,
              double annealing_desired_cess_in,
              size_t number_of_bisections_in,
              const std::vector<double> &temperatures_in,
              EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
              EvaluateLogDistributionPtr evaluate_log_prior_in,
              SimulateDistributionPtr simulate_proposal_in,
              EvaluateLogDistributionPtr evaluate_log_proposal_in,
              bool mcmc_at_last_step_in,
              bool transform_proposed_particles,
              bool parallel_in,
              size_t grain_size_in,
              const std::string &results_name_in);
  
  SMCMCMCMove(RandomNumberGenerator* rng_in,
              size_t* seed_in,
              Data* data_in,
              const Parameters &algorithm_parameters,
              size_t number_of_particles_in,
              size_t lag_in,
              size_t lag_proposed_in,
              MCMC* mcmc_in,
              double resampling_desired_ess_in,
              double annealing_desired_cess_in,
              size_t number_of_bisections_in,
              SMCTermination* termination_in,
              const std::string &sequence_variable_in,
              const std::vector<double> &schedule_in,
              const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
              IndependentProposalKernel* proposal_in,
              bool proposal_is_evaluated_in,
              bool smcfixed_flag_in,
              bool sequencer_limit_is_fixed_in,
              bool mcmc_at_last_step_in,
              bool transform_proposed_particles,
              bool parallel_in,
              size_t grain_size_in,
              const std::string &results_name_in);
  
  SMCMCMCMove(RandomNumberGenerator* rng_in,
              size_t* seed_in,
              Data* data_in,
              const Parameters &algorithm_parameters,
              size_t number_of_particles_in,
              size_t lag_in,
              size_t lag_proposed_in,
              MCMC* mcmc_in,
              SMCCriterion* adaptive_resampling_in,
              SMCCriterion* adaptive_target_in,
              size_t number_of_bisections_in,
              SMCTermination* termination_in,
              const std::vector<std::string> &sequence_variable_in,
              const std::vector<std::vector<double>> &schedule_in,
              const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
              IndependentProposalKernel* proposal_in,
              Index* without_cancelled_index,
              Index* full_index,
              bool proposal_is_evaluated_in,
              bool smcfixed_flag_in,
              bool sequencer_limit_is_fixed_in,
              bool mcmc_at_last_step_in,
              bool transform_proposed_particles,
              bool parallel_in,
              size_t grain_size_in,
              const std::string &results_name_in);
  
  SMCMCMCMove(const SMCMCMCMove &another);
  
  virtual ~SMCMCMCMove();
  
  void operator=(const SMCMCMCMove &another);
  SMC* smc_duplicate() const;
  LikelihoodEstimator* duplicate() const;
  
  MoveOutput* move(RandomNumberGenerator &rng,
                   const Particle &particle) const;
  MoveOutput* move_from(RandomNumberGenerator &rng,
                        Particle &&start) const;
  // (dev/plan.md 3.21 (c6), step 2) the chains reuse a dropped generation's
  // outputs (Particles::spare)
  bool reuses_particle_objects() const;
  // (C3190, AL-1) a dropped run's chain objects, for a new run's second
  // generation (SMC::keep_dropped_generations): when the chains run in them
  bool keeps_dropped_chains() const { return this->reuses_particle_objects(); }
  MoveOutput* move_reusing(RandomNumberGenerator &rng,
                           const Particle &particle,
                           MoveOutput* spare) const;

  void weight_for_adapting_sequence(const Index* index,
                                    Particles &current_particles);



  // (dev/plan.md 3.21 (c2); Kerama, Thorne & Everitt, arXiv:2211.02172,
  // alg. 4) the inner SMC of integrate u with smc(…) inside a factor that the
  // caller's SMC sequence changes (rare-event ABC-SMC^2): its sequence
  // variable is the caller's (e.g. the ABC tolerance), and each output keeps
  // its points between the caller's steps. Evaluations are trials at the
  // caller's candidate targets (no random numbers); at the caller's move
  // stage it reweights to the chosen target, resamples and moves u
  // (advance_at_caller_target_smc); a new output (a new caller particle, or
  // a proposed one) is run through the caller's targets so far.
  void set_follows_caller_target(const std::string &variable);
  bool advances_at_caller_target() const { return this->follows_caller_target; }
  void advance_at_caller_target_smc(SMCOutput *current_state, const Parameters &conditioned_on_parameters);

  // (dev/algorithms/active-subspaces.md R2a) the algorithm's subspaces
  // (subspace s = active_subspace(…)), estimated before each step's moves
  // from the gradients of the factors of likelihood_index (owned), with the
  // annealing variable (if any) set to 1 for them
  // (AS13) MCMC: the prior subspaces estimated before the chains start (their
  // first points are put on the moves' scale as they are drawn)
  void estimate_subspaces_before_run(const Parameters &template_parameters);
  void set_subspaces(const std::map<std::string, std::shared_ptr<SubspaceBasis>> &subspaces_in,
                     Index* likelihood_index_in, const std::string &annealing_variable_in);

protected:

  std::map<std::string, std::shared_ptr<SubspaceBasis>> subspaces;
  std::unique_ptr<Index> subspace_likelihood_index;
  std::string subspace_annealing_variable;
  void record_subspaces(Particles &generation);
  void estimate_subspaces(SMCOutput* current_state);
  void share_initial_active_parts(SMCOutput* current_state);

public:
  // (AS7, stage 1) the TSMC transformations of the algorithm section, run at
  // the start of each move stage (shared by copies of this SMC)
  void add_transformation(std::shared_ptr<SMCTransformation> transformation_in)
  {
    this->transformations.push_back(transformation_in);
    // (the transformations rebuild each particle: rich generations, unless
    // the transformation acts only at some points (U7 item 10: TSMC's jump),
    // where a flat generation is made whole first, make_generation_whole)
    if (transformation_in->needs_rich_generations())
      this->force_rich_generations = true;
  }
  // (M4, dev/algorithms/unnormalised.md) factors set from the population
  // (sav(…, at = adaptive, path = nodes(…))): the transformation that sets
  // them and re-evaluates the particles at each move stage; refused for a
  // factor whose outputs cannot be re-evaluated (at = adaptive without path)
  void add_population_adaptation();
  // (M4) the last step: factors that reuse earlier steps' draws remake those
  // parts with fresh draws; the change is the last weights' increment
  void final_step_redraws(SMCOutput* current_state);
  // (U7 item 10) a flat generation made of whole particles (each point
  // restored from its variables and its factors' summaries), with its weights
  void make_generation_whole(Particles &generation) const;
  // (AS7) transformation = reproject(T, s): the reprojection of the points T,
  // whose integrated factor is sampler (one of this SMC's factors)
  void add_reprojection(std::shared_ptr<SubspaceBasis> basis, ImportanceSampler* sampler, const std::string &annealing_variable,
                        bool before_weighting = true);
  // (AS10) the transformations run before the weights (the SMC paper's order
  // of adaptive AS-SMC): after the next target is chosen, on the previous
  // target's particles; then the weights at the new points
  void transform_before_weighting(SMCOutput* current_state, const Parameters &previous_schedule);
  // (AS11) a fixed subspace (estimate = prior) of the points T of sampler,
  // with no reprojection: estimated once, before the first moves, from the
  // gradients of sampler's factor at prior draws of theta
  void add_prior_points_subspace(std::shared_ptr<SubspaceBasis> basis, ImportanceSampler* sampler);
  // (dev/algorithms/smc.md U7, C461) sequence = models(k, [m1, …],
  // transform = …): the jump between successive models (functions owned)
  void add_model_jump(InvolutionFunctions* functions, const std::string &indicator,
                      const std::vector<std::string> &variables, const std::vector<double> &models, size_t check = 0,
                      bool marginal = false);
  // (U7) the transformations run at a schedule point, before the next target
  // is chosen (TSMC's jump between models, at s = i); current_value: the
  // sequence variable's value at the particles' current target
  void transform_at_schedule_point(SMCOutput* current_state, double current_value);
  // (U7 stage 2) TSMC's log evidence estimate at each model, the last being
  // final_log_likelihood (empty without sequence = models(…))
  std::vector<double> model_log_evidences(double final_log_likelihood) const;
protected:
  std::vector<std::shared_ptr<SMCTransformation>> transformations;
  std::vector<std::pair<std::shared_ptr<SubspaceBasis>, ImportanceSampler*>> prior_points_subspaces;
  void apply_transformations(SMCOutput* current_state, bool initial = false);

  // (dev/plan.md 3.21 (c4)) early stopping of a run inside an MCMC move's
  // proposal (rare-event ABC-MCMC): with ABC kernels as the changing factors
  // and tolerances that never increase, each step's increment is at most
  // log max K_t - log max K_{t-1}, so after step s the estimate is at most
  // the estimate so far + log max K_T - log max K_s (the factors' maxima at
  // the final and the current tolerance)
  bool stops_early = false;
  double run_threshold = arma::datum::nan;
  bool run_stopped = false;
  double remaining_maximum(const Parameters &conditioned_on_parameters) const;
public:
  void set_stops_early(bool kernels_only);
  bool defers_simulation() const { return this->stops_early && !this->follows_caller_target; }
  double run_with_threshold(SMCOutput* simulation,
                            const Parameters &conditioned_on_parameters,
                            double threshold,
                            bool &below);
protected:

  // (dev/plan.md 3.21 (c3)) adaptive_iterations
  AdaptiveIterationsMCMCTermination* adaptive_termination() const;
  void start_adaptive_moves();
  void finish_adaptive_moves(Particles* next_particles);

  bool follows_caller_target = false;
public:
  bool follows_caller() const { return this->follows_caller_target; } // (C3)
protected:
  std::string followed_variable;
  std::vector<double> followed_targets; // the caller's targets so far
  double followed_target(const Parameters &conditioned_on_parameters) const;
  double step_to_target(SMCOutput *current_state, double target);
  void advance_at_current_target(SMCOutput *current_state, const Parameters &conditioned_on_parameters);
  void follow_from_start(SMCOutput *current_state, const Parameters &conditioned_on_parameters);
  void advance_inner_states(SMCOutput *current_state);
  // (dev/plan.md 3.21 (c2''), F2) SMC^2's exchange step, after the moves
  void exchange_inner_filters(SMCOutput *current_state);
  bool last_step_moved = false; // (the latest move stage moved the particles)
  // (L4, dev/algorithms/optimisation.md) the best particle of every generation
  // at powers of 1 or more of the annealing variable, by the objective
  // incremental log weight / (the power's change): the annealed factors' sum
  // at power 1, from the weights already computed (maximise() turns it on)
  std::string best_power_variable;
  double best_previous_power = -arma::datum::inf;
  // (NS-H, smc.md V4) an extra estimator kept beside the run (nested
  // sampling, path sampling); termination_reads_record: the SMC termination's
  // score is the record's (remaining(eps)), not the schedule's change
  std::shared_ptr<SMCEstimatorRecord> estimator_record;
  bool termination_reads_record = false;
  // (dev/algorithms/smc.md OA1) every step's schedule value and conditional
  // ESS, for the result (the top-level run only: not copied, and NULL, so
  // nothing is paid, unless asked for)
  std::unique_ptr<ScheduleHistory> schedule_history;
  // (dev/algorithms/smc.md OA2a) this run's adaptor populations, recorded when
  // asked for (NULL otherwise); and another run's, given to the adaptors in
  // place of this run's (NULL otherwise; not owned), the recorded population
  // for the k-th adaptation being adaptation_map[k]. None is copied.
  std::unique_ptr<AdaptationRecord> adaptation_record;
  const AdaptationRecord* adaptation_source = NULL;
  std::vector<size_t> adaptation_map;
  size_t adaptation_calls = 0;
  // the SMC adaptors' update at a step: from this run's generation, or from
  // the recorded population (adaptation_source); records it if asked
  void adapt_moves(SMCOutput* current_state);
  // why the adaptors' populations cannot be recorded or replaced in this run
  // ("" if they can): parts of a step that depend on its own particles
  std::string adaptation_obstacle() const;
  // (DA2, mcmc-kernels.md DA) the surrogates of the moves' screens: evaluated
  // in the first generation (the only particles not made by the moves, which
  // keep them up to date); refused where the parameters change otherwise
  std::string surrogate_obstacle() const;
  void evaluate_surrogates(Particles &generation);
  // (DA2) surrogates annealed with the factor they approximate (surrogate s
  // = … for lik): at a new power, their values at the particles before the
  // moves (the power changes; the estimate does not)
  void update_annealed_surrogates(Particles &generation);
  // (DA5, mcmc-kernels.md DA-5a) surrogates fitted(lik, variables): refit
  // on the generation's values of lik before the moves, then evaluated again
  void refit_fitted_surrogates(Particles &generation);
  // (DA4) multifidelity(…, continuation = optimal(…, adapt = steps)): the
  // continuation probabilities chosen again before each step's moves
  void update_multifidelity_between_steps();
  // (DA4, abc.md DA4a) smc_adapt = pass(eps, A): the tolerance in the
  // schedule's parameters before the first generation is made (so that the
  // particles share it), then chosen by a pilot before each step's moves
  void prepare_screen_tolerance();
  void choose_screen_tolerance(Particles &generation, std::unique_ptr<Particles> &started);
  std::unique_ptr<HeldParameterUpdate> held_update;
  // (dev/algorithms/smc.md DC-a) the log evidence the run starts from (0;
  // the root of divide-and-conquer SMC: its children's), so that every
  // generation's written evidence is the tree's
  double starting_log_evidence = 0.0;
public:
  void set_starting_log_evidence(double value) { this->starting_log_evidence = value; }
  void set_estimator_record(SMCEstimatorRecord* record_in, bool termination_reads_record_in)
  { this->estimator_record.reset(record_in); this->termination_reads_record = termination_reads_record_in;
    // (NS-H) a record reads each particle's factor outputs: rich generations
    if (record_in != NULL) this->force_rich_generations = true; }
  const SMCEstimatorRecord* get_estimator_record() const { return this->estimator_record.get(); }
  // (at the end of a run: the caller may move out what the record holds)
  std::shared_ptr<SMCEstimatorRecord> take_estimator_record() { return std::move(this->estimator_record); }
  void record_schedule_history() { this->schedule_history.reset(new ScheduleHistory()); }
  const ScheduleHistory* get_schedule_history() const { return this->schedule_history.get(); }
  void record_adaptation() { this->adaptation_record.reset(new AdaptationRecord()); }
  AdaptationRecord* release_adaptation_record() { return this->adaptation_record.release(); }
  void replay_adaptation(const AdaptationRecord* source_in, const std::vector<size_t> &map_in)
  { this->adaptation_source = source_in; this->adaptation_map = map_in; }
  void set_track_best(const std::string &power_variable_in) { this->best_power_variable = power_variable_in; }
  double best_objective = -arma::datum::inf;
  Parameters best_parameters;
  // (ML, dev/algorithms/optimisation.md) SAEM (ML2) and the score step (ML1):
  // parameters held by the sequencer, updated from each generation after its
  // moves; the generations are not reweighted (NULL otherwise: no cost to
  // other runs)
  void set_held_update(HeldParameterUpdate* update_in, const Parameters &start_values, bool hold_sequence_at_end = false);
  const HeldParameterUpdate* get_held_update() const { return this->held_update.get(); }
protected:
  void track_best(const Particles &generation);
  // (dev/efficiency.md W4) the latest waste-free step's acceptance rate (the
  // fraction of its MCMC moves that changed the state), for the exchange
  // step; negative when the latest move stage was not a rich waste-free step
  double last_waste_free_acceptance = -1.0;
  // per-step records written to output.h5 with the output (write_step_records),
  // kept only until then: the esjd tuners' summaries (load_smc_tuning) and
  // the exchange step's (load_smc_inner_particles)
  struct TuningRecord { size_t step; size_t tuner; std::string variable; std::vector<std::string> names; std::vector<double> numbers; };
  struct ExchangeRecord { size_t step; size_t factor; double acceptance_rate; size_t before; size_t after; };
  std::vector<TuningRecord> tuning_records;
  std::vector<ExchangeRecord> exchange_records;
public:
  void write_step_records(HighFive::File &file);
protected:

  SMCOutput* specific_run();

  SMCOutput* specific_initialise_smc();
  void simulate_smc(SMCOutput* simulation);
  void evaluate_smc(SMCOutput* simulation);
  void evaluate_smcfixed_part_smc(SMCOutput* simulation);
  void evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation);
  
  // (C2520) the one loop of both, and its step's generation; the values held
  // for the run, or NULL
  void run_steps(SMCOutput* current_state, const Parameters* conditioned_on_parameters);
  // (C2760) one step: the first generation, or one resampled and moved
  void simulate_generation(SMCOutput* current_state, const Parameters* conditioned_on_parameters);
  bool weights_first_generation() const { return !this->chains_only && !this->held_update && !this->coupled_pairs; } // (C2900)
  void evaluate_smcfixed_part_of_first_generation(SMCOutput* current_state);

  void mcmc_move(SMCOutput* current_state);
  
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

  
  
  

  void make_copy(const SMCMCMCMove &another);

  // esjd tuning (dev/plan.md 3.19, C211): the kernels tuned (by instance
  // index) and their adaptors (inside this move's kernels), and each
  // particle's rows for the current move step (Particle::tuning points here;
  // N entries, kept in place, so the pointers stay valid)
  void prepare_tuning(SMCOutput* current_state, bool conditioned = false);
  // (L1) during a conditioned run's moves: the worker reads the particles' tunings
  bool tuning_in_worker = false;
public:
  ParticleTuning* tuning_of(size_t i);
  void score_tuning(size_t i, const Parameters &before, const Parameters &after);
  // (dev/engine.md SS-Q2, item 4) a plain conditional run (the reference
  // points evaluated by reference_backwards) replaces particle 0 by the
  // reference after each move step, so particle 0 is not moved
  bool skips_reference_move() const { return !this->reference.empty() && !this->reference_points_evaluated.empty(); }
protected:
public:
  // MCMC(…) runs its chains as one SMC move step: choose has no particles to
  // learn from there (C224)
  void set_chains_only(bool chains_only_in);
  // (unbiased MCMC, dev/algorithms/unbiased-mcmc.md UM-8.1) the chains are pairs
  // (particles 2i and 2i + 1: X and Y of pair i), each run as a lagged coupled
  // pair (MCMC::run_coupled_pair) to time length with the lag; the meeting
  // times, by pair, after the run
  // unmoved: the model's random variables that no move of the cycle changes
  // (from the language; empty when not known), refused at the start when a
  // pair's chains differ in one (they could never meet)
  void set_coupled_pairs(size_t length, size_t lag,
                         const std::vector<std::string> &unmoved = std::vector<std::string>(),
                         size_t cap = 0);
  // (UM-12) whether each pair met before the cap (all true without a cap)
  const std::vector<bool>& get_pairs_met() const;
  const std::vector<size_t>& get_meeting_times() const;
  // (dev/plan.md 3.21 (c2')) move the particles only at the steps where they
  // are resampled, as in SMC^2 (Chopin et al. 2013): at the other steps they
  // go to the next generation unmoved
  // (CS2b-2) a conditional run: nothing in it may depend on the population
  // (the reference is fixed first); slot 0 refreshed after each move
  void check_conditional_run(const std::string &who) const;
  void set_move_only_after_resampling(bool move_only_after_resampling_in)
  {
    this->move_only_after_resampling = move_only_after_resampling_in;
  }
  // (A2) the SMC of an annealed path (SMCPath): its moves may be a cycle's
  // own (linked into its symmetric scan), whose tuning is the caller's, so it
  // tunes nothing itself; the particle carries the caller's tuning
  void set_path_run(bool path_run_in) { this->path_run = path_run_in; }
  void link_kernel(const std::vector<const MCMC*> &moves);
  void set_caller_tuning(const ParticleTuning* tuning);
  // (dev/algorithms/conditional-smc.md CS2b-4) a conditional run whose
  // reference is made backwards from a point of the last generation, end:
  // the last generation's point is end, and each earlier one is the kernel
  // that made the generation after it, run at that generation's target from
  // the point after it (for a reversible kernel K_t the backward kernel of
  // the extended target, the time reversal of K_t, is K_t itself). One entry
  // per generation, holding `variable`.
  // (C2) estimated: factors whose outputs are estimates; their outputs at
  // end are the chain particle's (chain), replayed from its seeds, and each
  // reference point keeps its own (set_reference_estimates)
  std::vector<Parameters> reference_backwards(const Parameters &end, const std::string &variable,
                                              const Particle* chain = NULL,
                                              const std::vector<size_t> &estimated = std::vector<size_t>());
  // the run from the given first generation (points; points[0] the point of
  // the last generation the reference ends at, replaced by the reference's
  // first point), conditionally on that reference; returns `variable` at the
  // last generation's point drawn by the final weights. (C2) With estimated
  // factors: chain, the chain's particle (its estimates start the
  // reference), and chosen, given the chosen particle (with its estimates)
  arma::mat run_conditionally_from(std::vector<Parameters> &points, const std::string &variable,
                                   const Particle* chain = NULL,
                                   const std::vector<size_t> &estimated = std::vector<size_t>(),
                                   Particle* chosen = NULL);
  // (dev/efficiency.md W3) the variables of point i of a generation, rich or
  // flat (a waste-free run's last generation may be kept flat)
  Parameters point_of(const Particles &generation, size_t i) const;
  // (CS2b-4b) the (last) schedule variable and the schedule's last point
  const std::string& schedule_variable() const { return this->sequencer.variable_names.back(); }
  double final_schedule_point() const { return this->sequencer.schedules.back().back(); }
protected:
  bool path_run = false;
  // the proposals whose stores the particles make, from this SMC's MCMC
  void take_proposals(bool transform);
  bool chains_only = false;
  // (UM-8.1) NULL except for unbiased MCMC
  struct CoupledPairs
  {
    size_t length = 0;
    size_t lag = 1;
    std::vector<size_t> meeting_times;
    std::vector<std::string> unmoved;
    size_t cap = 0;
    std::vector<bool> met;
  };
  std::unique_ptr<CoupledPairs> coupled_pairs;
  bool move_only_after_resampling = false;
  void carry_generation(SMCOutput* current_state);
  std::vector<std::pair<int, ESJDAdaptor*>> tuners;
  bool tuners_found = false;
  std::vector<ParticleTuning> particle_tunings;

  // MCMC moves on flat generations (dev/plan.md 2.6a, G3). When every factor
  // can be restored from its adaptive summary, the moved generation is kept
  // as numbers: every stored chain state (as the per-particle MCMC outputs
  // would have stored them), each chain's final state and that state's
  // adaptive summary. A move then loads its ancestor into one reused
  // particle object (from the numbers, or by copy from a rich generation),
  // runs the chain in place and appends the results. The random numbers and
  // every value are those of the per-particle path (one chunk); chunks of
  // chunk_size particles use their own streams, as in importance sampling.
  bool can_move_flat() const;
  // (WP, dev/algorithms/smc.md) whether each particle is its chain's final
  // state, in the output and for the adaptors (not MCMC runs, waste-free or
  // coupled chains): then the chains store only their final states, and
  // mark_final_states has the writers trim chains that recorded more
  bool final_states_only() const;
  void mark_final_states(Particles &generation) const;
  // (CS2b-3) the conditions on the moves and factors of can_move_flat, which
  // waste-free moves need too (without its refusal of conditional runs)
  bool flat_move_conditions() const;
  // (dev/efficiency.md W0) why flat_move_conditions is false, for messages ("" if it is true)
  std::string flat_move_obstacle() const;
  bool can_simulate_flat() const;
  // (C2020) the first generation kept whole (rich), simulated and its
  // SMC-fixed parts evaluated in chunks of grain_size, each with its own
  // stream, in parallel when parallel = TRUE (the factors shared, or a copy
  // per group of chunks, as rich_chunk_mode says), when nothing between the
  // simulation and the SMC-fixed parts needs the whole generation
  bool can_simulate_rich_in_chunks() const;
  void simulate_rich_in_chunks(SMCOutput* current_state);
  // set when the first generation's SMC-fixed parts were evaluated with it
  bool smcfixed_done_in_chunks = false;
  const Index* get_weighting_index() const { return this->index.get(); }

  // The per-particle (rich) move path in chunks (dev/plan.md 2.6b, G5): 0
  // not possible (the worker's path), 1 the factors use no random numbers
  // (shared by all chunks), 2 they include inner algorithms (one copy per
  // group of chunks, each particle's inner runs drawing from a seed counter
  // set from its chunk's stream).
  int rich_chunk_mode() const;
  // (C2230) the moves may take the ancestors' factor variables
  bool hands_over_ancestors() const;
public:
  // an inner SMC of a factor: an outer algorithm may give each group of its
  // chunks a copy of it (see the definition for when)
  bool supports_parallel_copies() const;
  const MCMC* get_moves() const { return this->mcmc.get(); }
protected:
  // (UM-8.1) the pairs, in chunks of pairs with their own streams
  void move_coupled_pairs(Particles* next_particles,
                          Particles* current_particles);
  void move_rich_in_chunks(Particles* next_particles,
                           Particles* current_particles,
                           bool copies,
                           bool hand_over);
  void move_flat(Particles* next_particles,
                 Particles* current_particles);
  // (C5180) plain chains: the whole run, without SMC's steps; and what the
  // two share: the first generation, and the moves by whichever route applies
  void run_chains(SMCOutput* output);
  void make_first_generation(SMCOutput* current_state);
  void advance_chains(Particles* next_particles, Particles* current_particles, bool hand_over);
  void move_by_worker(Particles* next_particles, Particles* current_particles);
  // waste-free SMC (dev/plan.md 2.7): M ancestors, each run as a chain of
  // N/M states, all of them the next generation
  // (dev/efficiency.md W1) the chains of a waste-free step, shared by the
  // flat and rich waste-free moves: M chains of P states, chain m from
  // ancestors[m] (rows m*P + s of the next generation), B chains per chunk
  // in K chunks with a stream each; in a conditional run, chain 0's states
  // up to the reference point
  struct WasteFreeChains
  {
    size_t M = 0, P = 0, B = 0, K = 0;
    std::vector<size_t> ancestors;
    const std::vector<Particle>* reference_chain = NULL;
    std::vector<RandomNumberGenerator> streams;
  };
  WasteFreeChains plan_waste_free_chains(Particles* next_particles, Particles* current_particles, size_t generation) const;
  void finish_waste_free_step(Particles* next_particles);
  // (dev/efficiency.md W2) the waste-free move on rich generations, for
  // factors a flat generation cannot keep (those changed by a parameter
  // sequence); rich_waste_free_obstacle says why it cannot run ("" if it can)
  void move_waste_free_rich(Particles* next_particles,
                            Particles* current_particles,
                            size_t generation = 0);
  std::string rich_waste_free_obstacle() const;
  // the waste-free step: flat when the flat move applies, else rich (owner,
  // 2026-11-29: "Flat where it applies"); who names the setting in messages
  void waste_free_step(Particles* next_particles, Particles* current_particles, size_t generation,
                       bool flat_possible, const std::string &who);
  // generation: the new generation's index (for a conditional run's reference chain)
  void move_waste_free(Particles* next_particles,
                       Particles* current_particles,
                       size_t generation = 0);
  // (CS2b-3) a conditional run with waste-free chains: at each generation
  // g >= 1, chain 0's states up to the reference point (entry 0 the ancestor,
  // the previous generation's reference point), and the reference point's row
  std::vector<std::vector<Particle>> reference_chain_states;
  // (dev/engine.md SS-Q2) a conditional run's reference points, each
  // evaluated at its generation's target by reference_backwards (index g:
  // generation g; empty unless the run is plain: no waste-free chains, no
  // estimated factors), so that the forward run copies their factor values
  // instead of evaluating the points again
  std::vector<Particle> reference_points_evaluated;
  std::vector<size_t> reference_rows;
  void restore_particle(Particle &particle,
                        const Particles &generation,
                        size_t row,
                        const Parameters &restore_parameters) const;
  
  // Stored here.
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<MCMC> mcmc;
  
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<Index> index;

  // Factors in the full target but not in index (they cancel in the SMC
  // weights, so the SMC never evaluates them). Evaluated before each MCMC run
  // so the moves' cached denominators are valid. Owned; may be NULL.
  std::unique_ptr<Index> cancelled_index;

  bool mcmc_at_last_step;

};
}

#endif
