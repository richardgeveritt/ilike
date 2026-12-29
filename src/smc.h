#ifndef SMC_H
#define SMC_H

#include "resampling_scheme.h"
#include "hooks.h"
#include <functional>
#include <RcppArmadillo.h>
using namespace Rcpp;

#include "likelihood_estimator.h"
#include "particles.h"
#include "distributions.h"
#include "parameters.h"
#include "sequencer.h"
#include "ilike_header.h"
#include "ilike_hdf5_utils.h"
#include "annealed_path.h"
#include <memory>

namespace ilike
{
struct CoupledCategoricalDraws;

class SMCOutput;
class SMCWorker;
class SequentialSMCWorker;
class SMCCriterion;
class MCMC;
class MoveOutput;
class ParticleSimulator;
class IndependentProposalKernel;
struct ParticleTuning;

class SMC : public LikelihoodEstimator
{
public:
  // (C5240) for a run of its own: the variables of its sequence that must not be
  // the model's (own_sequence_names), checked at its trial draw
  void set_sequence_names(const std::vector<std::string> &names) { this->sequence_names = names; }
protected:
  std::vector<std::string> sequence_names;
public:
  bool is_estimate() const { return true; } // (dev/plan.md 3.21 (c3))
  bool gives_gradient() const { return false; } // (C2990)
  // (dev/algorithms/smc.md MIS-1) the importance proposal the first
  // generation is drawn from, or NULL (for the results of a mixture)
  const IndependentProposalKernel* get_importance_proposal() const;
  // (MIS-5) a new importance proposal (owned from now on) between runs
  void replace_importance_proposal(const IndependentProposalKernel* proposal_in);
  // (C2520) the names of the variables the first generation's proposal draws
  // (none known: given points); one draw is made, from a generator of its own
  std::vector<std::string> variables_drawn_by_proposal(const Parameters &conditioned_on_parameters) const;
  // (C3) its runs follow an outer algorithm's targets (an inner estimator
  // reweighted, or advanced, at each of the caller's targets)
  virtual bool follows_caller() const { return false; }


  void set_write_factor_output(bool write_factor_output_in) { this->write_factor_output = write_factor_output_in; }
  // (IF4, C421) the variables written to the results (store = c(...); empty:
  // all). Only the writing of a top-level run reads it: paths, nested output
  // and moves use every variable.
  void set_stored_variables(const std::vector<std::string> &stored_variables_in) { this->stored_variables = stored_variables_in; }
  // the variables written and their sizes (all, or the chosen ones, in the run's order)
  void written_variables(std::vector<std::string> &names, std::vector<size_t> &sizes) const;
  // (dev/plan.md 3.21 (c5)) whether this SMC's output will be written; its
  // factors' estimators are told whether theirs will (written, and factor
  // outputs written)
  void set_outputs_written(bool written);
  void set_compact_stored_output(bool compact_stored_output_in) { this->compact_stored_output = compact_stored_output_in; }
  // (dev/algorithms/active-subspaces.md AS6, C433) a nested run that follows
  // the caller's sequence and writes its output (see the member)
  void set_written_while_following(bool written_in) { this->written_while_following = written_in; }
  bool is_written_while_following() const { return this->written_while_following; }
  void set_chunk_size(size_t chunk_size_in) { this->chunk_size = chunk_size_in; }
  size_t get_chunk_size() const { return this->chunk_size; }
  void set_force_rich_generations(bool force_rich_generations_in) { this->force_rich_generations = force_rich_generations_in; }
  void set_number_of_threads(size_t number_of_threads_in) { this->number_of_threads = number_of_threads_in; }
  void set_show_progress(bool show_progress_in, bool progress_counts_iterations_in)
  {
    this->show_progress = show_progress_in;
    this->progress_counts_iterations = progress_counts_iterations_in;
  }
  void set_waste_free_chains(size_t waste_free_chains_in) { this->waste_free_chains = waste_free_chains_in; }
  size_t get_waste_free_chains() const { return this->waste_free_chains; }
  // (C2320) the number of waste-free chains moved together, 0 for chunk_size
  void set_waste_free_chunk_size(size_t chunk_size_in) { this->waste_free_chunk_size = chunk_size_in; }
  // (dev/plan.md 3.22 U4) the particles the next run starts from (as many as
  // the number of particles; used once). With from_first_target they are
  // draws from the first target, so the first weights are its ratio to the
  // next target (an annealed path from given states: exchange, SAV/MAV).
  void set_initial_particles(const std::vector<Parameters> &points, bool from_first_target);
  void set_start_leaves_out(const std::vector<size_t> &factors_in) { this->start_leaves_out = factors_in; }
  // (RL2, continue_SMC) the stored run's prequential term losses of factor f
  // (from 0), one row per given particle, put back before the first evaluation
  void set_initial_terms(size_t factor, const arma::mat &terms) { this->initial_terms[factor] = terms; }
  // (generalised-bayes.md GB4-R) and each particle's draw seed of a forecast's
  // rows (two columns: its high and low 32 bits; NaN when not kept)
  void set_initial_row_seeds(size_t factor, const arma::mat &seeds) { this->initial_row_seeds[factor] = seeds; }
  void set_initial_row_gradients(size_t factor, const arma::mat &gradients) { this->initial_row_gradients[factor] = gradients; }
  // (smc2.md CF, continue_SMC) a filter factor f (from 0) that follows the data
  // sequence, at the stored run's end: each given particle's filter, restored
  // before the first evaluation. For a particle filter: points (one column
  // per filter particle, particle i's N columns from i N), their log weights,
  // and the estimates (one per particle); a Kalman filter keeps nothing (it
  // is run again through the committed observations); an ensemble Kalman
  // filter: its members' states as points, with equal weights
  struct StoredFilters
  {
    arma::mat points;
    arma::colvec log_weights;
    arma::colvec log_likelihoods;
    arma::colvec committed_log_likelihoods;
    size_t committed = 0;
  };
  void set_initial_filters(size_t factor, const StoredFilters &stored);
  // (generalised-bayes.md GB-16, continue_SMC) a simulation-based factor f
  // (from 0) with store_output = TRUE, at the stored run's end: each given
  // particle's simulations (one row per particle: its simulations one after
  // another, `rows` of them) and a generator's noise (or none), put back
  // before the first evaluation. (The values in the stored run's factor file
  // are from each particle's last full evaluation, which for a generation
  // reweighted and not moved is an earlier target's, so they are no check.)
  struct StoredSimulations
  {
    arma::mat simulations;
    arma::mat noise;
    size_t rows = 0;
    std::vector<arma::uword> variable_sizes; // (the variables' sizes in a simulation, when the file gives them)
    // (generalised-bayes.md GB-19 S3b4) a scoring rule with covariates: the
    // stored simulations are of the old rows only, so the particles draw new
    // ones of all the rows and are weighted by the exchange of the two
    bool exchange = false;
    // (GB-16b) or, from a factor that kept no simulations, each particle's
    // stored estimate at the start target, the exchange's reference
    arma::colvec reference;
  };
  void set_initial_simulations(size_t factor, const StoredSimulations &stored) { this->initial_simulations[factor] = stored; }
  // (GB-16) the factors are told when the final generation is written
  void set_factors_writing_final_generation(bool final_in);
  // (GB-16) a nested run that writes a flat record per caller's point (an
  // ABC likelihood's importance sampler) instead of its generations
  virtual bool writes_flat_records() const { return false; }
  virtual void buffer_flat_record(SMCOutput &output, const std::string &directory_name) {}
  virtual void flush_flat_records() {}
  const std::map<size_t, double> &get_restored_shifts() const { return this->restored_shifts; }
  // (dev/plan.md 3.22 U4) an annealed path: parameters moved with the last
  // schedule variable, from start to end
  void set_path(const std::vector<std::string> &names, const Parameters &start, const Parameters &end, bool geometric = false)
  {
    this->sequencer.set_path(names, start, end, geometric);
  }
  // (dev/algorithms/conditional-smc.md CS2) a conditional run (conditional
  // SMC, Andrieu, Doucet & Holenstein 2010): generation t's particle 0 is set
  // to reference[t] (the variables it holds) after the generation is made,
  // and resampling keeps particle 0's ancestor at 0 (the others drawn
  // multinomially). An empty reference: an ordinary run.
  void set_reference(const std::vector<Parameters> &reference_in) { this->reference = reference_in; }
  void clear_reference()
  {
    this->reference.clear();
    this->reference_estimates.clear();
    this->reference_estimated_factors.clear();
  }
  // (dev/algorithms/conditional-smc.md C2) and the reference's estimates:
  // at generation t particle 0 also takes the outputs of these factors from
  // reference_estimates[t] (a particle of this run's factors), so that each
  // reference point keeps its own estimate (the same random numbers) instead
  // of the factors being evaluated again at it
  void set_reference_estimates(const std::vector<Particle> &particles, const std::vector<size_t> &factors)
  {
    this->refuse_seed_partners(factors, "a conditional run's reference keeping its own estimates");
    this->reference_estimates = particles;
    this->reference_estimated_factors = factors;
  }
  // (C4) a run from given points (set_initial_particles) whose first point
  // takes these factors' estimates from source (a particle of another copy of
  // the factors: drawn again from their seeds), before its first weights: an
  // annealed move's path starting from the chain's state with its estimates
  // (C362, C363: bugs found 2026-11-30) when the factors include an
  // estimate, they draw from a generator and seed counter of their own
  // (members of this SMC), seeded from a mix of the run's counter at each
  // setup. A worker seeds a step's stream from the run's counter and advances
  // it only after the step, so with the run's own counter the first estimate
  // drawn in the step seeded its stream with the same value: its random
  // numbers were those that drew the proposal and its uniform (or the
  // particle), a bias that falls with the number of particles (one particle:
  // an annealed path, the evidence 4 standard errors low). Runs without
  // estimates are unchanged (exact factors draw nothing).
  void separate_factor_random_numbers();
  // where the factors draw from: their own generator and counter when
  // separated, the run's otherwise (for helpers that redirect them for a
  // while and put them back)
  RandomNumberGenerator* factor_rng_pointer();
  size_t* factor_seed_pointer();
  // (C368, dev/algorithms/conditional-smc.md C4 case B) the factors whose
  // estimates are drawn again from their own seeds when these variables
  // change (an annealed path's estimates reading the moved variables): set on
  // the first generation's particles, and so on every particle made from them
  void set_redraw(const std::vector<size_t> &factors, const std::vector<std::string> &variables)
  {
    this->refuse_seed_partners(factors, "estimates drawn again when the variables they read change");
    this->redraw_factors = factors;
    this->redraw_variables = variables;
  }
  // (C373) annealed reversible jump: the mapped-back factors' estimates
  // drawn again from other's (NULL clears them)
  void give_jump_templates(const Particle* other, const std::string &who);
  void set_initial_estimates(const Particle* source, const std::vector<size_t> &factors)
  {
    this->refuse_seed_partners(factors, "a path started from a chain's state with its estimates");
    this->initial_estimates_source = source;
    this->initial_estimated_factors = factors;
  }
  // (CS5) ancestor sampling (Lindsten, Jordan & Schön 2014, PGAS): at each
  // resampling of a conditional run, particle 0's ancestor drawn by weight
  // times the backward density to the reference's next state
  void set_ancestor_sampling(bool ancestor_sampling_in) { this->ancestor_sampling = ancestor_sampling_in; }
  // (C366) the resampling scheme (resampling_scheme.h): stratified unless
  // given; with ancestor sampling, multinomial unless given (another is
  // refused there). `given` records that the user chose it.
  void set_resampling_scheme(ResamplingScheme scheme_in, bool given = true)
  {
    this->resampling_scheme = scheme_in;
    this->resampling_scheme_given = given;
    this->sequencer.set_criterion_resampling_scheme(scheme_in); // (DA4)
  }
  // (P7 stage 3) smoothing = pareto: each generation's weights are Pareto
  // smoothed before the evidence, the normalised weights and resampling are
  // found from them (so the evidence is biased); off unless asked for
  // when (Tan, Walker & Everitt's adaptive variants): 0 at every step; 1
  // only at the steps that resample (aPS-SMC); 2 only at those that do not
  // (aPS-SIS/SMC). For 1 and 2 the resampling rule is applied to the raw
  // weights first, and the generation keeps the decision for resample().
  // 3: a smoothed copy for the adaptors only (use = adaptation)
  void set_pareto_smoothing(bool smoothing_in, int when_in = 0)
  {
    this->pareto_smoothing = smoothing_in;
    this->pareto_smoothing_when = when_in;
  }
  bool is_pareto_smoothing() const { return this->pareto_smoothing; }
  // (smoothing = pareto(above = a)) smooth a generation only when its raw
  // k-hat is at least a (-inf: always)
  void set_pareto_smoothing_above(double above_in) { this->pareto_smoothing_above = above_in; }
  double get_pareto_smoothing_above() const { return this->pareto_smoothing_above; }
  int get_pareto_smoothing_when() const { return this->pareto_smoothing_when; }
  // whether resample() would resample this generation by the run's rule
  bool wants_resampling(const Particles &generation) const;
  // (UM-8.6) record or follow the conditional run's ancestor draws (not owned; NULL: none)
  void set_coupled_draws(CoupledCategoricalDraws* draws_in) { this->coupled_draws = draws_in; }
  ResamplingScheme get_resampling_scheme() const { return this->resampling_scheme; }
  // (C3730) this sampler's runs are held by a chain in which conditional_smc
  // runs it conditionally too: its other runs (PMMH's proposals) then resample
  // as the conditional ones do. The extended target that both moves share has
  // the scheme in it, so with two schemes neither would keep the other's.
  void set_run_conditionally_too(bool too_in) { this->run_conditionally_too = too_in; }
  bool is_run_conditionally_too() const { return this->run_conditionally_too; }
  bool is_resampling_scheme_given() const { return this->resampling_scheme_given; }
  bool is_conditional() const { return !this->reference.empty(); }
  // the log density of moving from `current` (generation t) to `next`
  // (generation t + 1), for backward sampling of a stored run's path; only
  // algorithms with such a density (a particle filter's transition model)
  virtual bool has_backward_density() const { return false; }
  virtual double log_backward_density(const Particle &next, const Particle &current) const
  {
    ilike::stop("Backward sampling needs the density of the algorithm's moves between generations, which this algorithm does not have.");
  }
  // the schedule (time, index, data) of generation g, under which the moves
  // into generation g are evaluated: set before log_backward_density(next at
  // g, current at g - 1). The particles hold the schedule variables by
  // pointer to get_schedule_parameters(), so after a run they all see its
  // last time unless this is called (a particle filter's transition may read
  // the time or the data). Nothing for algorithms without such a schedule.
  virtual void set_generation_context(size_t g) {}
  // (CS2b-2) refuses (with `who` in the message) what this algorithm cannot
  // do in a conditional run, whose reference is fixed before the run
  virtual void check_conditional_run(const std::string &who) const
  {
    ilike::stop(who + ": this algorithm cannot be run conditionally on a reference.");
  }
  const Parameters& get_schedule_parameters() const { return this->sequencer.schedule_parameters; }
  // (CS4) a variable of the caller that this algorithm's own points hold
  // under the same name (pf(…, path = x): the inner state x; integrate u with
  // is(…, keep = true): u): the caller's value is removed from the
  // parameters it is given, which would otherwise fix it in every point
  void set_hidden_variable(const std::string &variable_in) { this->hidden_variables = std::vector<std::string>{variable_in}; }
  // ((B3) a path of several state variables: pf(…, path = [x, v]))
  void set_hidden_variables(const std::vector<std::string> &variables_in) { this->hidden_variables = variables_in; }
  // (2026-12-19) an inner model's state variables: a caller's variable of the
  // same name is removed from the parameters it gives (it collided with the
  // state: "parameter x is fixed"); unlike hidden_variables, never drawn
  // when missing
  void set_inner_states(const std::vector<std::string> &variables_in) { this->inner_states = variables_in; }
  // (dev/algorithms/conditional-smc.md B2) a chain started without that
  // variable: a run at the chain's parameters, and from it a filter's path
  // (by the final weights and the ancestors) or the last generation's point
  bool has_missing(const Parameters &parameters) const
  {
    for (const std::string &v : this->hidden_variables)
      if (parameters.find_vector(v) == NULL)
        return true;
    return false;
  }
  double draw_missing(RandomNumberGenerator &rng, Parameters &parameters, bool weighted);
  const Parameters& visible(const Parameters &parameters, Parameters &storage) const
  {
    bool any = false;
    for (const std::string &v : this->hidden_variables)
      any = any || (parameters.find_vector(v) != NULL);
    for (const std::string &v : this->inner_states)
      any = any || (parameters.find_vector(v) != NULL);
    if (!any)
      return parameters;
    storage = parameters;
    for (const std::string &v : this->hidden_variables)
      if (storage.find_vector(v) != NULL)
        storage.erase_variable(v);
    for (const std::string &v : this->inner_states)
      if (storage.find_vector(v) != NULL)
        storage.erase_variable(v);
    return storage;
  }
  // generations kept by a run (at least all of them, for a path through a run)
  void set_lag(size_t lag_in) { this->lag = lag_in; this->lag_proposed = lag_in; }
  size_t get_number_of_particles() const { return this->number_of_particles; }
  // (DA3) one random-number stream per point (from the run's seed plus the
  // point's number), in whole generations: two runs paired by common seeds
  // then draw the same numbers point by point, whatever each point uses
  void use_per_point_streams()
  {
    this->per_point_streams = true;
    this->force_rich_generations = true;
  }
  bool has_per_point_streams() const { return this->per_point_streams; }
  // (DA4, abc.md Q-ABC3) the first generation from A points drawn from the
  // importance proposal, their factors evaluated, each copied N/A times (0:
  // N independent points)
  void set_initial_points(size_t points_in)
  {
    if ((points_in > 0) && ((this->number_of_particles % points_in) != 0))
      ilike::stop("initial_points must divide the number of particles.");
    this->initial_points = points_in;
  }
  size_t get_initial_points() const { return this->initial_points; }
  bool runs_in_parallel() const { return this->parallel; }
  // (DA3) a factor paired by common seeds (sbi(…, seeds = s)) cannot have its
  // estimate drawn again from its own seeds alone: refused (what: the feature)
  void refuse_seed_partners(const std::vector<size_t> &factors, const std::string &what) const;
  // (CS2b-2) a lag that keeps every generation of a run (SMCOutput's
  // trimming compares it with the number made)
  static constexpr size_t all_generations = 1000000;
  // parallel = TRUE was asked for but some step ran sequentially (G4)
  bool parallel_was_refused() const { return this->parallel_refused; }
  // The index over which this SMC weights (for repointing a flat
  // generation's summaries to it, G5); NULL if none.
  virtual const Index* get_weighting_index() const { return NULL; }
  // True if, as an estimator inside a factor, this SMC reweights its single
  // generation at a target set by the caller each time (the importance
  // sampler of an ABC likelihood with a tolerance sequence, C62); then its
  // output's adaptive summary is that generation's summaries (G2/G5).
  virtual bool reweights_at_caller_target() const { return false; }
  // (dev/plan.md 3.21 (c2)) an inner SMC following the caller's target:
  // the random part of its step, at the caller's move stage
  virtual void advance_at_caller_target_smc(SMCOutput *current_state, const Parameters &conditioned_on_parameters) {}
  
  SMC();
  SMC(RandomNumberGenerator* rng_in,
      size_t* seed_in,
      Data* data_in,
      const Parameters &algorithm_parameters_in,
      size_t number_of_particles_in,
      size_t lag_in,
      size_t lag_proposed_in,
      const std::vector<const ProposalKernel*> proposals_in,
      //SummaryStatisticsPtr summary_statistics_in,
      double resampling_desired_ess_in,
      //EvaluateLogDistributionPtr evaluate_log_proposal_in,
      bool proposal_is_evaluated_in,
      bool smcfixed_flag_in,
      bool sequencer_limit_is_fixed_in,
      bool transform_proposed_particles,
      const std::string &results_name_in);
  
  SMC(RandomNumberGenerator* rng_in,
      size_t* seed_in,
      Data* data_in,
      const Parameters &algorithm_parameters_in,
      size_t number_of_particles_in,
      size_t lag_in,
      size_t lag_proposed_in,
      const std::vector<const ProposalKernel*> proposals_in,
      //SummaryStatisticsPtr summary_statistics_in,
      SMCCriterion* adaptive_resampling_method_in,
      //EvaluateLogDistributionPtr evaluate_log_proposal_in,
      bool proposal_is_evaluated_in,
      bool smcfixed_flag_in,
      bool sequencer_limit_is_fixed_in,
      bool transform_proposed_particles,
      const std::string &results_name_in);

  virtual ~SMC();
  
  SMC(const SMC &another);
  void operator=(const SMC &another);
  virtual SMC* smc_duplicate() const=0;
  
  SMCOutput* run();
  SMCOutput* run(const Parameters &conditioned_on_parameters);
  
  SMCOutput* run(const std::string &directory_name);
  SMCOutput* run(const std::string &directory_name,
                 const Parameters &conditioned_on_parameters);
  
  LikelihoodEstimatorOutput* initialise();
  LikelihoodEstimatorOutput* initialise(const Parameters &conditioned_on_parameters);
  
  void setup();
  void setup(const Parameters &parameters);
  void setup_variables();
  void setup_variables(const Parameters &parameters);
  
  void resample(SMCOutput* current_state);
  // (dev/plan.md 3.22 U9 R3c, C307) correlated = crank_nicolson(sd) in a
  // particle filter: its standard normals stored in the output and moved
  // all at once by a proposal; resampling then systematic, at every step, on
  // sorted particles (correlated_resample). 0: off (every other run).
  double crank_nicolson_sd = 0.0;
  // (dev/algorithms/state-space.md QM-S) random_numbers = rqmc in a particle
  // filter (sequential quasi-Monte Carlo, Gerber & Chopin): the same sorted
  // resampling and slot-by-slot moves, its uniforms and normals from a
  // randomised quasi-random point set per step. 0: off; else the scrambling
  // (RQMCPoints::owen or shift).
  int random_numbers = 0;
  bool sorted_resampling() const { return (this->crank_nicolson_sd > 0.0) || (this->random_numbers != 0); }
  std::string sorted_resampling_name() const
  {
    return (this->random_numbers != 0) ? "random_numbers = rqmc" : "correlated = crank_nicolson(...)";
  }
  virtual void correlated_resample(SMCOutput* current_state)
  {
    ilike::stop(this->sorted_resampling_name() + " is available only in a particle filter.");
  }
  
  virtual MoveOutput* move(RandomNumberGenerator &rng,
                           const Particle &particle) const=0;
  // (C2230) as move, from a particle the caller no longer needs: a sampler
  // whose moves start from a copy of the particle can start from it instead
  virtual MoveOutput* move_from(RandomNumberGenerator &rng,
                                Particle &&start) const { return this->move(rng, start); }

  // (L1, dev/algorithms/optimisation.md) the tuning of particle i for the
  // sequential worker's moves (esjd in a run given conditioned parameters:
  // an inner SMC), and the score of its jump; none by default
  virtual struct ParticleTuning* tuning_of(size_t i) { return NULL; }
  virtual void score_tuning(size_t i, const Parameters &before, const Parameters &after) {}
  // (dev/engine.md SS-Q2, item 4) whether the sequential worker leaves
  // particle 0 unmoved: a conditional run that replaces it by the reference
  // point after the moves; false by default
  virtual bool skips_reference_move() const { return false; }

  // Reuse of the objects of dropped generations (Stage 3 (a)): if true, the
  // output gives a dropped generation's objects to the next one, and the
  // worker calls move_reusing with one of them. move_reusing must return the
  // same as move(rng, particle), using spare (or deleting it).
  virtual bool reuses_particle_objects() const { return false; }
  virtual MoveOutput* move_reusing(RandomNumberGenerator &rng,
                                   const Particle &particle,
                                   MoveOutput* spare) const;

  // (C2840, C3190; AL-1) the objects of a dropped run (inside an MCMC move: a
  // rejected proposal's, or an accepted one's predecessor), kept by its
  // sampler for its next runs instead of being freed: given by the run's
  // output (SMCOutput::give_objects_for_reuse, compact) with its latest
  // generation and, if it still holds its objects, the one before; taken by a
  // new run's first generation (dropped_points) and, for a sampler that keeps
  // dropped chains, by its second generation's moves (dropped_chains)
  void keep_dropped_generations(std::vector<std::unique_ptr<MoveOutput>> &latest,
                                std::vector<std::unique_ptr<MoveOutput>> *previous);
  void offer_first_generation_spares(Particles &generation);
  void offer_second_generation_spares(Particles &generation);
  // whether a dropped run's chain objects are kept for a new run's second
  // generation: a sampler whose moves run in them (SMC with MCMC moves); a
  // particle filter's later steps are made in its own circulating store
  virtual bool keeps_dropped_chains() const { return false; }

  virtual void weight_for_adapting_sequence(const Index* index,
                                            Particles &current_particles)=0;



protected:

  // Weighting at a trial target from adaptive summaries (dev/plan.md 2.6a,
  // G2): the incremental log weights of current_particles at the sequencer's
  // current schedule parameters, computed from the generation's summaries
  // when every factor of the index has one (otherwise the worker's rich
  // pass, as before). The weights are bit-for-bit those of the rich pass
  // (same expressions, same order of summation); only the particles' cached
  // factor values are not touched, so after the target has been chosen,
  // finish_weighting_from_summaries brings them to the state the rich passes
  // would have left them in (one rich pass at the last trial's values).
  // A generation simulated from the proposal in chunks and kept flat
  // (dev/plan.md 2.6a G1/G2, 2.6b G5; formerly ImportanceSampler's): each
  // point simulated, its smcfixed part over `index` evaluated, then either
  // its weight at the fixed target or its adaptive summary kept; its
  // variables (and factor records) kept if keep_points.
  void simulate_generation_in_chunks(SMCOutput *current_state,
                                     const Parameters* conditioned_on_parameters,
                                     bool summarise,
                                     const Index* index,
                                     bool keep_points);

  void weight_from_summaries_if_possible(const Index* index,
                                         Particles &current_particles);
  void finish_weighting_from_summaries(const Index* index,
                                       Particles &current_particles);
  
  void specific_change_data(Data* new_data);
  
  friend SequentialSMCWorker;
  
  bool proposal_is_evaluated;
  
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<ParticleSimulator> particle_simulator;
  
  virtual SMCOutput* specific_run()=0;
  
  void simulate_first_generation(SMCOutput* simulation, const Parameters* conditioned_on_parameters); // (C2760)
  void simulate_proposal(SMCOutput* simulation);
  void finish_initial_particles(Particles &particles);
  void complete_first_generation(Particles &generation);

public:
  // (L1, dev/algorithms/unnormalised.md) a latent unnormalised field's
  // simulator: MCMC chains start each such field from it, at the chain's
  // starting parameters (an exact draw, or `sweeps` sweeps from the base
  // measure's draw), unless the starting values give the field
  struct FieldStart
  {
    std::string variable;
    UnnormalisedExactFunctionPtr exact = NULL;
    UnnormalisedSweepFunctionPtr sweep = NULL;
    size_t sweeps = 100;
  };
  void set_field_starts(const std::vector<FieldStart> &starts_in) { this->field_starts = starts_in; }
protected:
  std::vector<FieldStart> field_starts;
  void start_fields(Particles &generation, const std::vector<std::vector<bool>> &given);
  
  virtual SMCOutput* specific_run(const Parameters &conditioned_on_parameters)=0;

  // (C2900) whether the first generation's points are weighted (not so the
  // starting points of chains, or of saem's and pgd's populations)
  virtual bool weights_first_generation() const { return true; }
  
  void simulate_proposal(SMCOutput* simulation,
                         const Parameters &conditioned_on_parameters);
  
  // Do what needs to be done for each particlar type of SMC (might iterate, might not).
  SMCOutput* initialise_smc();
  virtual SMCOutput* specific_initialise_smc()=0;
  virtual void simulate_smc(SMCOutput* simulation)=0;

  // (dev/plan.md 3.21) simulate as simulate_smc(simulation, parameters), but
  // stop as soon as the estimate is known to be below threshold (true: it
  // stopped, and the simulation is not usable); by default no early stop
  virtual bool simulate_smc_with_threshold(SMCOutput* simulation,
                                           const Parameters &conditioned_on_parameters,
                                           double threshold);
  // checked after each chunk of a sequential chunked generation: true stops it
  std::function<bool(Particles &generation, size_t points_done)> chunk_stop;
  // simulate and evaluate with the threshold (below: stopped early); by
  // default simulate_smc_with_threshold, then a full evaluation
  virtual double run_with_threshold(SMCOutput* simulation,
                                    const Parameters &conditioned_on_parameters,
                                    double threshold,
                                    bool &below);
  bool chunk_stopped = false;
  virtual void evaluate_smc(SMCOutput* simulation)=0;
  virtual void evaluate_smcfixed_part_smc(SMCOutput* simulation)=0;
  virtual void evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation)=0;
  
  SMCOutput* initialise_smc(const Parameters &parameters);
  virtual SMCOutput* specific_initialise_smc(const Parameters &parameters)=0;
  virtual void simulate_smc(SMCOutput* simulation,
                            const Parameters &parameters)=0;
  virtual void evaluate_smc(SMCOutput* simulation,
                            const Parameters &parameters)=0;
  virtual void evaluate_smcfixed_part_smc(SMCOutput* simulation,
                                          const Parameters &parameters)=0;
  virtual void evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation,
                                                            const Parameters &parameters)=0;
  
  
  
  void setup_default_ancestor_variables();

  // (CS2) particle 0 of a generation set to the reference at generation t
  // (initial: the first generation, whose proposal density it caches)
  std::vector<Parameters> reference;
  std::vector<Particle> reference_estimates;
  std::vector<size_t> reference_estimated_factors;
  const Particle* initial_estimates_source = NULL; // (C4, not owned)
  // (C363) the factors' own generator and seed counter, when they include an estimate
  RandomNumberGenerator separate_factor_rng;
  size_t separate_factor_seed = 0;
  bool factors_separated = false;
  std::vector<size_t> initial_estimated_factors;
  std::vector<size_t> redraw_factors;
  std::vector<std::string> redraw_variables;
  void install_reference(Particles &generation, size_t t, bool initial);
  std::vector<std::string> hidden_variables;
  std::vector<std::string> inner_states;
  void conditional_resample(Particles &generation, size_t g);
  bool ancestor_sampling = false;
  ResamplingScheme resampling_scheme = ResamplingScheme::stratified;
  // (unbiased MCMC, unbiased-mcmc.md UM-8.6) a coupled conditional run's
  // record of its categorical draws (not owned; NULL for every other run)
  CoupledCategoricalDraws* coupled_draws = NULL;
  bool resampling_scheme_given = false;
  bool run_conditionally_too = false;
  bool pareto_smoothing = false;
  int pareto_smoothing_when = 0;
  double pareto_smoothing_above = -arma::datum::inf;
  ResamplingScheme conditional_scheme() const;

  void make_copy(const SMC &another);

  // (C2840, C3190) at most one generation each, for this sampler object (each
  // thread's copy has its own); never copied (made with this object's factors)
  std::vector<std::unique_ptr<MoveOutput>> dropped_points;
  std::vector<std::unique_ptr<MoveOutput>> dropped_chains;

  friend SMCWorker;
  friend SMCOutput;
  // Stored here.
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<SMCWorker> the_worker;
  // Stored here.
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<SMCCriterion> resampling_criterion;
  
  // Stored here.
  //Transform* transform;
  //bool store_raw;
  //bool store_transformed;
  
  Sequencer sequencer;
  // not stored here
  //Parameters* sequencer_parameters;
  bool sequencer_limit_is_fixed;
  size_t number_of_particles;
  size_t lag;
  size_t lag_proposed;

  bool proposed_particles_inputted;
  std::vector<Parameters> initial_particles; // not needed, unless initial values provided
  arma::colvec log_probabilities_of_initial_values;
  bool initial_particles_once = false;      // (U4: set_initial_particles, for the next run only)
  bool initial_from_first_target = false;
  // (C3720) the factors that the
  // distribution of given starting points leaves out: a conditional sampler
  // along a parameter draws them from u's own distribution, not from the
  // first target, whose other factors reading u these are
  std::vector<size_t> start_leaves_out;
  // the log density that a given starting point was drawn from (up to a
  // constant), for its first weight, at the schedule's first point
  double evaluate_start(Particle &particle, const Index* index) const;
  std::map<size_t, arma::mat> initial_terms; // (RL2)
  std::map<size_t, arma::mat> initial_row_seeds; // (GB4-R)
  std::map<size_t, arma::mat> initial_row_gradients; // (GB4-R)
  std::map<size_t, StoredFilters> initial_filters; // (smc2.md CF)
  std::map<size_t, StoredSimulations> initial_simulations; // (GB-16)
  std::map<size_t, double> restored_shifts; // (GB-16) per restored factor: its values' common shift from the stored ones
  // (CS2b-4) the current run's first generation was given (set_initial_particles),
  // and from the first target: install_reference then evaluates particle 0 as
  // finish_initial_particles evaluated the given points, not by the proposal
  bool run_started_from_given = false;
  bool run_started_from_first_target = false;
  
  std::vector<std::string> vector_variables;
  std::vector<std::string> any_variables;
  
  std::vector<size_t> vector_variable_sizes;
  
  std::vector<size_t> default_ancestor_variables;
  
  std::string results_name;
  
  bool initialised;
  
  // not stored here
  std::vector<const ProposalKernel*> proposals_to_transform_for;
  std::vector<const ProposalKernel*> proposals_to_find_gradient_for;
  // the proposals whose stores the particles keep, set to `own` (the kernels
  // this object owns); a subclass's make_copy calls it after duplicating its
  // kernels, since SMC's copy copies the lists, which point into the
  // original's kernels and dangle once the original is destroyed (found with
  // C330)
  void use_own_proposals(const std::vector<const ProposalKernel*> &own, bool transform)
  {
    this->proposals_to_find_gradient_for = own;
    this->proposals_to_transform_for = transform ? own : std::vector<const ProposalKernel*>();
  }
  
  std::shared_ptr<HighFive::File> h5_file;
  // (C367) a compact nested run's appends to h5_file, written in blocks
  // (flush_h5_buffer: when full, when the file is closed, before any other
  // write to it, and when the algorithm is destroyed)
  H5AppendBuffer h5_buffer;
  // (C3320) of the nested runs in h5_file: how many it holds, and the schedule
  // parameters stored in each iteration's group (those of the first run there)
  size_t nested_runs_written = 0;
  std::map<size_t, std::string> nested_schedule_parameters;
  void flush_h5_buffer()
  {
    if (this->h5_file && !this->h5_buffer.empty())
      this->h5_buffer.flush(*this->h5_file);
  }
  // per-step records of the algorithm (not of a generation), appended to the
  // output file when it is written (SMCOutput::write_to_file); none by default
public:
  virtual void write_step_records(HighFive::File &file) {}
protected:
  
  std::string h5_file_path;

  // Whether write_to_file writes each particle's factor outputs (the
  // iterationK/factorJ_* files). Set from the recipe (R argument
  // write_factor_output, default TRUE).
  bool write_factor_output = true;
  std::vector<std::string> stored_variables;
  bool outputs_written = true;

  // Set for an SMC run used inside a factor (e.g. an algorithmic likelihood):
  // at the end of each run its stored generations are kept in compact form
  // and written concatenated over the outer points (dev/plan.md, nested
  // output design).
  bool compact_stored_output = false;

  // A nested run that follows the caller's sequence and writes its output:
  // AS-SMC and AS-SMC^2 with keep = true (AS6, C433), SMC^2's filter and
  // rare-event ABC-SMC^2's inner SMC (C434). Such a run is never terminated
  // (it is weighted again, or advanced, at the caller's next target), so it
  // is never compacted; instead, each time the caller writes its factors,
  // one generation is written in the compact nested layout (its latest; for a
  // filter, its most recent weighted by an observation: SMCOutput::
  // write_to_file), and the particles are kept.
  // For a chain's last stored state the output is taken from the chain's
  // current state, which the caller has weighted at its target
  // (FactorVariables::write_to_file_with_current).
  bool written_while_following = false;

  // Chunked generations (dev/plan.md 2.6a): the number of points simulated
  // and weighted together with one set of reused particle objects and one
  // random-number stream (the R argument grain_size); 0 = the whole
  // generation. Results depend on it (not on whether a run is parallel).
  size_t chunk_size = 0;

  // Testing switch (recipe$force_rich_generations): never use the flat form.
  bool force_rich_generations = false;
  bool per_point_streams = false; // (DA3)
  size_t initial_points = 0; // (DA4)

  // Parallel runs (dev/plan.md 2.6a, G4): the R argument parallel, and the
  // number of threads to share the chunks between (the recipe's
  // number_of_threads, from RcppParallel's setting). Results are those of the
  // sequential run with the same seed and chunk size.
  bool parallel = false;
  size_t number_of_threads = 1;

  // Waste-free SMC (Dau & Chopin 2020; dev/plan.md 2.7): when > 0 (M), each
  // step resamples M ancestors and runs each as a chain of
  // number_of_particles/M states (the ancestor and that many minus one MCMC
  // moves), all of which form the next generation. 0: standard SMC.
  size_t waste_free_chains = 0;
  size_t waste_free_chunk_size = 0;

  // Progress bar (dev/plan.md 3.11): only for the top-level algorithm (set
  // from the recipe by the R wrappers; never copied to inner estimators).
  // progress_counts_iterations: the bar counts MCMC iterations (MCMC()).
  // progress_counts_points: set while a chunked generation's points are what
  // the bar counts (IS).
  bool show_progress = false;
  bool progress_counts_iterations = false;
  bool progress_counts_points = false;
  bool parallel_refused = false;

  // Moves of whole (rich) particles in chunks of chunk_size, each chunk with
  // its own random-number stream, in parallel when asked: SMC with MCMC
  // moves', and the rejuvenation moves of the samplers with a forward kernel.
  // factor_chunk_mode: 0 not possible, 1 the factors draw nothing (shared by
  // all chunks), 2 they include inner algorithms (a copy for each group of
  // chunks, each particle's inner runs seeded from its chunk's stream).
  int factor_chunk_mode() const;
  // each particle's move is move(); tunings: each particle's own settings
  // (NULL: none); after_move(i, ancestor, moved), on the thread that moved
  // it; after_wave(particles done), on the main thread; hand_over: the last
  // particle moved from an ancestor takes its factor variables
  // (AncestorHandOver: only if nothing reads them after the moves)
  void move_particles_in_chunks(Particles* next_particles,
                                Particles* current_particles,
                                bool copies,
                                bool in_parallel,
                                const std::vector<ParticleTuning>* tunings = NULL,
                                const std::function<void(size_t, const Particle&, MoveOutput&)> &after_move =
                                  std::function<void(size_t, const Particle&, MoveOutput&)>(),
                                const std::function<void(size_t)> &after_wave = std::function<void(size_t)>(),
                                bool hand_over = false);
  void repoint_after_drawing_from_group(Particles* next_particles);

  
};
}

#endif
