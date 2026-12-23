#ifndef PARTICLEFILTER_H
#define PARTICLEFILTER_H

#include <limits>
#include <map>
#include "smc.h"
#include "controlled_runs.h"
#include "sde_kernel.h"
#include "finite_state_recursions.h"
#include "rqmc_points.h"

namespace ilike
{

class SMCOutput;
class MoveOutput;
class IndependentProposalKernel;
class HMMIndex;
class VectorIndex;
class QuadraticPolicy;
class DataTransform;
class CategoricalTransitionKernel;

// (FS11, dev/algorithms/state-space.md FS) a finite state of one or several
// variables: their names (in the transition's order), each one's number of
// values, and K, the number of joint values (their product); joint value j
// (1..K) is numbered with the first variable varying fastest
// (FS16) each variable may be a vector of `lengths` elements (a row x[t, ]
// written as statements), each with `sizes` values; joint values number the
// variables' elements in order, the first varying fastest
struct FiniteStateLayout
{
  std::vector<std::string> variables;
  std::vector<size_t> sizes;
  std::vector<size_t> lengths;
  size_t K = 0;
};

class ParticleFilter : public SMC, public ControlledTarget
{
public:
  
  // unsure
  
  ParticleFilter();
  
  ParticleFilter(RandomNumberGenerator* rng_in,
                 size_t* seed_in,
                 Data* data_in,
                 const Parameters &algorithm_parameters,
                 size_t number_of_particles_in,
                 size_t lag_in,
                 size_t lag_proposed_in,
                 const std::string &index_name_in,
                 const std::string &time_name_in,
                 const std::string &time_diff_name_in,
                 size_t first_index_in,
                 size_t last_index_in,
                 size_t predictions_per_update_in,
                 double update_time_step_in,
                 double initial_time_in,
                 SMCCriterion* adaptive_resampling_in,
                 const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
                 IndependentProposalKernel* proposal_in,
                 ProposalKernel* transition_model_in,
                 ProposalKernel* transition_proposal_in,
                 VectorIndex* evaluated_in_initial_weight_update,
                 VectorIndex* evaluated_in_pf_weight_update,
                 bool proposal_is_evaluated_in,
                 bool transition_proposal_is_evaluated_in,
                 bool smcfixed_flag_in,
                 bool sequencer_limit_is_fixed_in,
                 bool transform_proposed_particles,
                 bool parallel_in,
                 size_t grain_size_in,
                 const std::string &results_name_in);
  ParticleFilter(const ParticleFilter &another);
  virtual ~ParticleFilter(void);
  
  void operator=(const ParticleFilter &another);
  SMC* smc_duplicate() const;
  LikelihoodEstimator* duplicate() const;

  // G5 (dev/plan.md 2.6b): an inner particle filter can be copied per
  // thread when what it keeps of a run outlives no rich particle (its stored
  // generations are compacted, or none is stored) and its data model can
  // be copied too.
  bool supports_parallel_copies() const;
  
  MoveOutput* move(RandomNumberGenerator &rng,
                   const Particle &particle) const;

  bool reuses_particle_objects() const;
  
  MoveOutput* move_reusing(RandomNumberGenerator &rng,
  
                           const Particle &particle,
  
                           MoveOutput* spare) const;

  void weight_for_adapting_sequence(const Index* index,
                                    Particles &current_particles);

  MoveOutput* subsample_move(RandomNumberGenerator &rng,
                             const Particle &particle) const;

  void subsample_weight_for_adapting_sequence(const Index* index,
                                              Particles &current_particles);

protected:
  
  void increment_time_index();

  // (dev/plan.md 3.21) as a likelihood estimator in a Metropolis-Hastings
  // move: a bootstrap filter defers its run to evaluation, and stops when the
  // log-likelihood so far plus the measurement models' maxima at the
  // remaining steps is below the threshold
  bool defers_simulation() const;
  // (dev/plan.md 3.21 (c2'); Chopin, Jacob & Papaspiliopoulos's SMC^2) a
  // filter inside a factor that the caller's SMC takes in one observation at
  // a time (data tempering, data(fraction, …)): each output
  // keeps its particles between the caller's steps; an evaluation is a trial
  // (the current particles weighted by the next observation's density, no
  // random numbers); at the caller's move stage the output keeps that
  // weighting, resamples and propagates to the next time; a new output (a
  // new caller particle, or a PMMH proposal) is run through the observations
  // the caller has committed so far. With anneal (3.21 (c2''), F1) the
  // caller may take in a share r of the next observation: the trial is the
  // filter's estimate of the next observation's ratio to the power r (a
  // geometric bridge between the two extended targets), and the move stage
  // commits an observation only once it is whole
public:
  void set_follows_caller_target(const std::string &fraction_variable, bool anneal = false);
  bool advances_at_caller_target() const { return this->follows_caller_target; }
  size_t observations() const { return this->last_index - this->first_index + 1; }
  // (3.21 (c2''), F2) SMC^2's exchange step (Chopin, Jacob & Papaspiliopoulos
  // §3.6.1): the caller asks after its moves whether the acceptance rate calls
  // for more particles; if so it sets the new number and makes each of its
  // particles a new output (a filter of the new size through the same
  // observations), weighting it by the ratio of the two estimates
  void set_exchange(double below, double multiply, size_t maximum);
  bool has_exchange() const { return this->exchange_below >= 0.0; }
  size_t exchange_size(double acceptance_rate, const Parameters &caller_parameters) const; // (0: no exchange)
  void set_number_of_particles(size_t number_of_particles_in);
  // (smc2.md CF, continue_SMC) an output of a filter that follows its caller,
  // made from a stored run's record of it at the run's end: its generation at
  // the last of `committed` observations (points one column per particle,
  // their log weights) and its estimate; then resampled and propagated to the
  // next time if observations remain, as a commit does
  void restore_following(SMCOutput *current_state, const Parameters &conditioned_on_parameters, const arma::mat &points,
                         const arma::colvec &log_weights, double log_likelihood, size_t committed);
  size_t get_number_of_inner_particles() const { return this->number_of_particles; }
  void set_number_of_inner_particles(size_t number_of_inner_particles_in) { this->set_number_of_particles(number_of_inner_particles_in); }
  void advance_at_caller_target_smc(SMCOutput *current_state, const Parameters &conditioned_on_parameters);
  // (dev/plan.md 3.22 U9 R3c, C307) correlated = crank_nicolson(sd = s): the
  // correlated pseudo-marginal particle filter of Deligiannidis, Doucet &
  // Pitt (2018, Algorithm 2)
  void set_crank_nicolson(double sd);
  // (dev/algorithms/state-space.md QM-S) random_numbers = rqmc: sequential
  // quasi-Monte Carlo (Gerber & Chopin, 2015); scramble RQMCPoints::owen or shift
  void set_random_numbers(int scramble);
  // (dev/algorithms/conditional-smc.md CS2) the transition model's density
  // between generations (backward sampling), and the complete-data log
  // density log p(x_{first..last}, y | theta) of a path of states (one
  // Parameters per time, holding the state variables) from the same blocks
  // the filter runs on: the prior factors at the first time, the transition
  // model's density, the measurement factors at every time
  bool has_backward_density() const;
  void set_generation_context(size_t g);
  double log_backward_density(const Particle &next, const Particle &current) const;
  // (C406) the measurements reading the previous state (factors of the
  // inner model, 0-based) and the state variables they read as ilike_previous_<v>
  void set_lagged(const std::vector<size_t> &factors, const std::vector<std::string> &states,
                  const std::string &prefix = "ilike_previous_");
  double log_lagged_density(const Particle &next, const Particle &current) const;
  double complete_data_log_density(const Parameters &conditioned_on_parameters, const std::vector<Parameters> &states);
  // (FS1, dev/algorithms/state-space.md FS) the forward algorithm: the exact
  // log p(y | theta) of a model whose state takes the values 1..K, summed
  // over every path. K is the size of a transition categorical(matrix = P),
  // or states_given (forward(inner, states = K)) for another transition.
  // filtering, if not NULL, receives p(x_t | y_1..t) for each time.
  // (FS10) observed_limit, share: the caller's data tempering (SMC^2): the
  // first observed_limit observations, and a share of the next (its
  // measurements raised to that power), as a particle filter following its caller
  // (FS2) transitions, if not NULL, receives each time's transition matrix
  // (entry t takes x_{t-1} to x_t; entry 0 is empty); who names the caller
  double finite_state_log_likelihood(const Parameters &conditioned_on_parameters, size_t states_given,
                                     std::vector<arma::colvec>* filtering = NULL,
                                     std::vector<arma::mat>* transitions = NULL,
                                     const std::string &who = "forward(inner)",
                                     std::vector<arma::colvec>* log_terms = NULL,
                                     size_t observed_limit = std::numeric_limits<size_t>::max(),
                                     double share = 0.0);
  // (FS4) the exact gradient of the forward algorithm's log-likelihood in a
  // parameter, by Fisher's identity: each block's exact gradient (the
  // state's prior, the measurements, the transition) weighted by the
  // smoothing and pairwise distributions; refused when a block has none
  arma::mat finite_state_gradient(const std::string &variable, const Parameters &conditioned_on_parameters,
                                  size_t states_given, const std::string &who);
  // (FS7) the exact second derivatives d^2 log p(y) / d variable1 d variable2,
  // by Louis' identity: E[sum of the blocks' second derivatives] + Cov(the
  // complete-data scores in the two variables), both under the smoothing law
  arma::mat finite_state_hessian(const std::string &variable1, const std::string &variable2,
                                 const Parameters &conditioned_on_parameters, size_t states_given, const std::string &who);
  // (FS3) filtering, smoothing, pairwise (if asked) distributions, the
  // Viterbi path and the log-likelihood at these parameters
  void finite_state_smooth(const Parameters &conditioned_on_parameters, size_t states_given, bool pairwise,
                           FiniteStateSmoothing &out, const std::string &who);
  // (FS2) a path x_1..T (values 1..K, one row per time) drawn exactly from
  // p(x | y, theta) by forward filtering, backward sampling
  arma::colvec finite_state_draw_path(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters,
                                      size_t states_given, const std::string &who);
  // (FS-E1) the transition does not read the previous state (integrate z with
  // enumeration): its matrix has equal rows, made from K evaluations, not K^2
  void set_finite_state_independent(bool independent) { this->finite_state_independent = independent; }
  // (FS11) the state's layout (one variable: K from categorical(matrix = P) or
  // states_given; several: one categorical(matrix = …) transition each), the
  // parameters at joint value j (1..K) in the current context, and a path of
  // joint values decoded into each variable's values
  FiniteStateLayout finite_state_layout(const Parameters &conditioned_on_parameters, size_t states_given, const std::string &who);
  Parameters finite_state_at(const FiniteStateLayout &layout, size_t j, const Parameters &conditioned_on_parameters) const;
  std::map<std::string, arma::mat> finite_state_decode(const FiniteStateLayout &layout, const arma::colvec &joint) const;
  // (FS16) a state declared by the lowering (a path written as model statements,
  // its transition one density for the whole state): each variable's number
  // of elements and of values
  void set_finite_state_declared(const std::vector<std::string> &names, const std::vector<size_t> &lengths, const std::vector<size_t> &sizes)
  { this->finite_state_names = names; this->finite_state_lengths = lengths; this->finite_state_sizes = sizes; }
  // (FS9) the forward algorithm's steps: (the filter's generation, whether
  // its measurements are evaluated). With bridges B and predictions_per_update
  // m, each generation after the first is m transitions at its context, the
  // measurements at the last when the generation is observed; with neither,
  // one step per observation time
  std::vector<std::pair<size_t, bool>> finite_state_steps() const;
  // (FS13) measurements reading the previous state with predictions_per_update
  // m > 1: the particle filter's previous state is the previous generation's,
  // so each generation's m transitions are one step, of matrix P^m
  bool finite_state_collapsed() const;
  // (FS20) one transition's matrix P(i, j) between the values at the previous
  // time and the current one: categorical(matrix = P)'s matrix (valid set to
  // false at an entry outside [0, 1]), otherwise exp of the transition's log
  // density pair by pair (one row when it does not read the previous state)
  arma::mat finite_state_one_step(const CategoricalTransitionKernel* categorical, const std::vector<Particle> &previous,
                                  const std::vector<Particle> &current, bool* valid) const;
  // (FS20) for a step of matrix M = P^m and pairwise smoothing xi: the
  // adjoint A = sum_k (P^k)^T (xi/M) (P^(m-1-k))^T, so that sum_ij (xi/M)_ij dM_ij
  // = sum_ij A_ij dP_ij (the step's term of Fisher's identity through P)
  static arma::mat finite_state_power_adjoint(const arma::mat &P, size_t m, const arma::mat &xi);
  // the positions in finite_state_steps of the observation times (T of them)
  std::vector<size_t> finite_state_observed_steps() const;
  // the checks finite_state_log_likelihood makes before running (who: for messages)
  void check_finite_state(const std::string &who) const;
  // (C375, dev/algorithms/conditional-smc.md E (b)) its gradient in a
  // parameter, block by block: the state's prior at the first time, each
  // measurement factor at each time, the transition at each later time. A
  // block with an exact gradient in the variable gives it; the others are
  // differenced alone (central differences in each element). The blocks
  // differenced are those complete_data_differenced_blocks names (empty: the
  // gradient is exact).
  arma::mat complete_data_gradient(const std::string &variable, const Parameters &conditioned_on_parameters,
                                   const std::vector<Parameters> &states);
  std::vector<std::string> complete_data_differenced_blocks(const std::string &variable, const Parameters &conditioned_on_parameters);
  void set_prior_factors(const std::vector<size_t> &prior_factors_in) { this->prior_factors = prior_factors_in; }
  size_t number_of_times() const { return this->last_index - this->first_index + 1; }

  // (C401) the data its measurements read by the time's row (Route B names them)
  void set_series(const std::vector<std::string> &series);
  void set_whole(const std::vector<std::string> &whole);
  // (WH6) a stateful data transform for the measurements (takes ownership)
  void add_transform(DataTransform* transform);
  // (U8, MHAAR-RB for SSM) the terms of the complete-data density at the
  // parameters `at` on a stored run's points: state[t](i) = the measurement
  // factors' log density at point i of time t (with the prior factors' at the
  // first time); transition[t](i, j) = log f(point i at t -> point j at t + 1)
  void stored_run_terms(const Parameters &at, const SMCOutput &run,
                        std::vector<arma::colvec> &state, std::vector<arma::mat> &transition);
  // the variables of the state: those a draw from the initial distribution
  // gives (drawn with a generator of its own: the run's are not used)
  std::vector<std::string> state_variables(const Parameters &conditioned_on_parameters) const;
  // stops unless the filter can be run conditionally on a reference path
  void check_conditional_run(const std::string &who) const;
  // (TW1, dev/algorithms/state-space.md) the auxiliary particle filter: a
  // look-ahead factor H_t(x_t) (approximating p(y_{t+1} | x_t)) of the
  // intermediate target at time t only. Generation t's weight gains
  // log H_t(x_t) - log H_{t-1}(ancestor), so the resampling after weighting
  // t uses the APF's first-stage weights and, since H is not evaluated at the
  // last time (H_T = 1), the estimate is still unbiased for p(y). The
  // estimator is evaluated with the data of time t + 1. Takes ownership.
  void set_lookahead(LikelihoodEstimator* lookahead_in);
  void set_bridges(size_t bridges_in); // (SD2)
  // (SD3) the transition model observes some state variables exactly (an
  // sde with data in its state): the transition proposal conditions on the
  // data at observation steps, and the initial particles take the first data
  void set_exact_observations(const std::vector<std::string> &observed_in);
  // (TW2) lookahead = predictive_mean(): log H_t(x_t) = the measurements'
  // log density at the next time's data, at the mean of the transition from
  // x_t (Pitt & Shephard's choice); needs a Gaussian transition model
  void set_predictive_mean_lookahead();
  bool has_lookahead() const { return (this->lookahead != nullptr) || this->lookahead_predictive_mean || (this->policy != nullptr); }
  // (TW3) twisting by a log-quadratic policy (controlled SMC, iAPF): the
  // transition proposal becomes the transition model twisted by psi_t, the
  // initial proposal (a Gaussian prior on the state) is re-centred from
  // psi_0 at the start of each run, and the look-ahead is
  // H_t = K_{t+1}(psi_{t+1}). The policy is shared: changing its
  // coefficients changes the next run. Needs the filter built for twisting
  // (get_particle_filter with twisting in the recipe: the initial proposal
  // evaluated in the weights).
  void set_policy(std::shared_ptr<QuadraticPolicy> policy_in);
  std::shared_ptr<QuadraticPolicy> get_policy() const { return this->policy; }
  // a policy of zeros (psi = 1) for this filter's state and times
  std::shared_ptr<QuadraticPolicy> zero_policy() const;
  // (TW5) iterate: before each run's first draw, pilot runs refit the
  // policy from psi = 1 with `particles` particles (the policy is fitted
  // afresh for each run, so the estimate depends only on the parameters)
  void set_controlled(const ControlledSettings &settings, size_t particles);
  // (TW4) refit the policy from a stored run (every generation kept)
  void fit_policy(const SMCOutput &run);
  // (TW5) diagnostics of the last controlled run: its pilots' log estimates
  const std::vector<double>& get_pilot_log_estimates() const { return this->controlled_runs.get_pilot_log_estimates(); }
  size_t get_rejected_fits() const { return this->controlled_runs.get_rejected_fits(); }
  // (TW-S3) what the shared iterations (ControlledRuns) need
  SMCOutput* controlled_pilot_run(const Parameters* conditioned_on_parameters);
  std::vector<ControlledStep> controlled_records(const SMCOutput &run, bool direct);
  size_t controlled_number_of_particles() const { return this->number_of_particles; }
  void controlled_set_number_of_particles(size_t n) { this->set_number_of_particles(n); }
  void controlled_after_iterations();
  // (FN2) start = coarse: the policy fitted on points from this filter without bridges
  void controlled_start(QuadraticPolicy &policy, const Parameters* conditioned_on_parameters);
protected:
  // (FN2) the records of the points of each generation (a pilot run's
  // particles, or the coarse start's points); run: for the incremental
  // weights (NULL when direct)
  std::vector<ControlledStep> records_of(const std::vector<std::vector<const Particle*>> &generations, const SMCOutput* run, bool direct);
  std::vector<size_t> prior_factors;      // (CS2) the factors evaluated only at the first time (the prior of the state)
  std::vector<size_t> measurement_factors; // (CS2) the factors evaluated at every time
  bool finite_state_independent = false;    // (FS-E1) the transition does not read the previous state
  std::vector<std::string> finite_state_names; // (FS16) empty unless declared
  std::vector<size_t> finite_state_lengths, finite_state_sizes;

  void correlated_simulate_smc(SMCOutput* current_state, const Parameters &conditioned_on_parameters);
  void correlated_resample(SMCOutput* current_state);
  std::vector<std::string> correlated_state; // (the variables that differ between the particles, found at a run's first resampling)
  // (QM-S) random_numbers = rqmc: the run's point sets (keyed afresh at
  // each run's first step), the step's normals, and which point each slot
  // takes (the points in the order of their first coordinate)
  RQMCPoints rqmc_points;
  arma::mat rqmc_store;
  std::vector<uint32_t> rqmc_order;
  bool follows_caller_target = false;
public:
  bool follows_caller() const { return this->follows_caller_target; } // (C3)
protected:
  std::string followed_variable;
  bool followed_anneal = false; // (F1: shares of an observation allowed)
  double exchange_below = -1.0; // (F2: no exchange when negative)
  double exchange_multiply = 2.0;
  size_t exchange_max = 0; // (no limit when 0)
  size_t followed_steps = 0; // (the most observations any output has committed)
  double initial_time = 0.0;
  void tempering_point(const Parameters &conditioned_on_parameters, size_t &k, double &r) const;
  double trial_value(SMCOutput *current_state, size_t k, double r);
  void set_time_step(size_t step);
  double weight_current(SMCOutput *current_state);
  double next_ratio(SMCOutput *current_state);
  // (SMC^2 memory, item 2) SMC^2 holds a filter for every outer particle,
  // almost all of them at rest between two steps. At rest the generation
  // before the latest is read only to be written (its points and weights) and
  // for its ancestors, so it is kept as numbers. (C2330) If the latest one's
  // weights read each particle's ancestor (rests_on_ancestors), it is weighted
  // first, by the next observation. The particle
  // objects it frees are kept here, for the next step of whichever output
  // this filter advances (one generation for the filter, not one for each
  // output); never copied.
  bool rests_on_ancestors() const;
  void flatten_previous_generation(SMCOutput *current_state);
  std::vector<std::unique_ptr<MoveOutput>> free_points;
  void commit_observation(SMCOutput *current_state, const Parameters &conditioned_on_parameters);
  void follow_from_start(SMCOutput *current_state, const Parameters &conditioned_on_parameters);
  double run_with_threshold(SMCOutput* simulation,
                            const Parameters &conditioned_on_parameters,
                            double threshold,
                            bool &below);
  bool threshold_active = false;
  bool threshold_stopped = false;
  double stop_threshold = 0.0;
  std::vector<double> stop_remaining; // [k]: the sum of the bounds of the steps from first_index + k on

  // Chunked moves and weights (dev/plan.md 2.6b, G5): when the data model
  // uses no random numbers and keeps no run state, the particles are moved
  // grain_size at a time, each chunk with its own random-number stream, and
  // weighted by chunks; in parallel when parallel = TRUE. The transition
  // kernels are only read (their data is set once per step, before the
  // chunks).
  bool can_move_in_chunks() const;
  void move_in_chunks(Particles* next_particles,
                      Particles* current_particles);
  void weight_in_chunks(SMCOutput* current_state);
  double incremental_log_weight(Particle &particle, Particles &previous, size_t i, const ProposalKernel* kernel) const;
  // (C2180) move and weight a step's particles in one parallel region
  bool simulate_and_weight(SMCOutput* current_state, const Parameters* conditioned_on_parameters);
  bool weight_with_move = false;   // move_in_chunks is to weight each chunk too
  bool weighted_with_move = false; // it did
  MoveOutput* move_with_data_set(RandomNumberGenerator &rng,
                                 const Particle &particle) const;
  MoveOutput* move_reusing_with_data_set(RandomNumberGenerator &rng,
                                         const Particle &particle,
                                         MoveOutput* spare) const;
  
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
  
  void subsample_evaluate_smc(SMCOutput* simulation);
  void subsample_simulate_smc(SMCOutput* simulation);
  void subsample_evaluate_smcfixed_part_smc(SMCOutput* simulation);
  void subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation);
  
  void subsample_evaluate_smc(SMCOutput* simulation,
                              const Parameters &conditioned_on_parameters);
  void subsample_simulate_smc(SMCOutput* simulation,
                              const Parameters &conditioned_on_parameters);
  void subsample_evaluate_smcfixed_part_smc(SMCOutput* simulation,
                                            const Parameters &conditioned_on_parameters);
  void subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation,
                                                              const Parameters &conditioned_on_parameters);

  void make_copy(const ParticleFilter &another);
  
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<ProposalKernel> transition_proposal;

  std::string index_name;
  std::string time_name;
  std::string time_diff_name;
  size_t first_index;
  size_t last_index;
  size_t predictions_per_update;
  double update_time_step;
  double current_time;
  size_t current_index;
  // (SD2) bridges = B: B filter steps per observation interval, the
  // measurements only at the observation times; bridge_step is the step
  // within the interval (0 at an observation time)
  size_t bridges = 1;
  size_t bridge_step = 0;
  std::vector<std::string> exact_observed; // (SD3) empty unless set
  Data exact_values;                       // (SD3) their values at the current observation time
  void set_exact_values();
  // (SD3b) twisting with exact observations
  const SDEKernel* exact_model_kernel() const;
  Data observed_values_at(size_t time_index) const;
  bool generation_is_observed(size_t g) const { return (g % this->bridges) == 0; }
  void set_initial_observed(SMCOutput* current_state);
  double sub_step_length() const { return this->update_time_step/double(this->predictions_per_update*this->bridges); }
  size_t fine_step() const { return (this->current_index - this->first_index)*this->bridges + this->bridge_step; }
  size_t number_of_generations() const { return (this->last_index - this->first_index)*this->bridges + 1; }

  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<HMMIndex> index;
  
  bool transition_proposal_is_evaluated;
  
  bool check_termination() const;

  // (TW1) null unless set: no cost to filters without a look-ahead
  std::unique_ptr<LikelihoodEstimator> lookahead;
  bool lookahead_predictive_mean = false; // (TW2)
  std::shared_ptr<QuadraticPolicy> policy; // (TW3) null unless twisting
  arma::colvec initial_mean;               // (TW3) the state's Gaussian prior, before twisting
  arma::mat initial_covariance;
  void twist_initial_proposal();
  bool controlled = false;                 // (TW5)
  ControlledRuns controlled_runs; // (TW5; shared with SMCGeneric since TW-S3)
  bool in_pilot = false;
  void controlled_iterations(const Parameters* conditioned_on_parameters);
  SMCOutput* pilot_run(const Parameters* conditioned_on_parameters);
  void reset_to_first_time();
  double predictive_mean_lookahead(const Particle &particle, const Index* measurements) const;
  std::unique_ptr<LikelihoodEstimatorOutput> lookahead_output; // (one output, reused: an exact estimator keeps no state)
  std::shared_ptr<Data> lookahead_data;
  arma::colvec lookahead_previous; // log H_{t-1} at the previous generation's particles
  void add_lookahead(SMCOutput* current_state, arma::colvec &incremental);
  void refuse_with_lookahead(const std::string &what) const;

};
}

#endif
